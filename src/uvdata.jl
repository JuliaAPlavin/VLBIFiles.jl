"""
    uvw_wavelengths(uvw, freq) -> dimensionless wavelengths

Convert a UVW coordinate to wavelengths at the given frequency.
- `uvw::Unitful.Time` (FITS-IDI convention, light-travel time): returns `uvw * freq`.
- `uvw::Unitful.Length` (e.g. meters): returns `uvw / (c / freq)`.

Broadcast over vector quantities such as `UVW`.
"""
uvw_wavelengths(uvw::Unitful.Time,   freq::Unitful.Frequency) = NoUnits(uvw * freq)
# This ordering avoids a large Float32 intermediate.
uvw_wavelengths(uvw::Unitful.Length, freq::Unitful.Frequency) = NoUnits(uvw / (u"c" / freq))


Base.@kwdef struct FrequencyWindow
    freqid::Int
    ix::Int
    freq::typeof(1.0u"Hz")
    width::typeof(1.0u"Hz")
    nchan::Int16
    sideband::Int8
    crpix::Float64 = 1.0
end

"FITS reference (`:reference`) or mean channel-center (`:average`) frequency of `fw`."
function frequency(fw::FrequencyWindow, kind::Symbol=:reference)
    if kind === :reference
        fw.freq
    elseif kind === :average
        mean(frequencies(fw))
    else
        throw(ArgumentError("unsupported frequency kind: $kind"))
    end
end

"Closed spectral interval from the outer channel edges of `fw`."
function frequency(fw::FrequencyWindow, ::Type{Interval})
    @assert fw.nchan > 0
    cdelt = fw.sideband * fw.width / fw.nchan
    lo = frequency(fw) + cdelt * (1 - fw.crpix) - cdelt / 2
    hi = frequency(fw) + cdelt * (fw.nchan - fw.crpix) + cdelt / 2
    return min(lo, hi) .. max(lo, hi)
end

frequency(freq::AbstractVector{<:FrequencyWindow}, ::Type{Interval}) =
    @p freq flatmap(endpoints(frequency(_, Interval))) extrema Interval(__...)

"Channel-center sky frequencies of `fw`, in file order."
function frequencies(fw::FrequencyWindow)
    @assert fw.nchan > 0
    cdelt = fw.sideband * fw.width / fw.nchan
    return fw.freq .+ ((1:fw.nchan) .- fw.crpix) .* cdelt
end

frequencies(fws::AbstractVector{<:FrequencyWindow}) = flatmap(frequencies, fws)

Base.isless(a::FrequencyWindow, b::FrequencyWindow) = a.freq < b.freq

"""
    combine_windows(windows) -> FrequencyWindow

Merge ascending-frequency `windows` into one wider window. Anchoring `freq`/`crpix` at the first window
keeps `frequencies` of the result the exact channel concatenation for equal-step contiguous inputs;
non-contiguous inputs get packed onto that uniform grid anyway.
"""
combine_windows(xs::AbstractVector{<:FrequencyWindow}) = FrequencyWindow(
    first(xs).freqid,
    first(xs).ix,
    first(xs).freq,
    (@p xs map(_.width) sum),
    (@p xs map(_.nchan) sum),
    (@p xs map(_.sideband) uniqueonly),
    first(xs).crpix,
)

# Aggregate at the mean channel frequency, not the mean reference frequency.
VLBIData._aggfreq(freq_specs::AbstractVector{<:FrequencyWindow}) = FrequencyWindow(
    0, 0,
    mean(frequencies(freq_specs)),
    (@p freq_specs map(_.width) sum),
    1,
    (@p freq_specs map(_.sideband) uniqueonly),
    1.0,
)

Base.@kwdef struct UVHeader
    fits::FITSHeader
    object::Union{String,Nothing}
    date_obs::Date
    stokes::Vector{Symbol}
    frequency::typeof(1.0u"Hz")
end

frequency(h::UVHeader) = h.frequency
Dates.Date(h::UVHeader) = h.date_obs

"""
    parse_fits_date(str) -> Date

Parse a FITS date string (`DATE-OBS`, `RDATE`, ...) in either the modern `YYYY-MM-DD` form
(a time suffix is ignored) or the old `DD/MM/YY` one.
"""
function parse_fits_date(str::AbstractString)
    if occursin("/", str)
        d = Date(str, dateformat"d/m/y")
        year(d) < 100 ? d + Year(1900) : d
    else
        Date(match(r"([\d-]+)", str).captures[1], dateformat"Y-m-d")
    end
end

function UVHeader(fh::FITSHeader)
    is_idi = (@oget fh["XTENSION"]) == "BINTABLE" &&
             (@oget fh["EXTNAME"]) ∈ ("UV_DATA", "AIPS UV")
    if !is_idi
        axtypes = axis_types(fh)
        @assert "RA" in axtypes && "DEC" in axtypes
        @assert "FREQ" in axtypes
        @assert "COMPLEX" in axtypes && fh["NAXIS$(axis_ind(fh, "COMPLEX"))"] == 3
    end

    stokes = [val_to_stokes[val] for val in axis_vals(fh, "STOKES")]
    date_obs = parse_fits_date(fh["DATE-OBS"])

    return UVHeader(
        fits=fh,
        object=(@oget fh["OBJECT"]),
        date_obs=date_obs,
        stokes=stokes,
        frequency=axis_dict(fh, "FREQ")["CRVAL"]*u"Hz",
    )
end


function VLBIData.Antenna(hdu_row::NamedTuple)
    if haskey(hdu_row, :ORBPARM) && !isempty(hdu_row.ORBPARM) && hdu_row.ORBPARM != 0
        @warn "ORBPARM is ignored: the orbiting antenna is read as fixed at STABXYZ" hdu_row.ORBPARM hdu_row.ANNAME
    end
    # columns the file does not carry are left to Antenna's own defaults
    pol = haskey(hdu_row, :POLTYA) ? (; poltypes=Symbol.((hdu_row.POLTYA, hdu_row.POLTYB))) : (;)
    # FITS-IDI stores one offset per band; Antenna represents the first band.
    feeds = haskey(hdu_row, :POLAA) ? (; feed_offsets=deg2rad.((Float64(first(hdu_row.POLAA)), Float64(first(hdu_row.POLAB))))) : (;)
    Antenna(; name=Symbol(hdu_row.ANNAME), xyz=hdu_row.STABXYZ, mount_type=VLBIData.AntennaMountType.T(hdu_row.MNTSTA), pol..., feeds...)
end
Base.@kwdef struct AntArray
    name::String
    freq::typeof(1.0u"Hz")
    antennas::Dictionary{Int, Antenna}
    array_xyz::SVector{3, Float64} = SVector(NaN, NaN, NaN)
end

strfloat_to_float(x::Real) = x
strfloat_to_float(x::String) = parse(Float64, replace(x, "D" => "E"))

# ANTENNA rows supply authoritative numbers and feed metadata when present.
function AntArray(geom_hdu::TableHDU, array_ix::Integer, antenna_table)
    header = read_header(geom_hdu)
    rows = geom_hdu |> columntable |> StructArray
    antennas = if isnothing(antenna_table)
        allunique(rows.NOSTA) && all(>(0), rows.NOSTA) ||
            error("NOSTA must be distinct positive integers (Memo 114 §5), got $(rows.NOSTA)")
        dictionary(Int.(rows.NOSTA) .=> map(Antenna, rows))
    else
        dictionary(map(rows) do row
            ats = DataManipulation.filterview(
                r -> r.ARRAY == array_ix && strip(r.ANNAME) == strip(row.ANNAME), antenna_table)
            isempty(ats) &&
                error("ARRAY_GEOMETRY antenna $(strip(row.ANNAME)) of array $array_ix has no ANTENNA table row; " *
                      "Memo 114 has both tables name the same antennas")
            at = first(ats)
            _antenna_fields(r) = (r.ANTENNA_NO, strip(r.POLTYA), strip(r.POLTYB), first(r.POLAA), first(r.POLAB))
            antenna_fields = map(_antenna_fields, ats)
            allequal(antenna_fields) ||
                error("antenna $(strip(row.ANNAME)) of array $array_ix has $(length(ats)) ANTENNA table " *
                      "rows that disagree: ANTENNA_NO/POLTY/POLA are $(unique(antenna_fields))")
            ant = @set $(Antenna(row)).poltypes = Symbol.(strip.((at.POLTYA, at.POLTYB)))
            @reset ant.feed_offsets = deg2rad.((first(at.POLAA), first(at.POLAB)))
            Int(at.ANTENNA_NO) => ant
        end)
    end
    array_xyz = SVector(strfloat_to_float.((
        get(header, "ARRAYX", NaN),
        get(header, "ARRAYY", NaN),
        get(header, "ARRAYZ", NaN),
    )))
    AntArray(;
        name=header["ARRNAM"],
        freq=strfloat_to_float(header["FREQ"]) * u"Hz",
        antennas,
        array_xyz,
    )
end

Base.length(a::AntArray) = length(a.antennas)
Base.getindex(a::AntArray, i::Int) = a.antennas[i]
Base.setindex(a::AntArray, ant::Antenna, i::Int) = @set a.antennas[i] = ant


"""
    _baseline_antennas(bi) -> (ant1, ant2)

The antenna numbers of the integer part of an AIPS `BASELINE` parameter: `256 × ant1 + ant2`, or, above 65536,
`65536 + 2048 × ant1 + ant2`, the AIPS convention for antenna numbers beyond 255.
"""
_baseline_antennas(bi::Integer) = bi > 65536 ? divrem(bi - 65536, 2048) : divrem(bi, 256)

Baseline_from_fits(b::Real) = Baseline(_baseline_antennas(floor(Int, b)))
# The fraction is 0.01 × (subarray − 1).
Baseline_from_fits(b::Real, antarrays) = Baseline(round(Int, (b % 1) * 100) + 1, _baseline_antennas(floor(Int, b)), antarrays)

function VLBIData.Baseline(array_ix::Integer, ant_ids::NTuple{2, Integer}, ant_arrays::Vector{AntArray})
    ants = ant_arrays[array_ix].antennas
    names = map(ant_ids) do id
        ant = get(ants, id, nothing)
        if !isnothing(ant)
            ant.name
        else
            @warn "Antenna index out of bounds, assigning generated name" length(ants) ant_ids maxlog=1
            Symbol(:ANT, id)
        end
    end
    Baseline(names)
end


Base.@kwdef struct UVData
    path::String
    header::UVHeader
    freq_windows::Vector{FrequencyWindow}
    ant_arrays::Vector{AntArray}
end

FITSIO.FITS(uvdata::UVData) = FITS(uvdata.path)

function read_freqs(uvh, fq_table; crpix)
    ref_freq = @oget frequency(uvh) read_header(fq_table)["REF_FREQ"] * u"Hz"
    fq_table = StructArrays.fromtable(fq_table)
    @p fq_table flatmap() do fq_row
        subrows = if any(x -> x isa AbstractVector, fq_row)
            @p fq_row |> filter(_ isa AbstractVector) |> rowtable
        else
            [fq_row]
        end
        @p subrows |> enumerate |> map() do (ix, r)
            total_bw = @oget r[S"TOTAL BANDWIDTH"] r[S"TOTAL_BANDWIDTH"]
            ch_width = @oget r[S"CH WIDTH"] r[S"CH_WIDTH"]
            curfreq = @oget r[S"IF FREQ"] r[S"BANDFREQ"]
            # The data-axis channel count remains authoritative after channel averaging.
            nchan = @something (@oget uvh.fits["NO_CHAN"]) Int(abs(total_bw) / abs(ch_width))
            # AIPS may encode sideband in CH_WIDTH instead of SIDEBAND.
            sideband = ch_width < 0 || r.SIDEBAND < 0 ? -1 : +1
            FrequencyWindow(;
                freqid=(@something (@oget fq_row.FREQID fq_row.FRQSEL) error("frequency table has neither FREQID nor FRQSEL")),
                ix,
                freq=ref_freq + curfreq * u"Hz",
                width=abs(total_bw) * u"Hz",
                nchan,
                sideband,
                crpix,
            )
        end
    end
end


function uvw_keys(colnames)
    tag(c) = lstrip(string(c)[3:end], '-')          # suffix after the 2-letter prefix and any dashes
    uu = only(filter(c -> startswith(string(c), "UU"), colnames))
    t  = tag(uu)
    pick(pre) = only(filter(c -> startswith(string(c), pre) && tag(c) == t, colnames))
    (uu, pick("VV"), pick("WW"))
end


# Each row's correlation labels, by baseline: the file's when all antennas share one receptor pair, else rebuilt
# from the two antennas' receptors in the label's receptor slots.
function _row_stokes(uv::UVData)
    stk = uv.header.stokes
    allequal(a.poltypes for arr in uv.ant_arrays for a in arr.antennas) && return Returns(stk)
    length(uv.ant_arrays) == 1 || error("antennas with different receptor types are supported in single-array files only")
    slot = VLBIData.feed_slot_map(stk)
    slots = map(eachindex(stk)) do s
        Tuple(@something findfirst(==(s), slot) error("$(stk[s]) is not a correlation of two receptors"))
    end
    ants = dictionary(a.name => a for a in only(uv.ant_arrays).antennas)
    function (bl)
        a, b = map(n -> ants[n], bl.antennas)
        map(((p, q),) -> VLBIData.feeds_to_stokes((a.poltypes[p], b.poltypes[q])), slots)
    end
end


function uvtable(uv::UVData)
    wt = uvtable_wide(uv)
    allequal(wt.source_id) ||
        @warn "narrow uvtable drops source identity; use uvtable_wide for multi-source files" path=uv.path
    stk = uv.header.stokes
    nch = uniqueonly(fw.nchan for fw in uv.freq_windows)
    row_stokes = _row_stokes(uv)
    @p begin
        wt
        flatmap() do r
            rstk = row_stokes(r.baseline)
            @p Iterators.product(eachindex(stk), 1:nch, enumerate(uv.freq_windows)) filtermap() do (s, chan, (iif, fw))
                k = chan + nch * (iif - 1)
                w = r.weight[s, k]
                w > 0 || return nothing
                (; r.datetime,
                   stokes = rstk[s],
                   freq_spec = fw,
                   spec = VisSpec(r.baseline, UV(UVW(uvw_wavelengths.(r.uvw, frequency(fw, :average))...))),
                   value = U.Value(r.visibility[s, k], 1/√w))
            end
        end
        StructArray()
    end
end


"""
    uvtable_wide(uv::UVData) -> StructArray

The file's visibility records, one row each, with the record's (stokes, channel) matrices kept wide:
`baseline`, `datetime`, `uvw`, `source` (name as a `Symbol`), `source_id` (raw FITS id), `visibility`,
`weight`, and `int_time` when the file has `INTTIM`. `source` is `nothing`, with a warning, in rows whose
`source_id` is absent from the file's source catalogue. The matrices are lazy views into the mmapped data,
keyed by `stokes` and by `freq`: one frequency per channel, bands in `uv.freq_windows` order and channels
in file order, so a lower-sideband band descends (unlike AIPS FITLD, which reverses it); sort by `freq`
where monotone frequencies are needed. FITS-IDI values are put on the `V = ∫ I(x)e^{+2πiu·x}` convention;
UVFITS values are kept as stored.
"""
function uvtable_wide(uv::UVData)
    FITS(uv.path) do fits
        haskey(fits, "UV_DATA") ? _widetable_fitsidi(uv, fits) : _widetable_uvfits(uv, fits)
    end
end

"""
    ICRSCoords(uv::UVData; kind::Symbol)

Sky position recorded in a single-source random-groups UVFITS header:
- `kind=:crval`: `CRVAL` of the `RA` and `DEC` axes, the phase centre of the visibilities (AIPS Memo 117);
- `kind=:obs`: `OBSRA`/`OBSDEC`, the antenna pointing position.

The equinox is not read: positions are taken as ICRS. FITS-IDI positions are per source, see [`sources`](@ref).
"""
function ICRSCoords(uv::UVData; kind::Symbol)
    (@oget uv.header.fits["GROUPS"]) == true ||
        throw(ArgumentError("header positions are read from random-groups UVFITS only, use sources(uv): $(uv.path)"))
    _is_multisource_uvfits(uv) &&
        throw(ArgumentError("multi-source UVFITS has per-source phase centres, use sources(uv): $(uv.path)"))
    header_coords(uv.header.fits, kind; ra_ctype="RA", dec_ctype="DEC")
end

"A FITS-IDI record's epoch: `DATE` (Julian date of its day's 0h) plus `TIME` (days)."
_idi_record_datetime(date, time) = julian_day(date + time)

"""
    time_range(uv::UVData) -> ClosedInterval{DateTime}

The epochs of the first and last visibility record of a FITS-IDI file: two records read, not the table. That is
the observed time range of a time-sorted file; [`uvtable_wide`](@ref) warns when the rows are not time-sorted.
"""
function time_range(uv::UVData)
    FITS(uv.path) do fits
        cols = lazycolumntable(unique_hdu(fits, "UV_DATA"))
        epoch(i) = _idi_record_datetime(cols.DATE[i], cols.TIME[i])
        epoch(firstindex(cols.DATE)) .. epoch(lastindex(cols.DATE))
    end
end

"""
    sources(uv::UVData) -> Dictionary

The file's source catalogue: raw FITS source id => `(name::Symbol, coords::ICRSCoords)`. It is the
catalogue, not the data — a file may list sources whose visibilities it does not contain. Multi-source files
(FITS-IDI, and UVFITS with a per-row `SOURCE` parameter) read it from their `SOURCE` or `AIPS SU` table, with
`coords` from `RAEPO`/`DECEPO`. A single-source UVFITS file has one entry: its `OBJECT` at the phase centre
`ICRSCoords(uv; kind=:crval)`.
"""
sources(uv::UVData) = FITS(uv.path) do fits
    haskey(fits, "SOURCE")     ? _sources_table(unique_hdu(fits, "SOURCE"), uv) :
    _is_multisource_uvfits(uv) ? _sources_table(unique_hdu(fits, "AIPS SU"), uv) :
    dictionary([1 => (; name = _source_name_uvfits(uv), coords = ICRSCoords(uv; kind=:crval))])
end

_source_name_uvfits(uv::UVData) = Symbol(@something uv.header.object error("UVFITS file has no OBJECT card: $(uv.path)"))

# A per-row SOURCE random parameter makes a UVFITS file multi-source, whatever its catalogue lists.
_is_multisource_uvfits(uv::UVData) = (h = uv.header.fits; any(i -> h["PTYPE$i"] == "SOURCE", 1:h["PCOUNT"]))

# FITS-IDI SOURCE and AIPS SU tables share these columns; only the id column's name differs.
function _sources_table(hdu, uv)
    rows = StructArray(lazycolumntable(hdu))
    _assert_negligible_freqoff(rows, uv)
    ids = @something (@oget rows.SOURCE_ID rows.var"ID_NO." rows.var"ID. NO.") error("source table has no id column: $(uv.path)")
    Dictionary(Int.(ids),   # rejects repeated ids
               map(r -> (name = Symbol(strip(r.SOURCE)), coords = ICRSCoords(r.RAEPO * u"°", r.DECEPO * u"°")), rows))
end

# Per-source offsets would make sky frequencies depend on the row's source; only negligible ones are accepted.
function _assert_negligible_freqoff(rows, uv)
    hasproperty(rows, :FREQOFF) || return nothing
    tol = 1e-6 * minimum(fw -> fw.width / fw.nchan, uv.freq_windows)
    all(offs -> all(o -> abs(o) * u"Hz" ≤ tol, offs), rows.FREQOFF) ||
        error("source FREQOFF values $(unique(rows.FREQOFF)) Hz are not negligible next to the channel width " *
              "in $(uv.path): per-source frequency offsets are not supported")
    return nothing
end

# Each row's source name, through the catalogue; `nothing` for ids absent from it, as Obit writes.
function _row_sources(srcs, ids, uv)
    unresolved = filter(id -> !haskey(srcs, id), unique(ids))
    isempty(unresolved) || @warn "source ids absent from the source catalogue; their source is nothing" unresolved path=uv.path
    map(id -> haskey(srcs, id) ? srcs[id].name : nothing, ids)
end

_decode_uvw(cols) = (k = uvw_keys(keys(cols));
    map((u, v, w) -> SVector(u, v, w) .* u"s" .* u"c" .|> u"m", cols[k[1]], cols[k[2]], cols[k[3]]))
_layout(uv) = (length(uv.header.stokes),
               uniqueonly(fw.nchan for fw in uv.freq_windows),
               length(uv.freq_windows))

# `freq_windows` describe one frequency setup; every row must use it.
function _assert_single_setup(uv, row_setup)
    setup = uniqueonly(fw.freqid for fw in uv.freq_windows)
    isnothing(row_setup) || all(==(setup), row_setup) ||
        error("rows use frequency setups $(unique(row_setup)) but $(uv.path) defines only $setup")
    return nothing
end

# Blank FITS-IDI unit cards imply seconds.
function _assert_seconds(fh, ks)
    accepted = ("SECONDS", "SECOND", "S", "SEC")
    units = Dict(strip(fh["TTYPE$i"]) => strip(@oget fh["TUNIT$i"] "") for i in 1:fh["TFIELDS"])
    for k in ks
        u = units[string(k)]
        isempty(u) || uppercase(u) ∈ accepted ||
            error("FITS-IDI column $k has TUNIT=$u, expected $(join(accepted, ", ")) in any case, or no unit at all")
    end
end

# Matrix decoding relies on this positional axis order.
_assert_idi_axis_order(axtypes, path) =
    length(axtypes) ≥ 4 && axtypes[1] == "COMPLEX" && axtypes[2] == "STOKES" &&
    axtypes[3] == "FREQ" && axtypes[4] ∈ ("BAND", "IF") ||
        error("UV_DATA axes are $(join(axtypes, ", ")) in $path, expected COMPLEX, STOKES, FREQ, BAND (or IF) first")

# Convert one raw record to the public `(stokes, freq)` view.
_viscell(nd, nc, ns, nt, frq, imsign) =
    KeyedArray(FitsVMatrix(keyless_unname(nd), nc, ns, nt, imsign); stokes=axiskeys(nd, :STOKES), freq=frq)

"""
    _sideband_imsign(freq_windows) -> a per-channel vector of ±1

Return `+1` for lower-sideband channels and `-1` otherwise. Applying this to the imaginary part
puts FITS-IDI visibilities on the package Fourier convention without reordering channels.
"""
_sideband_imsign(freq_windows) =
    flatmap(fw -> fill(fw.sideband < 0 ? Int8(1) : Int8(-1), fw.nchan), freq_windows)

# The weights stored as the third COMPLEX entry of each record's data block.
_embedded_weights(col, n_complex, n_stokes, n_total, frq) =
    mapview(nd -> KeyedArray(FitsWMatrixEmb(keyless_unname(nd), n_complex, n_stokes, n_total); stokes=axiskeys(nd, :STOKES), freq=frq), col)

function _widetable_fitsidi(uv, fits)
    hdu  = unique_hdu(fits, "UV_DATA")
    fh   = read_header(hdu)
    cols = lazycolumntable(hdu)                             # FLUX/WEIGHT remain faithful N-D KeyedArray columns
    uvw = uvw_keys(keys(cols))
    _assert_seconds(fh, haskey(cols, :INTTIM) ? (uvw..., :INTTIM) : uvw)
    _assert_idi_axis_order(axis_types(fh), uv.path)
    n_stokes, nchan_per_IF, n_IF = _layout(uv); n_total = nchan_per_IF * n_IF
    n_complex = fh["MAXIS1"]
    # Materialize scalar metadata in one read; keep array columns lazy.
    meta = materialize_columns(delete(cols, @o _.FLUX _.WEIGHT))
    _assert_single_setup(uv, @oget meta.FREQID)
    baseline  = map(b -> Baseline_from_fits(b, uv.ant_arrays), meta.BASELINE)
    datetime  = _idi_record_datetime.(meta.DATE, meta.TIME)
    uvw       = _decode_uvw(meta)
    # Writers use either SOURCE_ID or SOURCE for the same field.
    source_id = Int.(@oget meta.SOURCE_ID meta.SOURCE)
    source = _row_sources(_sources_table(unique_hdu(fits, "SOURCE"), uv), source_id, uv)
    frq = frequencies(uv.freq_windows)
    imsign = _sideband_imsign(uv.freq_windows)
    visibility = mapview(nd -> _viscell(nd, n_complex, n_stokes, n_total, frq, imsign), cols.FLUX)
    weight = if haskey(cols, :WEIGHT)                        # separate WEIGHT N-D (per stokes, band)
        mapview(w -> KeyedArray(FitsWMatrixSep(keyless_unname(w), n_stokes, nchan_per_IF, n_total); stokes=axiskeys(w, :STOKES), freq=frq), cols.WEIGHT)
    else                                                     # embedded weight = 3rd COMPLEX entry of FLUX
        _embedded_weights(cols.FLUX, n_complex, n_stokes, n_total, frq)
    end
    wt = StructArray((; baseline, datetime, uvw, source, source_id, visibility, weight))
    _finalize(wt, meta, uv)
end

function _widetable_uvfits(uv, fits)
    hdu  = GroupedHDU(fits.fitsfile, 1)
    cols = lazycolumntable(hdu)                             # DATA remains a faithful N-D KeyedArray column
    isnothing(cols) && error("UVFITS file is not mmappable")
    n_stokes, nchan_per_IF, n_IF = _layout(uv); n_total = nchan_per_IF * n_IF
    n_complex = read_header(hdu)["NAXIS2"]
    n_complex == 3 || error("UVFITS COMPLEX axis NAXIS2=$n_complex; only embedded-weight files (NAXIS2=3) are supported")
    # Materialize scalar metadata in one read; keep DATA lazy.
    meta = materialize_columns(delete(cols, @o _.DATA))
    _assert_single_setup(uv, @oget meta.FREQSEL)
    baseline  = map(b -> Baseline_from_fits(b, uv.ant_arrays), meta.BASELINE)
    date2     = haskey(meta, :_DATE) ? meta._DATE : 0
    # Preserve precision when summing the two-word Julian date.
    datetime  = julian_day.(Float64.(meta.DATE) .+ date2)
    uvw       = _decode_uvw(meta)
    source_id, source = if _is_multisource_uvfits(uv)
        ids = Int.(meta.SOURCE)
        ids, _row_sources(_sources_table(unique_hdu(fits, "AIPS SU"), uv), ids, uv)
    else
        fill(1, length(baseline)), fill(_source_name_uvfits(uv), length(baseline))
    end
    frq = frequencies(uv.freq_windows)
    # UVFITS values already follow its declared sky-frequency axis.
    imsign = ones(Int8, n_total)
    visibility = mapview(nd -> _viscell(nd, n_complex, n_stokes, n_total, frq, imsign), cols.DATA)
    weight     = _embedded_weights(cols.DATA, n_complex, n_stokes, n_total, frq)
    wt = StructArray((; baseline, datetime, uvw, source, source_id, visibility, weight))
    _finalize(wt, meta, uv)
end

function _finalize(wt, cols, uv)
    haskey(cols, :INTTIM) && (wt = @insert wt.int_time = Float32.(cols.INTTIM) .* u"s")
    _check_row_order(wt, uv.path)
end

function _check_row_order(wt, path)
    # a warning, not an error: real FITS-IDI files can be unsorted
    issorted(wt.datetime)                   || @warn "visibility rows are not time-sorted" path
    _has_noncanonical_baseline(wt.baseline) && @warn "some physical baselines appear in both orientations" path
    wt
end

# A canonical file uses one orientation for each physical baseline.
function _has_noncanonical_baseline(baselines)
    prs = Set(VLBIData.antenna_names(bl) for bl in baselines)
    any(p -> p[1] != p[2] && (p[2], p[1]) ∈ prs, prs)
end

function load(::Type{UVData}, path)
    path = abspath(path)  # for RFC.File
    FITS(path) do fits
        fh = if haskey(fits, "UV_DATA")
            read_header(unique_hdu(fits, "UV_DATA"))
        elseif haskey(fits, "AIPS UV")
            read_header(unique_hdu(fits, "AIPS UV"))
        else
            read_header(fits[1])
        end
        header = UVHeader(fh)
        freq_crpix = get(axis_dict(header.fits, "FREQ"), "CRPIX", 1.0)
        fq_table = haskey(fits, "AIPS FQ") ? unique_hdu(fits, "AIPS FQ") :
                   haskey(fits, "FREQUENCY") ? unique_hdu(fits, "FREQUENCY") : nothing
        freq_windows = if fq_table !== nothing
            read_freqs(header, fq_table; crpix=freq_crpix)
        else
            fd = axis_dict(header.fits, "FREQ")
            nchan = @oget fd["NAXIS"] fd["MAXIS"]
            cdelt = fd["CDELT"]
            [FrequencyWindow(;
                freqid=1,
                ix=1,
                freq=fd["CRVAL"] * u"Hz",
                width=nchan * abs(cdelt) * u"Hz",
                nchan,
                sideband=sign(cdelt),
                crpix=freq_crpix,
            )]
        end

        antenna_table = haskey(fits, "ANTENNA") ? StructArrays.fromtable(unique_hdu(fits, "ANTENNA")) : nothing
        geom_name = haskey(fits, "AIPS AN") ? "AIPS AN" : "ARRAY_GEOMETRY"
        ant_arrays = AntArray[AntArray(hdu, i, antenna_table) for (i, hdu) in enumerate(hdus_named(fits, geom_name))]

        UVData(; path, header, freq_windows, ant_arrays)
    end
end
