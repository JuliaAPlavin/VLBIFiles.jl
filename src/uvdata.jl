"""
    uvw_wavelengths(uvw, freq) -> dimensionless wavelengths

Convert a UVW coordinate to wavelengths at the given frequency.
- `uvw::Unitful.Time` (FITS-IDI convention, light-travel time): returns `uvw * freq`.
- `uvw::Unitful.Length` (e.g. meters): returns `uvw / (c / freq)`.

Broadcast for vector quantities (e.g., a `UVW`).
"""
uvw_wavelengths(uvw::Unitful.Time,   freq::Unitful.Frequency) = NoUnits(uvw * freq)
# Use uvw / (c/freq) rather than uvw*freq/c — keeps the intermediate at moderate
# magnitude, avoiding Float32 precision loss for typical VLBI baselines.
uvw_wavelengths(uvw::Unitful.Length, freq::Unitful.Frequency) = NoUnits(uvw / (u"c" / freq))


Base.@kwdef struct FrequencyWindow
    freqid::Int
    ix::Int
    freq::typeof(1f0u"Hz")
    width::typeof(1f0u"Hz")
    nchan::Int16
    sideband::Int8
    crpix::Float32 = 1f0
end

frequency(fw::FrequencyWindow, kind::Symbol=:reference) = if kind == :reference
    fw.freq
elseif kind == :average
    @assert fw.nchan > 0
    cdelt = fw.sideband * fw.width / fw.nchan
    fw.freq + cdelt * ((fw.nchan + 1) / 2f0 - fw.crpix)
else
    error("Unsupported kind: $kind")
end

function frequency(fw::FrequencyWindow, ::Type{Interval})
    @assert fw.nchan > 0
    cdelt = fw.sideband * fw.width / fw.nchan
    lo = fw.freq + cdelt * (1 - fw.crpix) - cdelt / 2
    hi = fw.freq + cdelt * (fw.nchan - fw.crpix) + cdelt / 2
    return min(lo, hi) .. max(lo, hi)
end

frequency(freq::AbstractVector{<:VLBIFiles.FrequencyWindow}, ::Type{Interval}) = @p freq flatmap(endpoints(frequency(_, Interval))) extrema Interval(__...)

function frequencies(fw::FrequencyWindow)
    @assert fw.nchan > 0
    cdelt = fw.sideband * fw.width / fw.nchan
    return Float64(fw.freq) .+ ((1:fw.nchan) .- fw.crpix) .* cdelt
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

# representative freq is the band center (mean over all channels), not the mean of per-window references
VLBIData._aggfreq(freq_specs::AbstractVector{<:FrequencyWindow}) = FrequencyWindow(
    0, 0,
    mean(frequencies(freq_specs)),
    (@p freq_specs map(_.width) sum),
    1,
    (@p freq_specs map(_.sideband) uniqueonly),
    1f0,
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
ICRSCoords(h::UVHeader) = ICRSCoords(h.fits["OBSRA"] * u"°", h.fits["OBSDEC"] * u"°")

"""
    parse_fits_date(str) -> Date

Parse a FITS date string (`DATE-OBS`, `RDATE`, ...) in either the modern `YYYY-MM-DD` form
(a time suffix is ignored) or the old `DD/MM/YY` one.
"""
function parse_fits_date(str::AbstractString)
    if occursin("/", str)
        # Old FITS format: DD/MM/YY (20th century)
        d = Date(str, dateformat"d/m/y")
        year(d) < 100 ? d + Year(1900) : d
    else
        # Modern format: YYYY-MM-DD (possibly with time suffix)
        Date(match(r"([\d-]+)", str).captures[1], dateformat"Y-m-d")
    end
end

function UVHeader(fh::FITSHeader)
    if (@oget fh["XTENSION"]) == "BINTABLE" && (@oget fh["EXTNAME"]) ∈ ["UV_DATA", "AIPS UV"]
        # FITS IDI
    else
        # uvfits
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
        @warn "Antennas with ORBPARM detected, be careful" hdu_row.ORBPARM hdu_row.ANNAME
    end
    poltypes = haskey(hdu_row, :POLTYA) ? Symbol.((hdu_row.POLTYA, hdu_row.POLTYB)) : (:UNK, :UNK)
    # POLAA/POLAB are E(nband) per FITS-IDI v3; AIPS AN may carry scalars.
    # Use `first` to take the band-1 entry uniformly.
    feed_offsets = haskey(hdu_row, :POLAA) ?
        deg2rad.((Float64(first(hdu_row.POLAA)), Float64(first(hdu_row.POLAB)))) :
        (NaN, NaN)
    Antenna(; name=Symbol(hdu_row.ANNAME), xyz=hdu_row.STABXYZ, mount_type=VLBIData.AntennaMountType.T(hdu_row.MNTSTA), poltypes, feed_offsets)
end
Base.@kwdef struct AntArray
    name::String
    freq::typeof(1f0u"Hz")
    antennas::Dictionary{Int, Antenna}
    array_xyz::SVector{3, Float64} = SVector(NaN, NaN, NaN)
end

strfloat_to_float(x::Real) = x
strfloat_to_float(x::String) = parse(Float64, replace(x, "D" => "E"))

# Build one antenna array with correctly-numbered antennas. When an ANTENNA HDU is present (FITS-IDI v3),
# its ANTENNA_NO is the authoritative antenna number — matched to ARRAY_GEOMETRY by name (Memo 114: the
# names agree), and carrying the feed poltypes/offsets ARRAY_GEOMETRY lacks. The AIPS AN path has no
# ANTENNA HDU and numbers antennas by its own NOSTA (which must be distinct positive integers, §5).
#
# The ANTENNA table is time-ranged (Memo 114 §3.1), so a name may legitimately match several rows, and
# difx2fits in fact emits one identical block per correlator job — 51 rows per antenna on BL178AL (51
# jobs), 39 on BL178AT, 1 on the single-job BL178AC. Those rows are only usable here if they agree on
# everything this reader takes from them; anything else would make the antenna time-dependent, which
# `Antenna` cannot express, and is an error rather than a silent pick of the first row.
function AntArray(geom_hdu::TableHDU, array_ix::Integer, antenna_table)
    header = read_header(geom_hdu)
    rows = geom_hdu |> columntable |> StructArray
    antennas = if isnothing(antenna_table)
        allunique(rows.NOSTA) && all(>(0), rows.NOSTA) ||
            error("NOSTA must be distinct positive integers (Memo 114 §5), got $(rows.NOSTA)")
        dictionary(Int.(rows.NOSTA) .=> map(Antenna, rows))
    else
        dictionary(map(rows) do row
            ats = filter(r -> r.ARRAY == array_ix && strip(r.ANNAME) == strip(row.ANNAME), antenna_table)
            isempty(ats) &&
                error("ARRAY_GEOMETRY antenna $(strip(row.ANNAME)) of array $array_ix has no ANTENNA " *
                      "table row; Memo 114 has the two tables name the same antennas")
            at = first(ats)
            _antenna_fields(r) = (r.ANTENNA_NO, strip(r.POLTYA), strip(r.POLTYB), first(r.POLAA), first(r.POLAB))
            allequal(map(_antenna_fields, ats)) ||
                error("antenna $(strip(row.ANNAME)) of array $array_ix has $(length(ats)) ANTENNA table " *
                      "rows that disagree: ANTENNA_NO/POLTY/POLA are $(unique(map(_antenna_fields, ats))). " *
                      "Repeated rows are expected (difx2fits writes one per correlator job) but a " *
                      "time-dependent antenna cannot be represented here")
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
ant_by_name(a::AntArray, name::Symbol) = filteronly(ant -> ant.name == name, a.antennas)


function Baseline_from_fits(b::Real)
    bi = floor(Int, b)
    a1, a2 = bi ÷ 256, bi % 256
    return Baseline((a1, a2))
end
function Baseline_from_fits(b::Real, antarrays)
    bi = floor(Int, b)
    arri = round(Int, (b % 1) * 100) + 1
    a1, a2 = bi ÷ 256, bi % 256
    return Baseline(arri, (a1, a2), antarrays)
end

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


DateTime_from_DATE_TIME(DATE, TIME) = julian_day(Float64(DATE) + TIME)


Base.@kwdef struct UVData
    path::String
    header::UVHeader
    freq_windows::Vector{FrequencyWindow}
    ant_arrays::Vector{AntArray}
end

FITSIO.FITS(uvdata::UVData) = FITS(uvdata.path)

function read_freqs(uvh, fq_table; crpix)
    ref_freq = @oget frequency(uvh) read_header(fq_table)["REF_FREQ"]*u"Hz"
	fq_table = fq_table |> StructArrays.fromtable
    res = @p fq_table flatmap() do fq_row
		subrows = if any(x->x isa AbstractVector, fq_row)
			@p fq_row |> filter(_ isa AbstractVector) |> rowtable
		else
			[fq_row]
		end
		@p subrows |> enumerate |> map() do (ix, r)
	        total_bw = @oget r[S"TOTAL BANDWIDTH"] r[S"TOTAL_BANDWIDTH"]
	        ch_width = @oget r[S"CH WIDTH"] r[S"CH_WIDTH"]
	        curfreq = @oget r[S"IF FREQ"] r[S"BANDFREQ"]
	        # NO_CHAN (= MAXIS[FREQ]) is authoritative for the data matrix (Memo 114 §4.1.1); the FQ table's
	        # total_bw/ch_width can disagree when data was channel-averaged after the FQ table was written (Obit).
	        nchan = @something (@oget uvh.fits["NO_CHAN"]) Int(abs(total_bw) / abs(ch_width))
	        # AIPS FQ semantics (TABFQ.FOR read path): the axis descends iff CH WIDTH < 0 or SIDEBAND < 0.
	        # AIPS writes SIDEBAND = +1 always and keeps the direction in the sign of CH WIDTH, while
	        # TOTAL BANDWIDTH is meant to be unsigned (some writers emit it negative anyway). Most FITS-IDI
	        # FREQUENCY tables keep CH_WIDTH positive and carry the direction in SIDEBAND, but the WSRT/DZB
	        # (JIVE) files do it the AIPS way — SIDEBAND = +1 on every band and the sideband in the sign of
	        # CH_WIDTH — so the OR is what resolves them, and the branch is no dead code there. Verified on
	        # ep075f/ep087a (CH_WIDTH −,+,−,+…) and rp009 (+,−,+,−…): the CH_WIDTH < 0 bands hold the
	        # baseband cross-spectrum, and conjugating them (`_sideband_imsign`) makes the LSB and USB
	        # delays of a band pair agree for 93 % / 97 % / 99 % of the well-determined baselines.
	        sideband = ch_width < 0 || r.SIDEBAND < 0 ? -1 : +1
	        FrequencyWindow(;
                freqid=(@oget fq_row.FREQID 1),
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


function to_proper_stokes(stokes::Symbol, ant_arrays, bl::Baseline{Symbol})
    length(ant_arrays) == 1 || error("Modify poltypes in multi-array UVData is not supported")
    ant_array = only(ant_arrays)
    ants = ant_by_name.(Ref(ant_array), bl.antennas)
    poltypes_is =
        stokes == :RR ? (1, 1) :
        stokes == :LL ? (2, 2) :
        stokes == :RL ? (1, 2) :
        stokes == :LR ? (2, 1) :
        error("Unsupported stokes: $stokes")
    poltypes = map((a, i) -> a.poltypes[i], ants, poltypes_is)
    return Symbol(poltypes...)
end


function uvtable(uv::UVData)
    wt = uvtable_wide(uv)
    allequal(wt.source) ||
        @warn "narrow uvtable drops source identity; use uvtable_wide for multi-source files" path=uv.path
    stk = uv.header.stokes
    nch = uniqueonly(fw.nchan for fw in uv.freq_windows)
    # stokes_asis: when every antenna shares the same feeds, the file's stokes labels already match the
    # data, so skip the per-baseline feed translation; uniform-feed files (including linear/Stokes) use
    # their raw labels, and only mixed-feed arrays are translated.
    stokes_asis = length(@p uv.ant_arrays flatmap(_.antennas) map(_.poltypes) unique) == 1
    properstokes(s, bl) = stokes_asis ? s : to_proper_stokes(s, uv.ant_arrays, bl)
    @p begin
        wt
        flatmap() do r
            # one row per surviving (stokes, channel); `product` varies its first argument fastest, so the
            # order is IF → channel-within-IF → stokes-innermost. weight ≤ 0 is dropped; k and w computed once.
            @p Iterators.product(eachindex(stk), 1:nch, enumerate(uv.freq_windows)) filtermap() do (s, chan, (iif, fw))
                k = chan + nch*(iif - 1)
                w = r.weight[s, k]
                w > 0 || return nothing
                (; r.datetime,
                   stokes = properstokes(stk[s], r.baseline),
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

The file's visibility records, one row each, with the record's whole (stokes, channel) matrix kept
wide: `baseline`, `datetime`, `uvw`, `source`, `source_id`, `visibility`, `weight` (plus `int_time`
when the file has `INTTIM`). `source` is the source name as a `Symbol`, `source_id` the raw FITS id.
The two matrices are lazy views into the mmapped data block, keyed by `stokes` and by `freq` — one
frequency per channel, the bands concatenated in `uv.freq_windows` order.

The `freq` axis is **not sorted**: channels keep the order they have in the file, so within a
lower-sideband band the frequencies DESCEND (that band is written as a baseband spectrum), making the
axis non-monotonic across a mixed-sideband file. The values are put on the same sky convention by
conjugating those channels — see `_sideband_imsign`, which also explains why UVFITS files get no
conjugation at all.

This differs from AIPS FITLD, which instead reverses the channels of a lower-sideband band so that
every frequency axis ascends. The (freq, value) pairs are the same as AIPS's either way; only their
order within such a band differs, so a consumer that needs monotone frequencies sorts by `freq`.
"""
function uvtable_wide(uv::UVData)
    FITS(uv.path) do fits
        haskey(fits, "UV_DATA") ? _widetable_fitsidi(uv, fits) : _widetable_uvfits(uv, fits)
    end
end

ICRSCoords(uv::UVData) = ICRSCoords(uv.header)

"""
    sources(uv::UVData) -> Dictionary

The file's source catalogue: raw FITS source id => `(name::Symbol, coords::ICRSCoords)`. It is the
catalogue, not the data — a file may list sources whose visibilities it does not contain.
"""
function sources(uv::UVData)
    FITS(uv.path) do fits
        haskey(fits, "SOURCE") ? _sources_fitsidi(fits) : _sources_uvfits(uv, fits)
    end
end

function _sources_uvfits(uv::UVData, fits)
    _assert_single_source_uvfits(uv, fits)
    isnothing(uv.header.object) &&
        error("UVFITS file has no OBJECT card, its source has no name: $(uv.path)")
    dictionary([1 => (; name = Symbol(uv.header.object), coords = ICRSCoords(uv.header))])
end

# A per-row SOURCE random parameter (PTYPE card of the primary HDU) marks the multi-source UVFITS
# format: those ids and the AIPS SU table naming them are not read here, so no row could be given its
# true source — OBJECT is a placeholder ('MULTI') and the OBSRA/OBSDEC coords are meaningless.
function _assert_single_source_uvfits(uv, fits)
    h = read_header(GroupedHDU(fits.fitsfile, 1))
    any(i -> h["PTYPE$i"] == "SOURCE", 1:h["PCOUNT"]) &&
        error("UVFITS file carries a per-row SOURCE random parameter (multi-source format), which is not supported: $(uv.path)")
end

function _sources_fitsidi(fits)
    rows = StructArrays.fromtable(unique_hdu(fits, "SOURCE"))
    dictionary(Int(@oget r.SOURCE_ID r.var"ID_NO.") =>
               (name = Symbol(strip(r.SOURCE)), coords = ICRSCoords(r.RAEPO * u"°", r.DECEPO * u"°"))
               for r in rows)
end

# shared per-row helpers; `cols` is a column table (lazy or materialized).
_decode_uvw(cols)          = (k = uvw_keys(keys(cols)); map((u,v,w) -> SVector(u,v,w) .* u"s" .* u"c" .|> u"m",
                                                            cols[k[1]], cols[k[2]], cols[k[3]]))
_layout(uv)               = (length(uv.header.stokes),                        # n_stokes
                             uniqueonly(fw.nchan for fw in uv.freq_windows),   # nchan_per_IF
                             length(uv.freq_windows))                          # n_IF

# FITS-IDI UVW are light-travel seconds; refuse any other unit. The unit is what the card says, not
# how it is spelled: every real-observation file writes 'SECONDS', but Obit's ASDM→FITS-IDI converter
# writes it lowercase, so the comparison is case-insensitive. TUNIT may be absent (older files) or
# all-blank (Obit again) — a blank card states no unit, exactly like an absent one, and both are
# tolerated as seconds.
function _assert_uvw_seconds(fh, ks)
    accepted = ("SECONDS", "S", "SEC")
    units = Dict(strip(fh["TTYPE$i"]) => strip(@oget fh["TUNIT$i"] "") for i in 1:fh["TFIELDS"])
    for k in ks
        u = units[string(k)]
        isempty(u) || uppercase(u) ∈ accepted ||
            error("FITS-IDI UVW column $k has TUNIT=$u, expected $(join(accepted, ", ")) in any case, or no unit at all")
    end
end

# The data matrix is read positionally everywhere downstream: `_viscell` reshapes it as
# (COMPLEX, stokes, FREQ×BAND), `frequencies(freq_windows)` and `_sideband_imsign` lay their per-channel
# vectors out band-major to match. A file with permuted axes would be silently misread, hence this check.
# 'IF' is the legacy name Obit writes the band axis under (Memo 114 Table 12 calls it 'BAND').
_assert_idi_axis_order(axtypes, path) =
    length(axtypes) ≥ 4 && axtypes[1] == "COMPLEX" && axtypes[2] == "STOKES" &&
    axtypes[3] == "FREQ" && axtypes[4] ∈ ("BAND", "IF") ||
        error("UV_DATA axes are $(join(axtypes, ", ")) in $path, expected COMPLEX, STOKES, FREQ, BAND (or IF) first")

# L1 analysis cell: transform one record's L0 N-D array `nd` into a (stokes,channel) complex KeyedArray.
# `keyless_unname` hands FitsVMatrix the raw block so it can reshape COMPLEX/stokes/(FREQ×BAND) into its
# named (COMPLEX,stokes,channel) view (re/im combined on access). The stokes axis carries over from `nd`
# (same values); only `freq` is supplied fresh — the authoritative per-channel axis from freq_windows.
# `imsign` resolves the sideband convention of the values, alongside that of the axis (`_sideband_imsign`).
_viscell(nd, nc, ns, nt, frq, imsign) =
    KeyedArray(FitsVMatrix(keyless_unname(nd), nc, ns, nt, imsign); stokes=axiskeys(nd, :STOKES), freq=frq)

"""
    _sideband_imsign(freq_windows) -> a per-channel vector of ±1

The per-channel conjugation the FITS-IDI lower-sideband convention needs: `-1` on the channels of a
lower-sideband band, `+1` on every other channel. An all-upper-sideband file therefore gets all-`+1`
and its values pass through unchanged.

A correlator writes an LSB band as its BASEBAND cross-spectrum, whose channel axis runs DOWN in sky
frequency. Two things follow, and a reader owes the data **both**: the channel axis maps to descending
sky frequencies (`frequencies(::FrequencyWindow)` does that, via `cdelt = sideband·width/nchan`), and
the values are the complex conjugates of the sky-frequency visibilities — reversing a spectrum's
frequency axis conjugates its correlation. Doing only the first leaves a physical station delay with
opposite signs on the two sidebands: on BL178AC (VLBA 15 GHz, 8 IFs alternating LSB/USB) the per-IF
delay of KP–LA read +82…+106 ns on the four USB IFs and −90…−108 ns on the four LSB ones, and a
whole-band delay search saw a twin peak at 77–99 % of the true one.

The sign is applied to the imaginary part per channel, so weights (real) and flags (whole-antenna time
ranges) need no companion change.

The channel ORDER is left as the file has it — only the axis values descend within an LSB band.
PHASE-CAL is treated the other way round (`_tones_to_sky` reverses its tone axis) because its
frequencies are read from the file (`PC_FREQ`) instead of being synthesized from `freq_windows`, so
there it is the values that have to move to stay paired with them.

Unlike PHASE-CAL, this needs no per-writer classification (`_tone_sideband_ops`): every writer that
marks a band lower-sideband stores its visibilities in the baseband sense — the DiFX 2.1 fixes were
to difx2fits' PC table alone, and DiFX ≥ 2.2 stops emitting `SIDEBAND = -1` altogether. The marking
itself is not always `SIDEBAND = -1`: WSRT/DZB (JIVE) writes `SIDEBAND = +1` on every band and puts
the sideband in the sign of `CH_WIDTH`, which `read_freqs` resolves the same way (see there for the
delay statistic that confirms those bands are baseband too).
"""
_sideband_imsign(freq_windows) =
    flatmap(fw -> fill(fw.sideband < 0 ? Int8(-1) : Int8(1), fw.nchan), freq_windows)

function _widetable_fitsidi(uv, fits)
    length(unique(fw.freqid for fw in uv.freq_windows)) == 1 || error("multi-FREQID files not supported")
    hdu  = unique_hdu(fits, "UV_DATA")
    fh   = read_header(hdu)
    cols = lazycolumntable(hdu)                             # L0: FLUX/WEIGHT are faithful N-D KeyedArray columns
    _assert_uvw_seconds(fh, uvw_keys(keys(cols)))
    _assert_idi_axis_order(axis_types(fh), uv.path)
    n_stokes, nchan_per_IF, n_IF = _layout(uv); n_total = nchan_per_IF * n_IF
    n_complex = fh["MAXIS1"]
    # eager scalar metadata in one pread pass (FLUX/WEIGHT — the array columns — are dropped first)
    meta = materialize_columns(delete(cols, @o _.FLUX _.WEIGHT))
    baseline  = map(b -> Baseline_from_fits(b, uv.ant_arrays), meta.BASELINE)
    datetime  = julian_day.(meta.DATE .+ meta.TIME)
    uvw       = _decode_uvw(meta)
    # Memo 114 Table 12 names the column SOURCE_ID (JIVE writes that); difx2fits/AIPS write SOURCE
    source_id = Int.(@oget meta.SOURCE_ID meta.SOURCE)
    srcs = _sources_fitsidi(fits)                           # ids are the file's own, not necessarily 1:n
    source = map(sid -> srcs[sid].name, source_id)
    frq = frequencies(uv.freq_windows)                      # authoritative per-channel freq; stokes reused from each cell
    imsign = _sideband_imsign(uv.freq_windows)              # LSB bands: baseband spectrum → conjugate (all +1 if all USB)
    # L1: each cell is a `mapview` transform of the L0 N-D array — no `parent`, the lazy column is `mapview` itself
    visibility = mapview(nd -> _viscell(nd, n_complex, n_stokes, n_total, frq, imsign), cols.FLUX)
    weight = if haskey(cols, :WEIGHT)                        # separate WEIGHT N-D (per stokes, band)
        mapview(w -> KeyedArray(FitsWMatrixSep(keyless_unname(w), n_stokes, nchan_per_IF, n_total); stokes=axiskeys(w, :STOKES), freq=frq), cols.WEIGHT)
    else                                                     # embedded weight = 3rd COMPLEX entry of FLUX
        mapview(nd -> KeyedArray(FitsWMatrixEmb(keyless_unname(nd), n_complex, n_stokes, n_total); stokes=axiskeys(nd, :STOKES), freq=frq), cols.FLUX)
    end
    wt = StructArray((; baseline, datetime, uvw, source, source_id, visibility, weight))
    _finalize(wt, meta, uv)
end

function _widetable_uvfits(uv, fits)
    hdu  = GroupedHDU(fits.fitsfile, 1)
    cols = lazycolumntable(hdu)                             # L0: DATA is a faithful N-D KeyedArray column
    isnothing(cols) && error("UVFITS file is not mmappable")
    n_stokes, nchan_per_IF, n_IF = _layout(uv); n_total = nchan_per_IF * n_IF
    n_complex = read_header(hdu)["NAXIS2"]
    n_complex == 3 || error("UVFITS COMPLEX axis NAXIS2=$n_complex; only embedded-weight files (NAXIS2=3) are supported")
    # eager scalar metadata (the DATA array column is dropped first, stays lazy) — same call as FITS-IDI
    meta = materialize_columns(delete(cols, @o _.DATA))
    baseline  = map(b -> Baseline_from_fits(b, uv.ant_arrays), meta.BASELINE)
    date2     = haskey(meta, :_DATE) ? meta._DATE : 0
    # the two-word JD (DATE integer part + _DATE fraction) must be summed in Float64: both words
    # are Float32 on disk, but their sum (~2.45e6 days) has no Float32 representation.
    datetime  = julian_day.(Float64.(meta.DATE) .+ date2)
    uvw       = _decode_uvw(meta)
    source_id = fill(1, length(baseline))
    source = fill(only(_sources_uvfits(uv, fits)).name, length(baseline))   # errors on a multi-source file
    frq = frequencies(uv.freq_windows)
    # No sideband conjugation here: a UVFITS FREQ axis is a *sky* frequency axis as the file declares it
    # (`sideband` comes from an AIPS FQ SIDEBAND column, or from `sign(CDELT)` when there is no FQ table
    # at all), not the correlator's baseband axis. Files that genuinely run down in frequency exist and
    # carry sky-convention values — e.g. `test/data/0332-391.uvfits` (ATCA, CDELT < 0). The baseband
    # convention `_sideband_imsign` resolves is a FITS-IDI correlator-output one. Hence the all-`+1`
    # sign vector: every channel verbatim, whichever way its frequency axis runs.
    imsign = ones(Int8, n_total)
    visibility = mapview(nd -> _viscell(nd, n_complex, n_stokes, n_total, frq, imsign), cols.DATA)
    weight     = mapview(nd -> KeyedArray(FitsWMatrixEmb(keyless_unname(nd), n_complex, n_stokes, n_total); stokes=axiskeys(nd, :STOKES), freq=frq), cols.DATA)
    wt = StructArray((; baseline, datetime, uvw, source, source_id, visibility, weight))
    _finalize(wt, meta, uv)
end

# adds the optional int_time column and emits faithful warnings; `cols` is the row-metadata column table
function _finalize(wt, cols, uv)
    haskey(cols, :INTTIM) && (wt = @insert wt.int_time = cols.INTTIM .* u"s")
    issorted(wt.datetime)                   || @warn "visibility rows are not time-sorted" path=uv.path
    _has_noncanonical_baseline(wt.baseline) && @warn "some physical baselines appear in both orientations" path=uv.path
    wt
end

# §8 "canonical" = each physical baseline uses one orientation throughout (FringyFITS asserts this); flag
# if some {a,b} appears as both (a,b) and (b,a). Reads the already-decoded baselines (no raw-code re-decode).
function _has_noncanonical_baseline(baselines)
    prs = Set(VLBIData.antenna_names(bl) for bl in baselines)
    any(p -> p[1] != p[2] && (p[2], p[1]) ∈ prs, prs)
end

function load(::Type{UVData}, path)
    path = abspath(path)  # for RFC.File
    fits = FITS(path)
    header = let
        fh = if haskey(fits, "UV_DATA")
            read_header(unique_hdu(fits, "UV_DATA"))  # fits idi
        elseif haskey(fits, "AIPS UV")
            read_header(unique_hdu(fits, "AIPS UV"))  # VLA uvfits?.. don't really work
        else
            read_header(fits[1])  # uvfits
        end
        UVHeader(fh)
    end
    freq_crpix = get(axis_dict(header.fits, "FREQ"), "CRPIX", 1.0)
    fq_table = haskey(fits, "AIPS FQ") ? unique_hdu(fits, "AIPS FQ") :
               haskey(fits, "FREQUENCY") ? unique_hdu(fits, "FREQUENCY") : nothing
    freq_windows = if fq_table !== nothing
        read_freqs(header, fq_table; crpix=freq_crpix)
    else
        # No FQ table: construct from header FREQ axis
        fd = axis_dict(header.fits, "FREQ")
        nchan = @oget fd["NAXIS"] fd["MAXIS"]
        cdelt = fd["CDELT"]
        [FrequencyWindow(;
            freqid=1,
            ix=1,
            freq=Float32(fd["CRVAL"]) * u"Hz",
            width=Float32(nchan * abs(cdelt)) * u"Hz",
            nchan=Int16(nchan),
            sideband=Int8(sign(cdelt)),
            crpix=Float32(freq_crpix),
        )]
    end
    # POLAA/POLAB in the ANTENNA HDU are E(nband) per FITS-IDI v3; AntArray's `first` picks the band-1 entry.
    antenna_table = haskey(fits, "ANTENNA") ? (unique_hdu(fits, "ANTENNA") |> StructArrays.fromtable) : nothing
    ant_arrays = AntArray[]
    for i in Iterators.countfrom(1)
        hdu = try
            haskey(fits, "AIPS AN") ? fits["AIPS AN", i] : fits["ARRAY_GEOMETRY", i]
        catch err
            err isa FITSIO.CFITSIO.CFITSIOError && "illegal HDU number" == err.errmsgshort && break
            rethrow()
        end
        push!(ant_arrays, AntArray(hdu, i, antenna_table))
    end

    close(fits)

    UVData(; path, header, freq_windows, ant_arrays)
end
