# Auxiliary tables count continuous days from RDATE; UV_DATA instead uses DATE + TIME.
_idi_datetime(rdate::Date, days::Real) =
    DateTime(rdate) + Millisecond(round(Int, ustrip(u"ms", Float64(days) * u"d")))
_idi_datetimes(rdate::Date, days) = map(d -> _idi_datetime(rdate, d), days)
_idi_seconds(days) = Float64.(days) .* u"d" .|> u"s"

# Fall back to ARRAY_GEOMETRY because some writers omit RDATE from auxiliary tables.
function _reference_date(uv::UVData, hdr::FITSHeader)
    haskey(hdr, "RDATE") && return parse_fits_date(hdr["RDATE"])
    dates = FITS(uv.path) do fits
        hdrs = [read_header(fits[i]) for i in 1:length(fits) if name(fits[i]) == "ARRAY_GEOMETRY"]
        isempty(hdrs) && error("no ARRAY_GEOMETRY table supplies the missing RDATE in $(uv.path)")
        all(h -> haskey(h, "RDATE"), hdrs) ||
            error("an ARRAY_GEOMETRY table has no RDATE in $(uv.path)")
        unique(parse_fits_date(h["RDATE"]) for h in hdrs)
    end
    length(dates) == 1 ||
        error("ARRAY_GEOMETRY tables disagree on RDATE in $(uv.path): $(join(dates, ", "))")
    only(dates)
end

function _idi_table(uv::UVData, extname::AbstractString)
    FITS(uv.path) do fits
        haskey(fits, extname) || error("No $extname table in $(uv.path)")
        hdu = unique_hdu(fits, extname)
        tbl = StructArrays.fromtable(hdu)
        # Readers do not expose a frequency-setup dimension.
        hasproperty(tbl, :FREQID) && !allequal(tbl.FREQID) &&
            error("$extname has rows with several FREQIDs $(unique(tbl.FREQID)): multi-FREQID files not supported")
        (tbl, read_header(hdu))
    end
end

# Recover concrete static-array types from header-defined shapes.
_svectors(::Type{T}, col, n::Integer) where {T} = _svectors(T, col, Val(Int(n)))
_svectors(::Type{T}, col, ::Val{N}) where {T,N} = map(x -> SVector{N,T}(x), col)
_smatrices(::Type{T}, col, n::Integer, m::Integer) where {T} = _smatrices(T, col, Val(Int(n)), Val(Int(m)))
_smatrices(::Type{T}, col, ::Val{N}, ::Val{M}) where {T,N,M} = map(x -> SMatrix{N,M,T}(x), col)

_check_length(col, n, what) = isempty(col) || length(first(col)) == n ||
    error("$what has $(length(first(col))) values per row, expected $n")

"""
    _blank_filled(x) -> Bool

Whether a decoded value consists entirely of FITS blank-fill bytes (`0x20`).
"""
_blank_filled(x::AbstractString) = all(==(' '), x)
_blank_filled(x::AbstractArray) = all(_blank_filled, x)
_blank_filled(x::Real) = all(==(0x20), reinterpret(NTuple{sizeof(x),UInt8}, x))

"""
    _npol(tbl, hdr, what, cols_2) -> 1 or 2

Read `NO_POL` and validate it against the second-polarization columns. Zero-repeat columns count as
unpopulated; empty tables are validated from the header alone.
"""
function _npol(tbl, hdr, what, cols_2)
    haskey(hdr, "NO_POL") ||
        error("$what has no NO_POL keyword: how many polarizations its numbered columns carry cannot be resolved")
    npol = Int(hdr["NO_POL"])
    npol ∈ (1, 2) || error("$what declares NO_POL=$npol, expected 1 or 2")
    for c in cols_2
        width = hasproperty(tbl, c) && !isempty(tbl) ? length(first(getproperty(tbl, c))) : nothing
        if npol == 2
            hasproperty(tbl, c) && width != 0 ||
                error("$what declares NO_POL=2 but its $c column is " *
                      (hasproperty(tbl, c) ? "zero-repeat (no values per row)" : "absent"))
        else
            isnothing(width) || width == 0 ||
                error("$what declares NO_POL=1 but carries a populated $c column ($width values per row)")
        end
    end
    npol
end


"""
    band_frequencies(uv::UVData) -> SVector of frequencies, one per band

Return `REF_FREQ + BANDFREQ` in Float64 precision. These are the reference frequencies of the
`interferometer_model` phase-delay polynomials, not band-centre frequencies.
"""
function band_frequencies(uv::UVData)
    FITS(uv.path) do fits
        hdu = unique_hdu(fits, haskey(fits, "FREQUENCY") ? "FREQUENCY" : "AIPS FQ")
        tbl = StructArrays.fromtable(hdu)
        length(tbl) == 1 || error("$(length(tbl)) rows in the frequency table: multi-FREQID files not supported")
        row = only(tbl)
        bandfreq = @oget row[S"BANDFREQ"] row[S"IF FREQ"]
        ref_freq = @oget frequency(uv.header) read_header(hdu)["REF_FREQ"] * u"Hz"
        SVector{length(bandfreq)}(Float64.(bandfreq) .* u"Hz" .+ ref_freq)
    end
end

"""
    interferometer_model(uv::UVData) -> StructArray

Correlator delay and phase polynomials, one row per interval and antenna.

Columns:
- `time`: interval start and zero epoch; evaluate at `dt = t - time` in seconds.
- `interval`: length of the interval.
- `source_rawid`, `antenna_no`: raw FITS ids (`SOURCE_ID` matches `sources(uv)`).
- `gdelay_1/2`: group-delay polynomial per polarization, coefficient `k` in `s/sᵏ`.
- `grate_1/2`: its term-by-term time derivative, coefficient `k` in `(s/s)/sᵏ`.
- `pdelay_1/2`: phase-delay polynomial, `[coefficient, band]`, coefficient `k` in `turns/sᵏ`.
  Band `b` uses the reference frequency `band_frequencies(uv)[b]`.
- `prate_1/2`: its time derivative, `[coefficient, band]`, in `Hz/sᵏ`.

The `*_2` columns exist only when `NO_POL = 2`.

Polynomial coefficients are dimensionless numbers (their units differ per coefficient), all other
columns carry units.
"""
function interferometer_model(uv::UVData)
    tbl, hdr = _idi_table(uv, "INTERFEROMETER_MODEL")
    npoly, nband = hdr["NPOLY"], hdr["NO_BAND"]
    npol = _npol(tbl, hdr, "INTERFEROMETER_MODEL", (:GDELAY_2, :GRATE_2, :PDELAY_2, :PRATE_2))
    _check_length(tbl.GDELAY_1, npoly, "INTERFEROMETER_MODEL GDELAY_1")
    _check_length(tbl.PDELAY_1, npoly * nband, "INTERFEROMETER_MODEL PDELAY_1")
    if npol == 2
        _check_length(tbl.GDELAY_2, npoly, "INTERFEROMETER_MODEL GDELAY_2")
        _check_length(tbl.PDELAY_2, npoly * nband, "INTERFEROMETER_MODEL PDELAY_2")
    end
    poly(col) = _svectors(Float64, col, npoly)
    # FITS lays out these matrices as `(coefficient, band)` in column-major order.
    polyband(col) = _smatrices(Float64, col, npoly, nband)
    StructArray((;
        time = _idi_datetimes(_reference_date(uv, hdr), tbl.TIME),
        interval = _idi_seconds(tbl.TIME_INTERVAL),
        source_rawid = Int.(tbl.SOURCE_ID),
        antenna_no = Int.(tbl.ANTENNA_NO),
        gdelay_1 = poly(tbl.GDELAY_1), (npol == 2 ? (; gdelay_2 = poly(tbl.GDELAY_2)) : (;))...,
        grate_1 = poly(tbl.GRATE_1), (npol == 2 ? (; grate_2 = poly(tbl.GRATE_2)) : (;))...,
        pdelay_1 = polyband(tbl.PDELAY_1), (npol == 2 ? (; pdelay_2 = polyband(tbl.PDELAY_2)) : (;))...,
        prate_1 = polyband(tbl.PRATE_1), (npol == 2 ? (; prate_2 = polyband(tbl.PRATE_2)) : (;))...,
    ))
end

"""
    model_comps(uv::UVData) -> StructArray

Correlator model components, one row per interval and antenna. Join with
`interferometer_model(uv)` on `(time, antenna_no, source_rawid)`.

Columns: `time`, `source_rawid`, `antenna_no`, `atmos`/`datmos` (troposphere), `gdelay`/`grate`
(geometry), `clock_1/2`/`dclock_1/2` (per-polarization clock). Rates are in s/s, i.e. dimensionless.
The `*_2` columns exist only when `NO_POL = 2`.

The nominal constant-term relation is `gdelay_1[1] == gdelay + atmos - clock_1`, though writers may
not close it exactly. `time` is the interval start.
"""
function model_comps(uv::UVData)
    tbl, hdr = _idi_table(uv, "MODEL_COMPS")
    npol = _npol(tbl, hdr, "MODEL_COMPS", (:CLOCK_2, :DCLOCK_2))
    StructArray((;
        time = _idi_datetimes(_reference_date(uv, hdr), tbl.TIME),
        source_rawid = Int.(tbl.SOURCE_ID),
        antenna_no = Int.(tbl.ANTENNA_NO),
        atmos = tbl.ATMOS .* u"s", datmos = tbl.DATMOS,
        gdelay = tbl.GDELAY .* u"s", grate = tbl.GRATE,
        clock_1 = tbl.CLOCK_1 .* u"s", dclock_1 = tbl.DCLOCK_1,
        (npol == 2 ? (; clock_2 = tbl.CLOCK_2 .* u"s", dclock_2 = tbl.DCLOCK_2) : (;))...,
    ))
end

"""
    calc_table(uv::UVData) -> StructArray

Earth-orientation and time-scale inputs to the correlator model, one row per UTC day.

Columns: `time`, `ut1_utc`, `iat_utc`, `a1_iat`, `xp`/`yp` (polar motion), `dpsi`/`deps` and their
rates (celestial pole offsets in the classical nutation convention; zero when none were applied).
The undocumented `UT1 TYPE` / `WOB TYPE` character flags are not exposed.
"""
function calc_table(uv::UVData)
    tbl, hdr = _idi_table(uv, "CALC")
    _check_length(tbl.WOBXY, 2, "CALC WOBXY")
    StructArray((;
        time = _idi_datetimes(_reference_date(uv, hdr), tbl.TIME),
        ut1_utc = tbl.var"UT1-UTC" .* u"s",
        iat_utc = tbl.var"IAT-UTC" .* u"s",
        a1_iat = tbl.var"A1-IAT" .* u"s",
        xp = first.(tbl.WOBXY) .* u"arcsecond",
        yp = last.(tbl.WOBXY) .* u"arcsecond",
        dpsi = tbl.DPSI .* u"rad", ddpsi = tbl.DDPSI .* u"rad/s",
        deps = tbl.DEPS .* u"rad", ddeps = tbl.DDEPS .* u"rad/s",
    ))
end

"""
    phase_cal(uv::UVData) -> StructArray

Injected phase-calibration tones, one row per record and antenna.

Columns:
- `time`, `interval`: the record's time tag and its length.
- `source_rawid`, `antenna_no`.
- `freq_1/2`: tone frequencies per polarization, `[tone, band]`.
- `pcal_1/2`: complex tone values per polarization, same shape.
- `cable_cal`: cable-length correction; unavailable readings are NaN.

The `*_2` columns exist only when `NO_POL = 2`. Cable delay adds to tone delay:
`τ_corrected = τ_pcal + cable_cal`.

Lower-sideband tones are converted to ascending sky-frequency order. Ambiguous writer conventions,
NaN-padded transforms, and multi-FREQID files are rejected.

`STATE_1/2` (all NaN in difx2fits output) and `PC_RATE_1/2` are not exposed.
"""
function phase_cal(uv::UVData)
    tbl, hdr = _idi_table(uv, "PHASE-CAL")
    ntone, nband = hdr["NO_TONES"], hdr["NO_BAND"]
    npol = _npol(tbl, hdr, "PHASE-CAL", (:PC_FREQ_2, :PC_REAL_2, :PC_IMAG_2))
    _check_length(tbl.PC_FREQ_1, ntone * nband, "PHASE-CAL PC_FREQ_1")
    npol == 2 && _check_length(tbl.PC_FREQ_2, ntone * nband, "PHASE-CAL PC_FREQ_2")
    # FITS lays out these matrices as `(tone, band)` in column-major order.
    tones(::Type{T}, col) where {T} = _smatrices(T, col, ntone, nband)
    freq_1 = tones(Float64, tbl.PC_FREQ_1)
    freq_2 = npol == 2 ? tones(Float64, tbl.PC_FREQ_2) : nothing
    lsb = _lsb_bands(uv, nband)
    corrvers = lsb === nothing ? nothing : _corrvers(uv)
    ops_1 = _tone_sideband_ops(lsb, freq_1, corrvers, "PC_FREQ_1")
    ops_2 = npol == 2 ? _tone_sideband_ops(lsb, freq_2, corrvers, "PC_FREQ_2") : nothing
    tonevals(re, ims, ops) = map(m -> _tones_to_sky(m, ops), tones(ComplexF32, map((r, i) -> complex.(r, i), re, ims)))
    StructArray((;
        time = _idi_datetimes(_reference_date(uv, hdr), tbl.TIME),
        interval = _idi_seconds(tbl.TIME_INTERVAL),
        source_rawid = Int.(tbl.SOURCE_ID),
        antenna_no = Int.(tbl.ANTENNA_NO),
        freq_1 = map(m -> _tonefreqs_to_sky(m, ops_1), freq_1) .* u"Hz",
        (npol == 2 ? (; freq_2 = map(m -> _tonefreqs_to_sky(m, ops_2), freq_2) .* u"Hz") : (;))...,
        pcal_1 = tonevals(tbl.PC_REAL_1, tbl.PC_IMAG_1, ops_1),
        (npol == 2 ? (; pcal_2 = tonevals(tbl.PC_REAL_2, tbl.PC_IMAG_2, ops_2)) : (;))...,
        cable_cal = tbl.CABLE_CAL .* u"s",
    ))
end

# Return lower-sideband membership, or `nothing` for the all-USB fast path.
function _lsb_bands(uv::UVData, nband::Integer)
    fws = uv.freq_windows
    length(fws) == nband ||
        error("the file has $(length(fws)) frequency windows but the table declares NO_BAND=$nband: " *
              "the per-band sideband cannot be resolved. A file with several FREQUENCY rows (several " *
              "FREQIDs) reads this way, and multi-FREQID files are a known unsupported case of the " *
              "auxiliary-table readers")
    any(fw -> fw.sideband < 0, fws) || return nothing
    Bool[fw.sideband < 0 for fw in fws]
end

@enum _ToneSidebandOp tone_unchanged tone_values_only tone_values_and_freqs
@enum _ToneOrder tone_ascending tone_descending tone_unordered tone_inconsistent

"""
    _tone_sideband_ops(lsb, freqs, corrvers, what) -> nothing, or a per-band vector of ops

Classify the transform for each lower-sideband PHASE-CAL band. Descending tone frequencies use the
classic transform; ascending frequencies use the correlator version. Unidentified multi-tone
writers, inconsistent ordering, and padded axes that require reversal are errors.
"""
function _tone_sideband_ops(lsb, freqs, corrvers, what)
    lsb === nothing && return nothing
    isempty(freqs) && return nothing
    version = _difx_version(corrvers)
    classified = map(enumerate(lsb)) do (b, is_lsb)
        is_lsb || return (tone_unchanged, false)
        orders = unique(_tone_order(m[:, b]) for m in freqs)
        order = length(orders) == 1 ? only(orders) : tone_inconsistent
        order === tone_ascending || order === tone_descending ||
            error("$what band $b is lower-sideband, but its tone frequencies are " *
                  (order === tone_inconsistent ?
                       "not consistently monotonic over the table (orders seen: $(join(orders, ", ")))" :
                       "neither strictly ascending nor strictly descending (row 1: $(freqs[1][:, b]))") *
                  "; writer convention cannot be resolved")
        op, undetermined = if order === tone_descending
            (tone_values_and_freqs, false)
        elseif version === nothing && _is_difx_ra(corrvers)
            (tone_values_only, false)
        elseif version === nothing && size(first(freqs), 1) == 1
            (tone_unchanged, true)
        elseif version === nothing
            says = corrvers === nothing ? "no CORRVERS HISTORY card in the primary header" :
                                          "CORRVERS = $corrvers names no release"
            error("$what band $b is lower-sideband with ascending tone frequencies, and the file does " *
                  "not identify its correlator version ($says). Such a band means opposite things " *
                  "depending on the writer, and no table property distinguishes them")
        elseif version < v"2.1"
            (tone_values_only, false)
        else
            (tone_unchanged, false)
        end
        op === tone_unchanged || all(m -> all(isfinite, m[:, b]), freqs) ||
            error("$what band $b is lower-sideband and needs its tone axis reversed, but the axis is " *
                  "NaN-padded (row 1: $(freqs[1][:, b]))")
        (op, undetermined)
    end
    ops = first.(classified)
    undetermined = findall(last, classified)
    isempty(undetermined) ||
        @warn("$what: single tone lower-sideband bands have an undetermined phase convention and " *
              "are returned unchanged",
              bands=undetermined, corrvers)
    ops
end

function _tone_order(freqs)
    fs = DataManipulation.filterview(isfinite, freqs)
    length(fs) ≤ 1 && return tone_ascending
    allunique(fs) || return tone_unordered
    issorted(fs) ? tone_ascending : issorted(fs; rev=true) ? tone_descending : tone_unordered
end

"""
    _corrvers(uv::UVData) -> the file's raw correlator version string, or `nothing`

Read `CORRVERS` from primary-header HISTORY cards. Return `nothing` when absent.
"""
function _corrvers(uv::UVData)
    hdr = FITS(uv.path) do fits
        read_header(fits[1], String) # FITSHeader drops HISTORY text.
    end
    for i in 1:80:length(hdr)
        card = rstrip(hdr[i:min(i + 79, end)])
        m = match(r"^HISTORY\s+CORRVERS\s*[=:]\s*(.*?)\s*$", card)
        m === nothing || return strip(m[1], ['\'', ' '])
    end
    nothing
end

"""
    _difx_version(corrvers) -> VersionNumber, or `nothing` when the string names no release

Parse a case-insensitive optional `DiFX-` prefix followed by `x.y` or `x.y.z`.
"""
_difx_version(::Nothing) = nothing
function _difx_version(corrvers::AbstractString)
    m = match(r"^(?:difx[-_ ]?)?v?(\d+\.\d+(?:\.\d+)?)$"i, strip(corrvers))
    m === nothing ? nothing : VersionNumber(m[1])
end

"""
    _is_difx_ra(corrvers) -> Bool

Whether `corrvers` names the RadioAstron DiFX branch.
"""
_is_difx_ra(::Nothing) = false
_is_difx_ra(corrvers::AbstractString) = occursin(r"^difx[-_ ]?ra$"i, strip(corrvers))

"""
    _tones_to_sky(pcal, ops) -> pcal in the sky-frequency convention

Conjugate and reverse tone values for bands whose operation requires it.
"""
_tones_to_sky(m::SMatrix, ::Nothing) = m
_tones_to_sky(m::SMatrix{NT,NB}, ops::AbstractVector{_ToneSidebandOp}) where {NT,NB} =
    SMatrix{NT,NB}(ntuple(Val(NT*NB)) do i
        t, b = mod1(i, NT), cld(i, NT)
        ops[b] === tone_unchanged ? m[t, b] : conj(m[NT + 1 - t, b])
    end)

"""
    _tonefreqs_to_sky(freqs, ops) -> PC_FREQ in ascending sky order

Reverse frequencies only when values and frequencies both require transformation.
"""
_tonefreqs_to_sky(m::SMatrix, ::Nothing) = m
_tonefreqs_to_sky(m::SMatrix{NT,NB}, ops::AbstractVector{_ToneSidebandOp}) where {NT,NB} =
    SMatrix{NT,NB}(ntuple(Val(NT*NB)) do i
        t, b = mod1(i, NT), cld(i, NT)
        ops[b] === tone_values_and_freqs ? m[NT + 1 - t, b] : m[t, b]
    end)

"""
    system_temperature(uv::UVData) -> StructArray

System temperatures from `SYSTEM_TEMPERATURE`: one row per (record, antenna), with `tsys_1/2` a
vector of one value per band, per polarization. `tsys_2` exists only when the table declares
`NO_POL = 2` — a single-polarization file returns `tsys_1` alone (`hasproperty(ts, :tsys_2)` is
the test).

Values are returned as recorded, including sentinels.

`TANT_1/2` (all NaN in difx2fits output) are not exposed.
"""
function system_temperature(uv::UVData)
    tbl, hdr = _idi_table(uv, "SYSTEM_TEMPERATURE")
    nband = hdr["NO_BAND"]
    npol = _npol(tbl, hdr, "SYSTEM_TEMPERATURE", (:TSYS_2,))
    _check_length(tbl.TSYS_1, nband, "SYSTEM_TEMPERATURE TSYS_1")
    npol == 2 && _check_length(tbl.TSYS_2, nband, "SYSTEM_TEMPERATURE TSYS_2")
    StructArray((;
        time = _idi_datetimes(_reference_date(uv, hdr), tbl.TIME),
        interval = _idi_seconds(tbl.TIME_INTERVAL),
        source_rawid = Int.(tbl.SOURCE_ID),
        antenna_no = Int.(tbl.ANTENNA_NO),
        tsys_1 = _svectors(Float32, tbl.TSYS_1, nband) .* u"K",
        (npol == 2 ? (; tsys_2 = _svectors(Float32, tbl.TSYS_2, nband) .* u"K") : (;))...,
    ))
end

"""
    gain_curve(uv::UVData) -> StructArray

Antenna gain curves from `GAIN_CURVE`: one row per antenna.

Columns: `antenna_no`, `dpfu_1/2` (sensitivity, one per band, per polarization),
`gain_1/2` (`[coefficient, band]` polynomial coefficients of the relative gain), `nterm_1/2`
(number of coefficients actually used, per band) and `x_typ_1/2`, `y_typ_1/2` (what the polynomial
is a function of, per band). The `*_2` columns exist only when the table declares `NO_POL = 2` — a
single-polarization file returns the `*_1` ones alone (`hasproperty(gc, :dpfu_2)` is the test).

Only polynomial curves (`TYPE = 2`) are supported; tabulated ones live in `X_VAL`/`Y_VAL`, which
this reader does not expose.
"""
function gain_curve(uv::UVData)
    tbl, hdr = _idi_table(uv, "GAIN_CURVE")
    nband, ntab = hdr["NO_BAND"], hdr["NO_TABS"]
    npol = _npol(tbl, hdr, "GAIN_CURVE", (:TYPE_2, :NTERM_2, :X_TYP_2, :Y_TYP_2, :GAIN_2, :SENS_2))
    _check_length(tbl.GAIN_1, ntab * nband, "GAIN_CURVE GAIN_1")
    npol == 2 && _check_length(tbl.GAIN_2, ntab * nband, "GAIN_CURVE GAIN_2")
    all(t -> all(==(2), t), tbl.TYPE_1) && (npol == 1 || all(t -> all(==(2), t), tbl.TYPE_2)) ||
        error("GAIN_CURVE has entries with TYPE ≠ 2; only polynomial gain curves are supported")
    StructArray((;
        antenna_no = Int.(tbl.ANTENNA_NO),
        nterm_1 = _svectors(Int, tbl.NTERM_1, nband),
        (npol == 2 ? (; nterm_2 = _svectors(Int, tbl.NTERM_2, nband)) : (;))...,
        x_typ_1 = _svectors(Int, tbl.X_TYP_1, nband),
        (npol == 2 ? (; x_typ_2 = _svectors(Int, tbl.X_TYP_2, nband)) : (;))...,
        y_typ_1 = _svectors(Int, tbl.Y_TYP_1, nband),
        (npol == 2 ? (; y_typ_2 = _svectors(Int, tbl.Y_TYP_2, nband)) : (;))...,
        gain_1 = _smatrices(Float32, tbl.GAIN_1, ntab, nband),
        (npol == 2 ? (; gain_2 = _smatrices(Float32, tbl.GAIN_2, ntab, nband)) : (;))...,
        dpfu_1 = _svectors(Float32, tbl.SENS_1, nband) .* u"K/Jy",
        (npol == 2 ? (; dpfu_2 = _svectors(Float32, tbl.SENS_2, nband) .* u"K/Jy") : (;))...,
    ))
end

"""
    weather(uv::UVData) -> StructArray

Surface meteorology from `WEATHER`: one row per (record, antenna), with `temperature`, `pressure`,
`dewpoint`, `wind_velocity`, `wind_direction`, plus `wind_gust` and `precipitation` for the files
that carry those (they are not Memo 114 columns).

All-zero records (a station with no working met sensors) are returned as they are — deciding
whether to trust a record is the consumer's call. `WVR_H2O` and `IONOS_ELECTRON` are zero-length in
difx2fits output and are not exposed.
"""
function weather(uv::UVData)
    tbl, hdr = _idi_table(uv, "WEATHER")
    optional = (;
        (hasproperty(tbl, :WIND_GUST) ? (; wind_gust = tbl.WIND_GUST .* u"m/s") : (;))...,
        (hasproperty(tbl, :PRECIPITATION) ? (; precipitation = tbl.PRECIPITATION .* u"cm") : (;))...,
    )
    StructArray((;
        time = _idi_datetimes(_reference_date(uv, hdr), tbl.TIME),
        interval = _idi_seconds(tbl.TIME_INTERVAL),
        antenna_no = Int.(tbl.ANTENNA_NO),
        temperature = tbl.TEMPERATURE .* u"°C",
        pressure = tbl.PRESSURE .* u"mbar",
        dewpoint = tbl.DEWPOINT .* u"°C",
        wind_velocity = tbl.WIND_VELOCITY .* u"m/s",
        wind_direction = tbl.WIND_DIRECTION .* u"°",
        optional...,
    ))
end

"""
    flags(uv::UVData) -> StructArray

The `FLAG` table as a time-range predicate: one row per flag, with `antenna_no`, `source_rawid`
(0 = all sources), `timerange::ClosedInterval{DateTime}` and `reason`.

Band- or polarization-specific rows are widened to whole-antenna flags with a warning. Per-channel
flags are rejected. Entirely blank-fill rows are skipped with a warning.
"""
function flags(uv::UVData)
    tbl, hdr = _idi_table(uv, "FLAG")
    isblank = map(r -> all(_blank_filled, r), tbl)
    any(isblank) &&
        @warn("FLAG rows that are entirely blank fill were skipped: an uninitialised placeholder row " *
              "states no flag", nblank=count(isblank), ntotal=length(tbl), path=uv.path)
    tbl = DataManipulation.filterview(r -> !all(_blank_filled, r), tbl)
    for (i, r) in enumerate(tbl)
        r.ANTS[1] > 0 && r.ANTS[2] == 0 ||
            error("FLAG row $i has ANTS=$(r.ANTS): only whole-antenna flags are supported")
        all(==(0), r.CHANS) ||
            error("FLAG row $i is a per-channel flag: CHANS=$(r.CHANS) (BANDS=$(r.BANDS), " *
                  "PFLAGS=$(r.PFLAGS)); per-channel flag application is required")
    end
    widened = DataManipulation.filterview(
        r -> !(all(==(1), r.BANDS) && all(==(1), r.PFLAGS)), tbl)
    nwidened = length(widened)
    widened_seconds = sum(r -> ustrip(u"s", _idi_seconds(r.TIMERANG[2] - r.TIMERANG[1])),
                          widened; init=0.0)
    nwidened > 0 && @warn("FLAG rows narrower than the whole antenna were widened to it (over-flagging)",
                          nwidened, ntotal=length(tbl), antenna_seconds=widened_seconds, path=uv.path)
    rdate = _reference_date(uv, hdr)
    StructArray((;
        antenna_no = map(a -> Int(a[1]), tbl.ANTS),
        source_rawid = Int.(tbl.SOURCE_ID),
        timerange = map(tr -> ClosedInterval(_idi_datetime(rdate, tr[1]), _idi_datetime(rdate, tr[2])), tbl.TIMERANG),
        reason = String.(strip.(tbl.REASON)),
    ))
end
