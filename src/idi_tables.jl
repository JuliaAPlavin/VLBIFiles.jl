# Readers for the auxiliary FITS-IDI tables (AIPS Memo 114): the correlator a-priori model, the
# instrumental/monitoring data, and the flags. All are small (< 25 MB together for a full VLBA
# session), so they are read eagerly — unlike UV_DATA. Each returns a typed `StructArray` with the
# file's conventions resolved at read time (day-fraction epochs, band-major polynomial layouts,
# writer artefacts), so consumers never handle raw FITS quirks. Sentinel *values* are deliberately
# left alone: which readings to trust is the consumer's decision, documented per table below.
#
# KNOWN LIMITATION, shared by every reader here: a file with several `FREQUENCY` rows (several
# FREQIDs, i.e. several frequency setups in one file) is not supported. Each reader drops the FREQID
# column and would silently mix the setups' rows, so `_idi_table` refuses a table whose rows span
# several of them, `band_frequencies` refuses a multi-row FREQUENCY table, and `phase_cal` hits the
# band-count guard of `_lsb_bands` — `freq_windows` then holds every band of every FREQID while the
# table declares one FREQID's worth. Reading such a file means one frequency setup at a time, which
# these readers do not express yet.

# These tables count time in days from RDATE midnight, running *continuously* past it (up to
# 1.265 d for a 24 h session). UV_DATA instead resets its TIME at every midnight and must be joined
# as DATE+TIME — mixing the two conventions silently shifts a whole day. `DateTime` resolves to a
# millisecond, which the 120 s model grid (whole seconds) hits exactly; monitoring-table time tags
# are rounded to it.
_idi_datetime(rdate::Date, days::Real) = DateTime(rdate) + Millisecond(round(Int, Float64(days) * 86_400_000))
_idi_datetimes(rdate::Date, days) = map(d -> _idi_datetime(rdate, d), days)
_idi_seconds(days) = Float64.(days) .* 86400u"s"

# The epoch those TIME columns count from. Memo 114 has every auxiliary table carry `RDATE` in its own
# header, and every writer but one does — WSRT/DZB (JIVE) writes it in `ARRAY_GEOMETRY` alone, where
# §3.2 makes it mandatory, and its FLAG/SYSTEM_TEMPERATURE tables are datable only through that one.
# Taking it from there is exact rather than a guess: on all twelve FITS-IDI files at hand (difx2fits
# 1.5.4 through 2.9.0, the VLBA hardware correlator, DZB, SFXC, e-MERLIN) every table's RDATE equals
# the ARRAY_GEOMETRY one verbatim, and equals UV_DATA's DATE-OBS. Several arrays each carry their own
# ARRAY_GEOMETRY (and their own RDATE); they agree in every file seen, and disagreeing ones name no
# single epoch for a table that spans them.
function _reference_date(uv::UVData, hdr::FITSHeader)
    haskey(hdr, "RDATE") && return parse_fits_date(hdr["RDATE"])
    dates = FITS(uv.path) do fits
        hdrs = [read_header(fits[i]) for i in 1:length(fits) if name(fits[i]) == "ARRAY_GEOMETRY"]
        unique(parse_fits_date(h["RDATE"]) for h in hdrs if haskey(h, "RDATE"))
    end
    isempty(dates) &&
        error("the table has no RDATE keyword and neither has any ARRAY_GEOMETRY table of $(uv.path): " *
              "the epoch its TIME column counts from cannot be resolved")
    length(dates) == 1 ||
        error("the table has no RDATE keyword and the ARRAY_GEOMETRY tables of $(uv.path) disagree on " *
              "theirs ($(join(dates, ", "))): the epoch its TIME column counts from cannot be resolved")
    only(dates)
end

function _idi_table(uv::UVData, extname::AbstractString)
    FITS(uv.path) do fits
        haskey(fits, extname) || error("No $extname table in $(uv.path)")
        hdu = unique_hdu(fits, extname)
        tbl = StructArrays.fromtable(hdu)
        # rows of different FREQIDs would be silently mixed by the per-table readers, which drop the column
        hasproperty(tbl, :FREQID) && !allequal(tbl.FREQID) &&
            error("$extname has rows with several FREQIDs $(unique(tbl.FREQID)): multi-FREQID files not supported")
        (tbl, read_header(hdu))
    end
end

# Fixed-size columns: their shapes come from the table header, hence at runtime — the conversion goes
# behind a `Val` barrier so that the resulting column is still concretely typed.
_svectors(::Type{T}, col, n::Integer) where {T} = _svectors(T, col, Val(Int(n)))
_svectors(::Type{T}, col, ::Val{N}) where {T,N} = map(x -> SVector{N,T}(x), col)
_smatrices(::Type{T}, col, n::Integer, m::Integer) where {T} = _smatrices(T, col, Val(Int(n)), Val(Int(m)))
_smatrices(::Type{T}, col, ::Val{N}, ::Val{M}) where {T,N,M} = map(x -> SMatrix{N,M,T}(x), col)

_check_length(col, n, what) = isempty(col) || length(first(col)) == n ||
    error("$what has $(length(first(col))) values per row, expected $n")

"""
    _blank_filled(x) -> Bool

Whether a decoded table value is the file's **blank fill**: bytes of 0x20 (ASCII space) all the way
through, which is what a writer leaves where it never wrote a value at all.

The pattern is unmistakable once the column type is applied to it: 0x20202020 reads as 538976288 in
a `J` column and as 1.3563156e-19 in an `E` one, neither of which any real quantity takes, and a
character column reads as blanks. WSRT/DZB writes exactly one FLAG row per file and that row is
blank-filled in every field — `ANTS = [538976288, 538976288]`, `TIMERANG = [1.36e-19, 1.36e-19]`,
`REASON` blank — i.e. an uninitialised placeholder standing where a table with no flags in it would
otherwise have no rows.

The test is on the decoded values rather than on the raw bytes so that it costs nothing at read time
and needs no re-reading of the file, and it is applied to a WHOLE row: a single blank field could be
an unfilled column of an otherwise real row, while every field at once is a row that was never
written.
"""
_blank_filled(x::AbstractString) = all(==(' '), x)
_blank_filled(x::AbstractArray) = all(_blank_filled, x)
_blank_filled(x::Real) = all(==(0x20), reinterpret(NTuple{sizeof(x),UInt8}, x))

"""
    _npol(tbl, hdr, what, cols_2) -> 1 or 2

How many polarizations the numbered columns of an auxiliary table carry, from its `NO_POL` keyword.
A single-polarization observation writes the `*_1` columns alone, so the readers below return the
`*_2` half of their output only when this is 2 — see each of their docstrings.

`NO_POL` is authoritative and mandatory: it is present in every auxiliary table surveyed (371 of
them) and always 1 or 2, while column PRESENCE decides nothing — Obit declares the `*_2` columns of
a single-polarization table with a zero repeat count (`TFORM = '0E'`), a column that exists and holds
no values. `cols_2` names the `*_2` columns that reader reads, and the two must agree: `NO_POL = 2`
with one of them absent or zero-repeat is a file that cannot be read as it declares itself, and
`NO_POL = 1` with a populated one is the same contradiction the other way round (never observed).
An empty table shows nothing either way, and then the keyword alone stands.
"""
function _npol(tbl, hdr, what, cols_2)
    haskey(hdr, "NO_POL") ||
        error("$what has no NO_POL keyword: how many polarizations its numbered columns carry cannot be resolved")
    npol = Int(hdr["NO_POL"])
    npol ∈ (1, 2) || error("$what declares NO_POL=$npol, expected 1 or 2")
    for c in cols_2
        # `nothing` where the width is unknowable (no column, or no rows to read one from)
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

`REF_FREQ + BANDFREQ`, the per-band reference frequency, in full Float64 precision — the same value
as `FrequencyWindow.freq`, which is Float32 and loses ~1 Hz at 15 GHz.

It is the reference frequency of the `interferometer_model` phase-delay polynomials:
`pdelay[k, b] == gdelay[k] * band_frequencies(uv)[b]` holds to double precision. It is the **band
edge at channel 1**, not the band centre: the low-frequency end for an upper-sideband band, the
high-frequency end for a lower-sideband one (whose channels descend in sky frequency). The FREQ axis
`CRPIX` is not applied here, so with a non-unity `CRPIX` it sits that many channels off channel 1.
"""
function band_frequencies(uv::UVData)
    FITS(uv.path) do fits
        hdu = unique_hdu(fits, haskey(fits, "FREQUENCY") ? "FREQUENCY" : "AIPS FQ")
        tbl = StructArrays.fromtable(hdu)
        length(tbl) == 1 || error("$(length(tbl)) rows in the frequency table: multi-FREQID files not supported")
        row = only(tbl)
        bandfreq = @oget row[S"BANDFREQ"] row[S"IF FREQ"]
        ref_freq = @oget frequency(uv.header) read_header(hdu)["REF_FREQ"]*u"Hz"
        SVector{length(bandfreq)}(Float64.(bandfreq) .* u"Hz" .+ ref_freq)
    end
end

"""
    interferometer_model(uv::UVData) -> StructArray

The correlator a-priori delay/phase polynomials from `INTERFEROMETER_MODEL`, one row per
(interval, antenna).

Columns:
- `time`: start of the interval, which is also the **zero epoch of every polynomial** —
  evaluate at `dt = t - time` in seconds. Verified against an independent recomputation of the
  delay: at `dt = 0` it agrees to 0.014 ns, at `dt = ±60 s` (an interval-centre epoch) it is off
  by 46 µs.
- `interval`: length of the interval.
- `source_rawid`, `antenna_no`: raw FITS ids (`SOURCE_ID` matches `sources(uv)`).
- `gdelay_1/2`: group-delay polynomial per polarization, coefficient `k` in `s/sᵏ`.
- `grate_1/2`: its term-by-term time derivative, coefficient `k` in `(s/s)/sᵏ`.
- `pdelay_1/2`: phase-delay polynomial, `[coefficient, band]`, coefficient `k` in `turns/sᵏ`.
  The reference frequency of band `b` is `band_frequencies(uv)[b]` — the band edge at channel 1
  (low-frequency for an upper-sideband band, high-frequency for a lower-sideband one), not its centre.
- `prate_1/2`: its time derivative, `[coefficient, band]`, in `Hz/sᵏ`.

The `*_2` columns exist only when the table declares `NO_POL = 2`; a single-polarization file has no
second polarization to report, and the returned table then carries the `*_1` columns alone
(`hasproperty(imod, :gdelay_2)` is the test).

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
    # PDELAY/PRATE are NPOLY*NO_BAND doubles laid out band-major, i.e. exactly a column-major
    # (coefficient, band) matrix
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

The decomposition of the correlator model into its physical components, from `MODEL_COMPS`:
one row per (interval, antenna), to be joined with `interferometer_model(uv)` on
`(time, antenna_no, source_rawid)`.

Columns: `time`, `source_rawid`, `antenna_no`, `atmos`/`datmos` (troposphere), `gdelay`/`grate`
(geometry), `clock_1/2`/`dclock_1/2` (per-polarization clock). Rates are in s/s, i.e. dimensionless.
The `*_2` columns exist only when the table declares `NO_POL = 2` — a single-polarization file
carries the `*_1` ones alone (`hasproperty(mc, :clock_2)` is the test).

The components combine into the polynomial constant term as
`gdelay_1[1] == gdelay + atmos - clock_1`: the atmosphere *adds* to, the clock *subtracts* from
the total delay. How exactly that sum closes is the writer's business, not this reader's, and it
varies by writer: exact for some (≲1e-17 s, verified on DiFX 2.9), a systematic ~1–2 µs off for the
DiFX 2.0.1/2.1 era, and not even approximate (~8 ms) for VLBA hardware-correlator files.
`time` is the interval start, as in `interferometer_model` — despite this table's header comment
claiming interval centres.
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

The Earth-orientation and time-scale parameters the correlator model was computed with, from the
`CALC` table: one row per day, `time` being 0h UTC of that day (`TIME` here counts whole days from
RDATE, unlike the fractional days of the other tables).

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

The injected phase-calibration tones from `PHASE-CAL`: one row per (record, antenna).

Columns:
- `time`, `interval`: the record's time tag and its length.
- `source_rawid`, `antenna_no`.
- `freq_1/2`: tone frequencies per polarization, `[tone, band]`.
- `pcal_1/2`: complex tone values per polarization, same shape.
- `cable_cal`: cable-length correction, or `missing`.

The `*_2` columns exist only when the table declares `NO_POL = 2`; a single-polarization file has no
second polarization to report, and the returned table then carries `freq_1`/`pcal_1` alone
(`hasproperty(pc, :freq_2)` is the test). That is a whole-file property, unlike `cable_cal`, whose
absence is per row and therefore `missing`.

`CABLE_CAL` is really sampled once per scan: difx2fits replicates it over the records of a scan and
writes NaN into the last one. That NaN is an artefact rather than a measurement, so it is dropped
here (`missing`) — the tone values of such rows are perfectly good and are kept. Its sign is such
that it *adds* to the tone delay (`τ_corrected = τ_pcal + cable_cal`).

**Lower-sideband bands are put into the sky-frequency convention**, so that every band of the
returned table means the same thing: `pcal[t, b]` is the sky-frequency phasor of the tone at
`freq[t, b]`, and `freq[:, b]` ascends. Which transform that takes depends on who wrote the file:
three writer classes emit such a band and they disagree on both the tone order and the phase sense,
so each band of each polarization is classified from its `PC_FREQ` ordering and the correlator
version — see `_tone_sideband_ops`, which also lists the cases that are a hard error rather than a
guess. All-upper-sideband files are untouched and skip the classification entirely.

Like every reader here, this one does not support a file with several `FREQUENCY` rows (several
FREQIDs): such a file has more frequency windows than the table's `NO_BAND`, and the band-count
guard of `_lsb_bands` refuses it by that count.

`STATE_1/2` (all NaN in difx2fits output) and `PC_RATE_1/2` are not exposed.
"""
function phase_cal(uv::UVData)
    tbl, hdr = _idi_table(uv, "PHASE-CAL")
    ntone, nband = hdr["NO_TONES"], hdr["NO_BAND"]
    npol = _npol(tbl, hdr, "PHASE-CAL", (:PC_FREQ_2, :PC_REAL_2, :PC_IMAG_2))
    _check_length(tbl.PC_FREQ_1, ntone * nband, "PHASE-CAL PC_FREQ_1")
    npol == 2 && _check_length(tbl.PC_FREQ_2, ntone * nband, "PHASE-CAL PC_FREQ_2")
    # the tone arrays are NO_TONES*NO_BAND values laid out band-major, i.e. a column-major
    # (tone, band) matrix
    tones(::Type{T}, col) where {T} = _smatrices(T, col, ntone, nband)
    freq_1 = tones(Float64, tbl.PC_FREQ_1)
    freq_2 = npol == 2 ? tones(Float64, tbl.PC_FREQ_2) : nothing
    lsb = _lsb_bands(uv, nband)
    # the writer version only ever classifies a lower-sideband band, so an all-USB file never even
    # opens the primary header for it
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
        cable_cal = map(c -> isnan(c) ? missing : c * u"s", tbl.CABLE_CAL),
    ))
end

# Which bands of an auxiliary table are lower-sideband, or `nothing` when none of them is (the
# all-USB no-op: every value is then returned exactly as it is on disk).
function _lsb_bands(uv::UVData, nband::Integer)
    fws = uv.freq_windows
    # checked for every file, not just the lower-sideband ones: the two band counts disagreeing means
    # the table and the data matrix describe different band sets, which no per-band read survives. A
    # multi-FREQID file lands here as a matter of course — `freq_windows` holds every band of every
    # FREQID, the table declares one FREQID's worth — and those files are a known unsupported case.
    length(fws) == nband ||
        error("the file has $(length(fws)) frequency windows but the table declares NO_BAND=$nband: " *
              "the per-band sideband cannot be resolved. A file with several FREQUENCY rows (several " *
              "FREQIDs) reads this way, and multi-FREQID files are a known unsupported case of the " *
              "auxiliary-table readers")
    any(fw -> fw.sideband < 0, fws) || return nothing
    Bool[fw.sideband < 0 for fw in fws]
end

"""
    _tone_sideband_ops(lsb, freqs, corrvers, what) -> nothing, or a per-band vector of ops

What each band's PHASE-CAL tones need to reach the sky-frequency convention: `:none` (they are
already in it), `:values` (conjugate the values and reverse their tone axis, `PC_FREQ` untouched) or
`:both` (that, and reverse the `PC_FREQ` axis along with them). `nothing` for an all-upper-sideband
file — `lsb === nothing` then, no band is touched and nothing below is checked. `freqs` is the
`[tone, band]` `PC_FREQ` column of one polarization, `corrvers` the file's raw version string
(`_corrvers`), `what` the column name for error messages.

Three writer classes emit a lower-sideband PHASE-CAL band, and they disagree on all of it:

- **classic** — hardware correlators, and whatever else AIPS's PCCOR was written for: `PC_FREQ`
  DESCENDS through the band, and the values are baseband-sense, correctly paired with it tone for
  tone. PCCOR detects exactly this (a descending `PC_FREQ`) and conjugates the values in place. Here
  the whole pair is reversed as well (`:both`), so that the returned `freq[:, b]` ascends like every
  other band's. **Not verified against real data**: no public file with a lower-sideband PC table in
  this convention could be found, so the branch follows PCCOR's semantics and nothing else.
- **DiFX ≤ 2.0.1** — difx2fits of DiFX 1.5.x through 2.0.1: `PC_FREQ` ascends in sky frequency, but
  the values are conjugated AND stored in the reverse (baseband) tone order. Two independent
  difx2fits bugs, both fixed in DiFX 2.1 (svn r3828/r3829 of 2011-09-30 for the tone ordering, r4443
  of 2012-05-03 for the lower-sideband sign; the 2.1 release notes of 2012-05-25 name both).
  `:values` undoes them.
- **DiFX ≥ 2.1**: the same `SIDEBAND = -1` labelling, but a clean table — ascending `PC_FREQ`,
  correct pairing, sky-frequency phase sense — so `:none`. From DiFX 2.2 on the question stops
  arising at all: it relabels every band upper-sideband and never writes `SIDEBAND = -1`.

`CORRVERS = DiFX-ra`, the RadioAstron branch of DiFX (`_is_difx_ra`), names no release but is a known
writer, and it belongs to the DiFX ≤ 2.0.1 class. Measured on `raes03v_C_01` (RadioAstron 4.8 GHz,
2 bands LSB/USB, 4 antennas × 2 receptors, 742 pooled PHASE-CAL rows, written 2012-12): of the four
candidate transforms only "conjugate + reverse the tone axis" satisfies both statistics — the
tone-pair delay agrees in sign between the LSB and USB band in 86.6 % of rows (13.4 % under a bare
conjugation), and the band-centre phases of a station correlate **+0.941** across the sidebands
(−0.941 as stored). The branch forked before the DiFX 2.1 fixes of 2012-05 and evidently did not
carry them, late as this file is.

An ascending band therefore separates the last two classes by the writer version alone, and a file
that does not identify it — no `CORRVERS` HISTORY card, or a string like `DIFX-trunk` that names no
release — is a hard error: the two candidate transforms differ by a conjugation, so guessing would
silently negate the band-centre phase of every LSB band. fourfit gates the same decision the same
way, on the writer rather than on the data (`pcal_interp.c` conjugates a lower-sideband tone only for
`idate > 2012124`, i.e. files younger than the DiFX 2.1 release).

A band with a **single tone** is the one ascending case that is not refused when the writer is
unknown: one tone is no ordering at all, so the classic convention's descending `PC_FREQ` can never
show up in such a band and no file of that shape — nor any statistic computed on it, there being
neither a tone pair to take a delay from nor a comb to correlate — can pin its phase sense. Refusing
it would refuse a whole class of files (every hardware-correlator LSB table with one tone per band,
e.g. bw089) for a question they can never answer, so the values are returned exactly as they are on
disk (`:none`) and the undetermined bands are named in a warning. Their band-centre phase may be
conjugated with respect to the multi-tone bands around them; nothing in the file says.

Two more cases are hard errors:

- a band whose `PC_FREQ` is neither strictly ascending nor strictly descending, or that is not
  consistently ordered across the table's rows: it belongs to no class. Not hypothetical — a 1999
  VSOP file carries non-monotonic tone order (on its upper-sideband bands, where nothing depends on
  it).
- a NaN-padded tone axis in a band that needs reversing. difx2fits pads a band with fewer tones than
  `NO_TONES` with NaN, at the START of the axis for a lower-sideband band, and reversing a padded
  axis would misalign the tones from their frequencies. A fully populated axis (`NO_TONES` equal to
  the actual tone count everywhere, as in every file at hand) reverses safely.

The two polarizations are classified separately: `PC_FREQ_1` and `PC_FREQ_2` are separate columns and
nothing forces them to agree, though they are identical value for value on every file at hand
(BL178AC, BL286BC, BK255AQ, BL146_1). A single-polarization table (`NO_POL = 1`) has no `PC_FREQ_2`
column at all, and then only the first polarization is classified.
"""
function _tone_sideband_ops(lsb, freqs, corrvers, what)
    lsb === nothing && return nothing
    isempty(freqs) && return nothing         # no rows to transform, hence nothing to classify
    version = _difx_version(corrvers)
    undetermined = Int[]
    ops = map(enumerate(lsb)) do (b, is_lsb)
        is_lsb || return :none
        orders = unique(_tone_order(m[:, b]) for m in freqs)
        order = length(orders) == 1 ? only(orders) : :inconsistent
        order === :ascending || order === :descending ||
            error("$what band $b is lower-sideband, but its tone frequencies are " *
                  (order === :inconsistent ?
                       "not consistently monotonic over the table (orders seen: $(join(orders, ", ")))" :
                       "neither strictly ascending nor strictly descending (row 1: $(freqs[1][:, b]))") *
                  ". Neither lower-sideband writer convention produces such a band, so the one this " *
                  "file uses cannot be resolved")
        op = if order === :descending
            :both                            # classic convention, per AIPS PCCOR
        elseif version === nothing && _is_difx_ra(corrvers)
            :values                          # the RadioAstron fork: pre-2.1 difx2fits, see above
        elseif version === nothing && size(first(freqs), 1) == 1
            push!(undetermined, b)           # one tone: nothing can pin the convention, see above
            :none
        elseif version === nothing
            says = corrvers === nothing ? "no CORRVERS HISTORY card in the primary header" :
                                          "CORRVERS = $corrvers names no release"
            error("$what band $b is lower-sideband with ascending tone frequencies, and the file does " *
                  "not identify its correlator version ($says). Such a band means opposite things " *
                  "depending on the writer: difx2fits of DiFX ≤ 2.0.1 wrote the values conjugated and " *
                  "in reversed tone order, DiFX ≥ 2.1 writes them in the sky convention already, and " *
                  "the two differ by a conjugation that no property of the table reveals")
        elseif version < v"2.1"
            :values                          # the DiFX ≤ 2.0.1 tone-order and sign bugs
        else
            :none                            # DiFX ≥ 2.1: clean
        end
        op === :none || all(m -> all(isfinite, m[:, b]), freqs) ||
            error("$what band $b is lower-sideband and needs its tone axis reversed, but the axis is " *
                  "NaN-padded (row 1: $(freqs[1][:, b])): difx2fits pads a band with fewer tones than " *
                  "NO_TONES, at the start of the axis for a lower-sideband band, and reversing a padded " *
                  "axis would pair the tones with the wrong frequencies")
        op
    end
    isempty(undetermined) ||
        @warn("$what: lower-sideband bands with a single tone are returned untransformed — with one " *
              "tone per band the writer's phase convention is undetermined and unknowable, and the " *
              "band-centre phase of these bands may be conjugated with respect to the others",
              bands=undetermined, corrvers)
    ops
end

# `:ascending` / `:descending` / `:unordered` for one band's tone frequencies, over the populated
# slots only — a NaN-padded axis is still classifiable, and its padding is caught separately (and only
# when it matters, i.e. when the band gets reversed). A band with a single tone has no order to read:
# reversing it is a no-op, so it takes the ascending branch and the writer version alone decides it.
function _tone_order(freqs)
    fs = filter(isfinite, freqs)
    length(fs) ≤ 1 ? :ascending :
        issorted(fs, lt=<=) ? :ascending :
        issorted(fs, lt=<=, rev=true) ? :descending : :unordered
end

"""
    _corrvers(uv::UVData) -> the file's raw correlator version string, or `nothing`

difx2fits records the DiFX version it ran as a `HISTORY CORRVERS = <version>` card in the primary
header — `DIFX-2.0.1` on BL178AC, `DiFX-1.5.4` (that spelling) on the LBA file V389B, `DIFX-2.8.1`
and `DIFX-2.9.0` on BL286BC/BK255AQ. The VLBA hardware correlator writes no such card (its version
lives in `FXCORVER` and a `HISTORY CORREL SOFTWARE VERSION` card, 4.22 on BL146_1); `nothing` covers
that and every non-DiFX writer.

Only the primary header is read, and only for a file that has a lower-sideband band to classify.
"""
function _corrvers(uv::UVData)
    hdr = FITS(uv.path) do fits
        read_header(fits[1], String)         # raw 80-character cards: FITSHeader drops HISTORY text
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

Parses what `_corrvers` found: the `DIFX-`/`DiFX-` prefix is optional and case-insensitive, the rest
must be a plain `x.y` or `x.y.z`. Development strings (`DIFX-trunk`, `DIFX-DEVEL`, `unknown`) name no
release and give `nothing` — which is a hard error where the version matters (`_tone_sideband_ops`),
deliberately, since a trunk build sits on either side of the DiFX 2.1 fixes. `DiFX-ra` names no
release either, and never will: it is a branch, identified as such by `_is_difx_ra`.
"""
_difx_version(::Nothing) = nothing
function _difx_version(corrvers::AbstractString)
    m = match(r"^(?:difx[-_ ]?)?v?(\d+\.\d+(?:\.\d+)?)$"i, strip(corrvers))
    m === nothing ? nothing : VersionNumber(m[1])
end

"""
    _is_difx_ra(corrvers) -> Bool

Whether `_corrvers` found the RadioAstron branch of DiFX, which writes `CORRVERS = DiFX-ra` (that
spelling on every astrogeo RadioAstron file; matched case-insensitively, like `_difx_version` matches
the release prefix). It names no release, so `_difx_version` gives `nothing` for it — but it is a
known writer all the same, and `_tone_sideband_ops` classifies its lower-sideband PHASE-CAL bands
with the DiFX ≤ 2.0.1 ones (the evidence is there).
"""
_is_difx_ra(::Nothing) = false
_is_difx_ra(corrvers::AbstractString) = occursin(r"^difx[-_ ]?ra$"i, strip(corrvers))

"""
    _tones_to_sky(pcal, ops) -> pcal in the sky-frequency convention

Apply the per-band ops of `_tone_sideband_ops` to the `[tone, band]` PHASE-CAL phasors: bands marked
`:values` or `:both` are **conjugated and reversed along the tone axis**, `:none` bands (and every
band of an all-upper-sideband file, `ops === nothing`) are returned exactly as they are on disk. Both
transforming ops move the values the same way; they differ only in whether `PC_FREQ` moves with them
(`_tonefreqs_to_sky`).

For the DiFX ≤ 2.0.1 class (`:values`) the two halves of the transform are visible in the data, and
only both together explain it — measured on BL178AC (VLBA 15 GHz, 8 IFs alternating LSB/USB,
10 stations × 2 receptors, `CORRVERS = DIFX-2.0.1`):

- the tone-pair GROUP DELAY `wrap(φ₂−φ₁)/(2π·Δf)` comes out with the same sign and magnitude on the
  LSB and USB IFs of every station (e.g. FD RCP: −28.8, −37.2, −29.4, −23.8, −24.7, −27.4, −31.1,
  −30.0 ns across IFs 1–8) — a conjugation alone would mirror the LSB half about zero, so the tone
  ORDER must be reversed as well, which cancels in this statistic;
- the tone PHASE does not cancel it. A station's instrumental phase wander is common to its whole
  comb (one signal path, one LO; the 8 IFs span 0.4 % in frequency), so the per-IF phase variations
  about their own session references must correlate positively across every pair of IFs. Measured:
  same-sideband pairs +0.974 (median, 231/240 positive), LSB–USB pairs of the same BBC **−0.969**
  (median, 77/80 negative). Conjugating the LSB tones turns the latter into +0.969.

The transform leaves the tone-pair delay (and hence a consumer's `τ`) exactly as it was, and negates
the band-centre phase — only both halves together do that: conjugation alone negates delay and phase,
reversal alone negates the delay and keeps the phase. That is also why a DiFX ≥ 2.1 file cannot be
told from a DiFX ≤ 2.0.1 one by any delay test, and why the version gate exists.

The tone axis is reversed here while `_sideband_imsign` leaves the UV_DATA channel order alone,
because the two axes come from opposite places: PHASE-CAL frequencies are read from the file's
`PC_FREQ`, so the values must be permuted to stay paired with them, whereas the UV_DATA frequency
axis is synthesized from `freq_windows` and is simply made to descend to match the file's channel
order.
"""
_tones_to_sky(m::SMatrix, ::Nothing) = m
_tones_to_sky(m::SMatrix{NT,NB}, ops::AbstractVector{Symbol}) where {NT,NB} =
    SMatrix{NT,NB}(ntuple(Val(NT*NB)) do i
        t, b = mod1(i, NT), cld(i, NT)
        ops[b] === :none ? m[t, b] : conj(m[NT + 1 - t, b])
    end)

"""
    _tonefreqs_to_sky(freqs, ops) -> PC_FREQ in ascending sky order

The `PC_FREQ` companion of `_tones_to_sky`: reverses the tone axis of the `:both` bands — the classic
convention writes those descending, and the values move with them — and leaves everything else, the
`:values` bands included, exactly as the file has it (those already ascend).

Keeping this in step with `_tones_to_sky` is what makes `freq[:, b]` ascending and `pcal[t, b]` the
phasor of `freq[t, b]` in *every* band of the returned table, whatever wrote it.
"""
_tonefreqs_to_sky(m::SMatrix, ::Nothing) = m
_tonefreqs_to_sky(m::SMatrix{NT,NB}, ops::AbstractVector{Symbol}) where {NT,NB} =
    SMatrix{NT,NB}(ntuple(Val(NT*NB)) do i
        t, b = mod1(i, NT), cld(i, NT)
        ops[b] === :both ? m[NT + 1 - t, b] : m[t, b]
    end)

"""
    system_temperature(uv::UVData) -> StructArray

System temperatures from `SYSTEM_TEMPERATURE`: one row per (record, antenna), with `tsys_1/2` a
vector of one value per band, per polarization. `tsys_2` exists only when the table declares
`NO_POL = 2` — a single-polarization file returns `tsys_1` alone (`hasproperty(ts, :tsys_2)` is
the test).

Values are returned as recorded, sentinels included: VLBA files carry both a literal 999.0 K
bad-value marker and genuine 1e5 K readings from dead receivers. Deciding what to trust is the
consumer's call.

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

The representation is whole-antenna over a time range: all bands, all polarizations, all channels,
which is what correlator on-the-fly monitor flags are. Rows narrower in *band* or *polarization* —
the per-BBC synthesizer glitches VLBA monitor tables carry — are **widened** to the whole (antenna,
timerange) predicate: over-flagging, the conservative direction, since the alternative is either
per-band flag bookkeeping the consumers do not have or trusting data flagged as bad. The widening is
reported (count and antenna-seconds) whenever it happens; a file without such rows is silent.

Per-*channel* flags (`CHANS ≠ (0, 0)`) stay a hard error: those are RFI/band-edge excisions whose
whole point is that the rest of the band is good, and widening them would throw away good data
wholesale rather than nudge the flagged fraction. Such a file needs per-channel flag application.

Rows that are entirely **blank fill** are dropped before any of that, with a warning naming their
count: they are uninitialised placeholders rather than flags (see `_blank_filled`).

`TIMERANG` is stored as Float32 days, so the bounds carry a few ms of quantization — far below the
integration times they are matched against.
"""
function flags(uv::UVData)
    tbl, hdr = _idi_table(uv, "FLAG")
    isblank = map(r -> all(_blank_filled, r), tbl)
    any(isblank) &&
        @warn("FLAG rows that are entirely blank fill were skipped: an uninitialised placeholder row " *
              "states no flag", nblank=count(isblank), ntotal=length(tbl), path=uv.path)
    tbl = tbl[.!isblank]
    nwidened, widened_seconds = 0, 0.0
    for (i, r) in enumerate(tbl)
        r.ANTS[1] > 0 && r.ANTS[2] == 0 ||
            error("FLAG row $i has ANTS=$(r.ANTS): only whole-antenna flags are supported")
        all(==(0), r.CHANS) ||
            error("FLAG row $i is a per-channel flag: CHANS=$(r.CHANS) (BANDS=$(r.BANDS), " *
                  "PFLAGS=$(r.PFLAGS)). An (antenna, timerange) predicate cannot express it, and " *
                  "widening it to the whole band would discard the good channels it deliberately " *
                  "leaves in — such a file needs per-channel flag application instead")
        if !(all(==(1), r.BANDS) && all(==(1), r.PFLAGS))
            nwidened += 1
            widened_seconds += (Float64(r.TIMERANG[2]) - Float64(r.TIMERANG[1])) * 86400
        end
    end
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
