# DiFX `.calc` file: geometry, sources, scans and Earth orientation for the delay model. Format: difxio
# `writeDifxCalc` (difx_write_calc.c), read by mpifxcorr `Model`; DiFX 2.6 and 2.7. Keys in writer order,
# optional only where the writer may omit them; indices are the file's own, 0-based.

"A telescope of a `.calc` file; `xyz` is geocentric."
Base.@kwdef struct DifxCalcTelescope
    name::String
    mount::String
    axis_offset::typeof(1.0u"m")
    xyz::SVector{3,typeof(1.0u"m")}
    shelf::String
end
@batteries DifxCalcTelescope

"A source of a `.calc` file; `calcode` may be empty."
Base.@kwdef struct DifxSource
    name::String
    ra::typeof(1.0u"rad")
    dec::typeof(1.0u"rad")
    calcode::String
    qual::Int
end
@batteries DifxSource

"A scan of a `.calc` file; `start` counts from the job's start, `pointing_src` and `phase_centres` index the sources."
Base.@kwdef struct DifxScan
    identifier::String
    start::typeof(1u"s")
    duration::typeof(1u"s")
    obs_mode_name::String
    uvshift_interval::typeof(1u"ns")
    ac_avg_interval::typeof(1u"ns")
    pointing_src::Int
    phase_centres::Vector{Int}
end
@batteries DifxScan

"An Earth-orientation entry; `mjd` is an integer day."
Base.@kwdef struct DifxEOP
    mjd::Int
    tai_utc::typeof(1u"s")
    ut1_utc::typeof(1.0u"s")
    xpole::typeof(1.0u"arcsecond")
    ypole::typeof(1.0u"arcsecond")
end
@batteries DifxEOP

"A spacecraft ephemeris row: time as integer `mjd` plus `frac_day`, and the state vector."
Base.@kwdef struct DifxSpacecraftRow
    mjd::Int
    frac_day::Float64
    xyz::SVector{3,typeof(1.0u"m")}
    velocity::SVector{3,typeof(1.0u"m/s")}
end
@batteries DifxSpacecraftRow

"A spacecraft of a `.calc` file; `frame` is the `FRAME` line before it, `ephem` and `id` are written by DiFX 2.7 only."
Base.@kwdef struct DifxSpacecraft
    frame::Union{Nothing,String}
    name::String
    ephem::Union{Nothing,String}
    id::Union{Nothing,String}
    rows::_table_type(DifxSpacecraftRow)
end
@batteries DifxSpacecraft

"""
    DifxCalc

Contents of a DiFX `.calc` file, `load(DifxCalc, path)`; row `i+1` of each table is the file's entry `i`.
`job_start` and `job_stop` are MJD; `start` is the job start, checked against `START MJD`.
"""
Base.@kwdef struct DifxCalc
    job_id::Int
    job_start::Float64
    job_stop::Float64
    delay_model::Union{Nothing,String}
    duty_cycle::Union{Nothing,Float64}
    obscode::String
    difx_version::String
    difx_label::Union{Nothing,String}
    subjob_id::Int
    subarray_id::Int
    vex_file::Union{Nothing,String}
    start::DateTime
    spectral_avg::Int
    taper_function::String
    telescopes::_table_type(DifxCalcTelescope)
    sources::_table_type(DifxSource)
    scans::_table_type(DifxScan)
    eops::_table_type(DifxEOP)
    spacecraft::_table_type(DifxSpacecraft)
    im_filename::String
    flag_filename::String
end
@batteries DifxCalc

function load(::Type{DifxCalc}, path)
    r = DifxLines(path)
    job_id = _take!(r, "JOB ID", Int)
    job_start = _take!(r, "JOB START TIME", Float64)
    job_stop = _take!(r, "JOB STOP TIME", Float64)
    delay_model = _take_optional!(r, "DELAY MODEL")
    duty_cycle = _take_optional!(r, "DUTY CYCLE", Float64)
    obscode = _take!(r, "OBSCODE")
    difx_version = _take!(r, "DIFX VERSION")
    difx_label = _take_optional!(r, "DIFX LABEL")
    subjob_id = _take!(r, "SUBJOB ID", Int)
    subarray_id = _take!(r, "SUBARRAY ID", Int)
    vex_file = _take_optional!(r, "VEX FILE")
    start_mjd = _take!(r, "START MJD", Float64)
    mjd_lineno = r.pos - 1
    start = _take_start!(r)
    # `%13.7f` of the same whole-second instant
    abs(start_mjd - modified_julian_day(start)) <= 0.5e-7 ||
        _fail(r, mjd_lineno, "START MJD $start_mjd differs from the START YEAR … SECOND lines, $start")
    spectral_avg = _take!(r, "SPECTRAL AVG", Int)
    taper_function = _take!(r, "TAPER FUNCTION")

    telescopes = StructArray(map(0:_count!(r, "NUM TELESCOPES")-1) do i
        DifxCalcTelescope(;
            name = _take!(r, "TELESCOPE $i NAME"),
            mount = _take!(r, "TELESCOPE $i MOUNT"),
            axis_offset = _take!(r, "TELESCOPE $i OFFSET (m)", typeof(1.0u"m")),
            xyz = SVector(map(c -> _take!(r, "TELESCOPE $i $c (m)", typeof(1.0u"m")), ('X', 'Y', 'Z'))),
            shelf = _take!(r, "TELESCOPE $i SHELF"),
        )
    end)

    sources = StructArray(map(0:_count!(r, "NUM SOURCES")-1) do i
        DifxSource(;
            name = _take!(r, "SOURCE $i NAME"),
            ra = _take!(r, "SOURCE $i RA", typeof(1.0u"rad")),
            dec = _take!(r, "SOURCE $i DEC", typeof(1.0u"rad")),
            calcode = _take!(r, "SOURCE $i CALCODE"),
            qual = _take!(r, "SOURCE $i QUAL", Int),
        )
    end)

    scans = StructArray(map(0:_count!(r, "NUM SCANS")-1) do i
        DifxScan(;
            identifier = _take!(r, "SCAN $i IDENTIFIER"),
            start = _take!(r, "SCAN $i START (S)", typeof(1u"s")),
            duration = _take!(r, "SCAN $i DUR (S)", typeof(1u"s")),
            obs_mode_name = _take!(r, "SCAN $i OBS MODE NAME"),
            uvshift_interval = _take!(r, "SCAN $i UVSHIFT INTERVAL (NS)", typeof(1u"ns")),
            ac_avg_interval = _take!(r, "SCAN $i AC AVG INTERVAL (NS)", typeof(1u"ns")),
            pointing_src = _take!(r, "SCAN $i POINTING SRC", Int; check=_index_in(length(sources))),
            phase_centres = [_take!(r, "SCAN $i PHS CTR $j", Int; check=_index_in(length(sources)))
                             for j in 0:_count!(r, "SCAN $i NUM PHS CTRS")-1],
        )
    end)

    eops = StructArray(map(0:_count!(r, "NUM EOPS")-1) do i
        DifxEOP(;
            mjd = _take!(r, "EOP $i TIME (mjd)", Int),
            tai_utc = _take!(r, "EOP $i TAI_UTC (sec)", typeof(1u"s")),
            ut1_utc = _take!(r, "EOP $i UT1_UTC (sec)", typeof(1.0u"s")),
            xpole = _take!(r, "EOP $i XPOLE (arcsec)", typeof(1.0u"arcsecond")),
            ypole = _take!(r, "EOP $i YPOLE (arcsec)", typeof(1.0u"arcsecond")),
        )
    end)

    spacecraft = StructArray(map(0:_count!(r, "NUM SPACECRAFT")-1) do i
        DifxSpacecraft(;
            frame = _take_optional!(r, "FRAME"),
            name = _take!(r, "SPACECRAFT $i NAME"),
            ephem = _take_optional!(r, "SPACECRAFT $i EPHEM"),
            id = _take_optional!(r, "SPACECRAFT $i ID"),
            rows = StructArray(map(j -> _take!(r, "SPACECRAFT $i ROW $j", DifxSpacecraftRow), 0:_count!(r, "SPACECRAFT $i ROWS")-1)),
        )
    end)

    im_filename = _take!(r, "IM FILENAME")
    flag_filename = _take!(r, "FLAG FILENAME")
    _finish!(r)

    DifxCalc(; job_id, job_start, job_stop, delay_model, duty_cycle, obscode, difx_version, difx_label,
        subjob_id, subarray_id, vex_file, start, spectral_avg, taper_function, telescopes, sources, scans, eops,
        spacecraft, im_filename, flag_filename)
end

# `MJD.fraction X Y Z dX dY dZ`; day and fraction kept apart, as difxio writes and reads them (`%d`, `%lf`)
function _tryparse_value(::Type{DifxSpacecraftRow}, s)
    tokens = split(s)
    length(tokens) == 7 || return nothing
    m = match(r"^([0-9]+)(\.[0-9]+)$", tokens[1])
    isnothing(m) && return nothing
    mjd = _tryparse_value(Int, m[1])
    vals = _tryparse_floats(SVector{6}(view(tokens, 2:7)))
    isnothing(mjd) || isnothing(vals) ? nothing : DifxSpacecraftRow(;
        mjd,
        frac_day = parse(Float64, m[2]),
        xyz = vals[SVector(1, 2, 3)] * u"m",
        velocity = vals[SVector(4, 5, 6)] * u"m/s",
    )
end
