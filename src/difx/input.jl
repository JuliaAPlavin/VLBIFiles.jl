# DiFX `.input` file, the correlator job configuration. Format: difxio `writeDifxInput` (difx_write_input.c),
# read by mpifxcorr `Configuration`; DiFX 2.6 and 2.7. Keys in writer order, optional only where the writer may
# omit them; indices are the file's own, 0-based.

const _DIFX_JOB_FIRST_LINE = "# COMMON SETTINGS ##!"

# polarization codes of difxio `DifxAntenna.pol`
const _POLS = "RLXYHV"

"""
    DifxConfig

An entry of the CONFIGURATIONS section. `subint` and `guard` are whole nanoseconds; `datastream_indices` and
`baseline_indices` index the DATASTREAM and BASELINE tables.
"""
Base.@kwdef struct DifxConfig
    name::String
    int_time::typeof(1.0u"s")
    subint::typeof(1u"ns")
    guard::typeof(1u"ns")
    fringe_rotation_order::Int
    array_stride_length::Int
    xmac_stride_length::Int
    num_buffered_ffts::Int
    write_autocorrs::Bool
    pulsar_config_file::Union{Nothing,String}  # without PULSAR BINNING
    phased_array_config_file::Union{Nothing,String}  # without PHASED ARRAY
    datastream_indices::Vector{Int}
    baseline_indices::Vector{Int}
end
@batteries DifxConfig

"""
    DifxRule

An entry of the RULES section: which configuration correlates which scans. Selectors the file omits are
`nothing`; `source` and `scan_id` are verbatim, possibly `,`-joined lists.
"""
Base.@kwdef struct DifxRule
    source::Union{Nothing,String}
    scan_id::Union{Nothing,String}
    calcode::Union{Nothing,String}
    qual::Union{Nothing,Int}
    mjd_start::Union{Nothing,Float64}
    mjd_stop::Union{Nothing,Float64}
    config_name::String
end
@batteries DifxRule

"An entry of the FREQ TABLE; `freq` is the band edge at the local-oscillator side."
Base.@kwdef struct DifxFreq
    freq::typeof(1.0u"MHz")
    bw::typeof(1.0u"MHz")
    sideband::Char  # 'U' or 'L'
    rx_name::Union{Nothing,String}
    nchan::Int
    chans_to_avg::Int
    oversample::Int
    decimation::Int
    phase_cal_tones::Vector{Int}
end
@batteries DifxFreq

"An entry of the TELESCOPE TABLE; `clock_ref_mjd` in days, clock coefficient k in µs/sᵏ."
Base.@kwdef struct DifxTelescope
    name::String
    clock_ref_mjd::Float64
    clock_coeffs::Vector{Float64}
end
@batteries DifxTelescope

"""
    DifxRecordedFreq

A recorded frequency of a datastream. `freq_index` indexes the FREQ TABLE; `clock_offset[:delta[:phase]]` is
one `CLK OFFSET` value whose optional parts are `nothing` when not written; `gain_offset` is written by
DiFX 2.7 only.
"""
Base.@kwdef struct DifxRecordedFreq
    freq_index::Int
    clock_offset::typeof(1.0u"μs")
    clock_offset_delta::Union{Nothing,typeof(1.0u"μs")}
    phase_offset::Union{Nothing,typeof(1.0u"°")}
    freq_offset::typeof(1.0u"Hz")
    gain_offset::Union{Nothing,Float64}
    npol::Int
end
@batteries DifxRecordedFreq

"A zoom frequency of a datastream; `freq_index` indexes the FREQ TABLE."
Base.@kwdef struct DifxZoomFreq
    freq_index::Int
    npol::Int
end
@batteries DifxZoomFreq

"A recorded or zoom band of a datastream; `local_freq_index` indexes the datastream's own recorded or zoom frequencies."
Base.@kwdef struct DifxBand
    pol::Char
    local_freq_index::Int
end
@batteries DifxBand

"""
    DifxDatastream

An entry of the DATASTREAM TABLE. Band `i` of the datastream is `recorded_bands[i+1]`, then the zoom bands
follow. `tcal_frequency` and `phase_cal_base` are `nothing` where the writer omits them (zero; the latter
always in DiFX 2.6).
"""
Base.@kwdef struct DifxDatastream
    telescope_index::Int
    tsys::Float64
    data_format::String
    quantisation_bits::Int
    data_frame_size::Int  # bytes
    data_sampling::String
    data_source::String
    filterbank_used::Bool
    tcal_frequency::Union{Nothing,typeof(1u"Hz")}
    phase_cal_interval::typeof(1.0u"MHz")
    phase_cal_base::Union{Nothing,typeof(1.0u"MHz")}
    recorded_freqs::_table_type(DifxRecordedFreq)
    recorded_bands::_table_type(DifxBand)
    zoom_freqs::_table_type(DifxZoomFreq)
    zoom_bands::_table_type(DifxBand)
end
@batteries DifxDatastream

"A correlated product of a baseline frequency: 0-based band indices of datastreams A and B."
Base.@kwdef struct DifxPolProduct
    band_a::Int
    band_b::Int
end
@batteries DifxPolProduct

"A frequency of a baseline; `target_freq` indexes the FREQ TABLE and is written by DiFX 2.7 only."
Base.@kwdef struct DifxBaselineFreq
    target_freq::Union{Nothing,Int}
    products::_table_type(DifxPolProduct)
end
@batteries DifxBaselineFreq

"An entry of the BASELINE TABLE; `datastream_a`, `datastream_b` index the DATASTREAM TABLE."
Base.@kwdef struct DifxBaseline
    datastream_a::Int
    datastream_b::Int
    freqs::_table_type(DifxBaselineFreq)
end
@batteries DifxBaseline

"An entry of the NETWORK TABLE; `port` is a number or an ethernet device, `tcp_window` in KiB (negative: other transports)."
Base.@kwdef struct DifxNetworkPort
    port::String
    tcp_window::Int
end
@batteries DifxNetworkPort

"""
    DifxInput

Contents of a DiFX `.input` file, `load(DifxInput, path)`; row `i+1` of each table is the file's entry `i`.
`common.start_mjd` is the integer day, `start_seconds` the time into it. `network` is present exactly when a
datastream has `DATA SOURCE: NETWORK`.
"""
Base.@kwdef struct DifxInput
    common::@NamedTuple{
        calc_filename::String, core_conf_filename::String, execute_time::typeof(1.0u"s"), start_mjd::Int,
        start_seconds::typeof(1.0u"s"), active_datastreams::Int, active_baselines::Int, vis_buffer_length::Int,
        output_format::String, output_filename::String}
    configs::_table_type(DifxConfig)
    rules::_table_type(DifxRule)
    freqs::_table_type(DifxFreq)
    telescopes::_table_type(DifxTelescope)
    data_buffer_factor::Int
    num_data_segments::Int
    datastreams::_table_type(DifxDatastream)
    baselines::_table_type(DifxBaseline)
    data_files::Vector{Vector{String}}
    network::Union{Nothing,_table_type(DifxNetworkPort)}
end
@batteries DifxInput

function load(::Type{DifxInput}, path)
    r = DifxLines(path)

    _take_header!(r, _DIFX_JOB_FIRST_LINE)
    common = (;
        calc_filename = _take!(r, "CALC FILENAME"),
        core_conf_filename = _take!(r, "CORE CONF FILENAME"),
        execute_time = _take!(r, "EXECUTE TIME (SEC)", typeof(1.0u"s")),
        start_mjd = _take!(r, "START MJD", Int),
        start_seconds = _take!(r, "START SECONDS", typeof(1.0u"s")),
        active_datastreams = _count!(r, "ACTIVE DATASTREAMS"),
        active_baselines = _count!(r, "ACTIVE BASELINES"),
        vis_buffer_length = _take!(r, "VIS BUFFER LENGTH", Int),
        output_format = _take!(r, "OUTPUT FORMAT"),
        output_filename = _take!(r, "OUTPUT FILENAME"),
    )

    _take_header!(r, "# CONFIGURATIONS ###!")
    configs = StructArray(map(1:_count!(r, "NUM CONFIGURATIONS")) do _
        DifxConfig(;
            name = _take!(r, "CONFIG NAME"),
            int_time = _take!(r, "INT TIME (SEC)", typeof(1.0u"s")),
            subint = _take!(r, "SUBINT NANOSECONDS", typeof(1u"ns")),
            guard = _take!(r, "GUARD NANOSECONDS", typeof(1u"ns")),
            fringe_rotation_order = _take!(r, "FRINGE ROTN ORDER", Int),
            array_stride_length = _take!(r, "ARRAY STRIDE LENGTH", Int),
            xmac_stride_length = _take!(r, "XMAC STRIDE LENGTH", Int),
            num_buffered_ffts = _take!(r, "NUM BUFFERED FFTS", Int),
            write_autocorrs = _take!(r, "WRITE AUTOCORRS", Bool),
            pulsar_config_file = _take!(r, "PULSAR BINNING", Bool) ? _take!(r, "PULSAR CONFIG FILE") : nothing,
            # difxio writes CONNFIG, the readers expect CONFIG
            phased_array_config_file = _take!(r, "PHASED ARRAY", Bool) ?
                _take!(r, ("PHASED ARRAY CONNFIG FILE", "PHASED ARRAY CONFIG FILE")) : nothing,
            datastream_indices = [_take!(r, "DATASTREAM $j INDEX", Int) for j in 0:common.active_datastreams-1],
            baseline_indices = [_take!(r, "BASELINE $j INDEX", Int) for j in 0:common.active_baselines-1],
        )
    end)

    _take_header!(r, "# RULES ############!")
    config_name_known = c -> c ∈ configs.name ? nothing : "names no configuration"
    rules = StructArray(map(0:_count!(r, "NUM RULES")-1) do i
        DifxRule(;
            source = _take_optional!(r, "RULE $i SOURCE"),
            scan_id = _take_optional!(r, "RULE $i SCAN ID"),
            calcode = _take_optional!(r, "RULE $i CALCODE"),
            qual = _take_optional!(r, "RULE $i QUAL", Int),
            mjd_start = _take_optional!(r, "RULE $i MJD START", Float64),
            mjd_stop = _take_optional!(r, "RULE $i MJD STOP", Float64),
            config_name = _take!(r, "RULE $i CONFIG NAME"; check=config_name_known),
        )
    end)

    _take_header!(r, "# FREQ TABLE #######!")
    freqs = StructArray(map(0:_count!(r, "FREQ ENTRIES")-1) do i
        DifxFreq(;
            freq = _take!(r, "FREQ (MHZ) $i", typeof(1.0u"MHz")),
            bw = _take!(r, "BW (MHZ) $i", typeof(1.0u"MHz")),
            sideband = _take!(r, "SIDEBAND $i", Char; check=_one_of("UL")),
            rx_name = _take_optional!(r, "RX NAME $i"),
            nchan = _take!(r, "NUM CHANNELS $i", Int),
            chans_to_avg = _take!(r, "CHANS TO AVG $i", Int),
            oversample = _take!(r, "OVERSAMPLE FAC. $i", Int),
            decimation = _take!(r, "DECIMATION FAC. $i", Int),
            phase_cal_tones = [_take!(r, "PHASE CAL $i/$t INDEX", Int) for t in 0:_count!(r, "PHASE CALS $i OUT")-1],
        )
    end)

    _take_header!(r, "# TELESCOPE TABLE ##!")
    telescopes = StructArray(map(0:_count!(r, "TELESCOPE ENTRIES")-1) do i
        DifxTelescope(;
            name = _take!(r, "TELESCOPE NAME $i"),
            clock_ref_mjd = _take!(r, "CLOCK REF MJD $i", Float64),
            clock_coeffs = [_take!(r, "CLOCK COEFF $i/$k", Float64) for k in 0:_count!(r, "CLOCK POLY ORDER $i")],
        )
    end)

    _take_header!(r, "# DATASTREAM TABLE #!")
    nds = _count!(r, "DATASTREAM ENTRIES")
    data_buffer_factor = _take!(r, "DATA BUFFER FACTOR", Int)
    num_data_segments = _take!(r, "NUM DATA SEGMENTS", Int)
    datastreams = StructArray(map(_ -> _take_datastream!(r, length(freqs), length(telescopes)), 1:nds))

    _take_header!(r, "# BASELINE TABLE ###!")
    baselines = StructArray(map(0:_count!(r, "BASELINE ENTRIES")-1) do b
        datastream_a = _take!(r, "D/STREAM A INDEX $b", Int; check=_index_in(nds))
        datastream_b = _take!(r, "D/STREAM B INDEX $b", Int; check=_index_in(nds))
        nband_a, nband_b = _nbands(datastreams[datastream_a+1]), _nbands(datastreams[datastream_b+1])
        freqs_b = StructArray(map(0:_count!(r, "NUM FREQS $b")-1) do f
            DifxBaselineFreq(;
                target_freq = _take_optional!(r, "TARGET FREQ $b/$f", Int; check=_index_in(length(freqs))),
                products = StructArray(map(0:_count!(r, "POL PRODUCTS $b/$f")-1) do p
                    DifxPolProduct(;
                        band_a = _take!(r, "D/STREAM A BAND $p", Int; check=_index_in(nband_a)),
                        band_b = _take!(r, "D/STREAM B BAND $p", Int; check=_index_in(nband_b)),
                    )
                end),
            )
        end)
        DifxBaseline(; datastream_a, datastream_b, freqs=freqs_b)
    end)

    _take_header!(r, "# DATA TABLE #######!")
    data_files = map(0:nds-1) do i
        [_take!(r, "FILE $i/$j") for j in 0:_count!(r, "D/STREAM $i FILES")-1]
    end

    network = if any(==("NETWORK"), datastreams.data_source)
        _take_header!(r, "# NETWORK TABLE ####!")
        StructArray(map(0:nds-1) do i
            DifxNetworkPort(; port = _take!(r, "PORT NUM $i"), tcp_window = _take!(r, "TCP WINDOW (KB) $i", Int))
        end)
    else
        nothing
    end

    _skip_empty!(r)
    _finish!(r)

    all(c -> c.datastream_indices ⊆ 0:nds-1, configs) ||
        error("$path: a configuration's DATASTREAM INDEX is outside the $nds datastreams")
    all(c -> c.baseline_indices ⊆ 0:length(baselines)-1, configs) ||
        error("$path: a configuration's BASELINE INDEX is outside the $(length(baselines)) baselines")
    # each written everywhere or nowhere; neither (DiFX 2.6), both (2.7) or TARGET FREQ only (later trunk)
    has_gain = map(!isnothing, flatmap(ds -> ds.recorded_freqs.gain_offset, datastreams))
    has_target = map(!isnothing, flatmap(bl -> bl.freqs.target_freq, baselines))
    allequal(has_gain) && allequal(has_target) && !(any(has_gain) && !all(has_target)) ||
        error("$path: GAIN OFFSET at $(count(has_gain)) of $(length(has_gain)) recorded frequencies and TARGET FREQ " *
              "at $(count(has_target)) of $(length(has_target)) baseline frequencies, a combination no DiFX version writes")

    DifxInput(; common, configs, rules, freqs, telescopes, data_buffer_factor, num_data_segments, datastreams,
        baselines, data_files, network)
end

_nbands(ds::DifxDatastream) = length(ds.recorded_bands) + length(ds.zoom_bands)

# `offset[:delta[:phase]]`: delta follows when delta or phase is nonzero, phase when it is
const _ClockOffset = @NamedTuple{
    offset::typeof(1.0u"μs"), delta::Union{Nothing,typeof(1.0u"μs")}, phase::Union{Nothing,typeof(1.0u"°")}}
function _tryparse_value(::Type{_ClockOffset}, s)
    vals = _tryparse_floats(split(s, ':'))
    isnothing(vals) || length(vals) > 3 ? nothing : _ClockOffset((
        vals[1] * u"μs",
        length(vals) >= 2 ? vals[2] * u"μs" : nothing,
        length(vals) == 3 ? vals[3] * u"°" : nothing))
end

function _take_datastream!(r::DifxLines, nfreq::Integer, ntelescope::Integer)
    telescope_index = _take!(r, "TELESCOPE INDEX", Int; check=_index_in(ntelescope))
    tsys = _take!(r, "TSYS", Float64)
    data_format = _take!(r, "DATA FORMAT")
    quantisation_bits = _take!(r, "QUANTISATION BITS", Int)
    data_frame_size = _take!(r, "DATA FRAME SIZE", Int)
    data_sampling = _take!(r, "DATA SAMPLING")
    data_source = _take!(r, "DATA SOURCE")
    filterbank_used = _take!(r, "FILTERBANK USED", Bool)
    tcal_frequency = _take_optional!(r, "TCAL FREQUENCY", typeof(1u"Hz"))
    phase_cal_interval = _take!(r, "PHASE CAL INT (MHZ)", typeof(1.0u"MHz"))
    phase_cal_base = _take_optional!(r, "PHASE CAL BASE(MHZ)", typeof(1.0u"MHz"))
    recorded_freqs = StructArray(map(0:_count!(r, "NUM RECORDED FREQS")-1) do i
        freq_index = _take!(r, "REC FREQ INDEX $i", Int; check=_index_in(nfreq))
        clk = _take!(r, "CLK OFFSET $i (us)", _ClockOffset)
        DifxRecordedFreq(;
            freq_index, clock_offset = clk.offset, clock_offset_delta = clk.delta, phase_offset = clk.phase,
            freq_offset = _take!(r, "FREQ OFFSET $i (Hz)", typeof(1.0u"Hz")),
            gain_offset = _take_optional!(r, "GAIN OFFSET $i", Float64),
            npol = _count!(r, "NUM REC POLS $i"),
        )
    end)
    # band counts are the sums of the polarization counts, as mpifxcorr reads them
    recorded_bands = StructArray(map(0:sum(recorded_freqs.npol; init=0)-1) do i
        DifxBand(; pol = _take!(r, "REC BAND $i POL", Char; check=_one_of(_POLS)),
                   local_freq_index = _take!(r, "REC BAND $i INDEX", Int; check=_index_in(length(recorded_freqs))))
    end)
    zoom_freqs = StructArray(map(0:_count!(r, "NUM ZOOM FREQS")-1) do i
        DifxZoomFreq(; freq_index = _take!(r, "ZOOM FREQ INDEX $i", Int; check=_index_in(nfreq)),
                       npol = _count!(r, "NUM ZOOM POLS $i"))
    end)
    zoom_bands = StructArray(map(0:sum(zoom_freqs.npol; init=0)-1) do i
        DifxBand(; pol = _take!(r, "ZOOM BAND $i POL", Char; check=_one_of(_POLS)),
                   local_freq_index = _take!(r, "ZOOM BAND $i INDEX", Int; check=_index_in(length(zoom_freqs))))
    end)
    DifxDatastream(; telescope_index, tsys, data_format, quantisation_bits, data_frame_size, data_sampling,
        data_source, filterbank_used, tcal_frequency, phase_cal_interval, phase_cal_base,
        recorded_freqs, recorded_bands, zoom_freqs, zoom_bands)
end
