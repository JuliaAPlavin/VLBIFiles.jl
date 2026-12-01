# DiFX SWIN visibility file `DIFX_<mjd>_<seconds>.s<phase centre>.b<pulsar bin>` of a job's `.difx` directory.
# Format: mpifxcorr `Visibility::writedifx` and `writeDiFXHeader`, read by difxio `DifxVisRecordgetnext`; the same
# in DiFX 2.6 and 2.7. Records follow each other directly, each a 74-byte header and its ComplexF32 samples, in
# the byte order of the correlator host, read here in this host's.

"""
    load(DifxSwin, path, input::DifxInput) -> StructArray

Records of a SWIN visibility file in file order: `baseline` (256(a+1)+(b+1), 0-based telescopes), `mjd`,
`seconds` (integration centre, may exceed 86400 s), `config_index`, `source_index`, `freq_index`, `pol_pair`,
`pulsar_bin`, `weight`, `uvw` (a − b) and `visibility` (samples mapped from the file). Headers are checked
against `input`; records are not merged.
"""
struct DifxSwin end

const _SWIN_SYNC = 0xff00ff00  # Visibility::SYNC_WORD
const _SWIN_VERSION = Int32(1)  # Visibility::BINARY_HEADER_VERSION
const _SWIN_HEADER_BYTES = 74

# the samples follow the header unaligned
const _SwinSamples = typeof(reinterpret(ComplexF32, view(UInt8[], 1:0)))

"The `visibility` column of a SWIN table: record `i` is the bytes `bounds[i]+1:bounds[i+1]` of the mapped file."
struct DifxVisColumn <: AbstractVector{_SwinSamples}
    data::Vector{UInt8}
    bounds::Vector{Int}
end

Base.size(c::DifxVisColumn) = (length(c.bounds) - 1,)
Base.IndexStyle(::Type{DifxVisColumn}) = IndexLinear()

@inline function Base.getindex(c::DifxVisColumn, i::Int)
    @boundscheck checkbounds(c, i)
    reinterpret(ComplexF32, view(c.data, (@inbounds(c.bounds[i]) + _SWIN_HEADER_BYTES + 1):@inbounds(c.bounds[i+1])))
end

function prefetch!(c::DifxVisColumn, rows::AbstractVector{<:Integer})
    checkbounds(c, rows)
    _foreach_run((a, b) -> _willneed!(c.data, (c.bounds[a] + 1):c.bounds[b+1]), rows)
end

# Int32 as in the file: these columns dominate the memory of a loaded multi-GB file
const _SwinHeader = @NamedTuple{
    baseline::Int32, mjd::Int32, seconds::typeof(1.0u"s"), config_index::Int32, source_index::Int32,
    freq_index::Int32, pol_pair::Tuple{Char,Char}, pulsar_bin::Int32, weight::Float64, uvw::SVector{3,typeof(1.0u"m")}}

function load(::Type{DifxSwin}, path, input::DifxInput)
    # samples per record of each FREQ TABLE entry, as writedifx computes them
    nsamples = map(enumerate(input.freqs)) do (i, f)
        f.nchan >= 0 && f.chans_to_avg > 0 ||
            error("$path: FREQ TABLE entry $(i - 1) of the .input has NUM CHANNELS $(f.nchan) and CHANS TO AVG " *
                  "$(f.chans_to_avg): no record length")
        f.nchan ÷ f.chans_to_avg
    end
    data = _mmap_sequential(path)
    io = IOBuffer(data)
    headers = StructVector{_SwinHeader}(undef, 0)
    bounds = [0]
    while !eof(io)
        at = (; path, recno = length(headers) + 1, pos = position(io))
        h = _swin_header(io, input, at)
        n = nsamples[h.freq_index+1]
        # compared in samples: the byte count of a corrupt entry may overflow
        n <= bytesavailable(io) ÷ sizeof(ComplexF32) ||
            _swin_fail(at, "the file ends $(bytesavailable(io)) bytes into the samples: freq index $(h.freq_index) " *
                           "has $n samples of $(sizeof(ComplexF32)) bytes per record")
        skip(io, n * sizeof(ComplexF32))
        if at.recno == 1
            sizehint!(headers, length(data) ÷ position(io))
            sizehint!(bounds, length(data) ÷ position(io) + 1)
        end
        push!(headers, h)
        push!(bounds, position(io))
    end
    @insert headers.visibility = DifxVisColumn(data, bounds)
end

_swin_fail(at, msg) = error("$(at.path): record $(at.recno) at byte offset $(at.pos): $msg")

# the header at the position of `io`, in writeDiFXHeader order
function _swin_header(io::IOBuffer, input::DifxInput, at)
    fail(msg) = _swin_fail(at, msg)
    bytesavailable(io) >= _SWIN_HEADER_BYTES ||
        fail("the file ends $(bytesavailable(io)) bytes into the $_SWIN_HEADER_BYTES-byte header")
    sync = read(io, UInt32)
    sync == _SWIN_SYNC || fail("sync word 0x$(string(sync; base=16, pad=8)), expected 0x$(string(_SWIN_SYNC; base=16))")
    version = read(io, Int32)
    version == _SWIN_VERSION || fail("binary header version $version, expected $_SWIN_VERSION")
    baseline = read(io, Int32)
    mjd = read(io, Int32)
    seconds = read(io, Float64) * u"s"
    config_index = read(io, Int32)
    source_index = read(io, Int32)
    freq_index = read(io, Int32)
    pols = (read(io, UInt8), read(io, UInt8))
    pulsar_bin = read(io, Int32)
    weight = read(io, Float64)
    uvw = SVector(read(io, Float64), read(io, Float64), read(io, Float64)) * u"m"

    ntel = length(input.telescopes)
    a, b = divrem(baseline, 256) .- 1
    0 <= a < ntel && 0 <= b < ntel ||
        fail("baseline $baseline is not 256(a+1) + (b+1) for 0-based indices a, b of the $ntel TELESCOPE TABLE entries")
    0 <= config_index < length(input.configs) ||
        fail("config index $config_index is outside the 0-based range of $(length(input.configs)) configurations")
    source_index >= 0 || fail("source index $source_index is negative")
    0 <= freq_index < length(input.freqs) ||
        fail("freq index $freq_index is outside the 0-based range of $(length(input.freqs)) FREQ TABLE entries")
    all(∈(codeunits(_POLS)), pols) ||
        fail("polarization pair bytes $(join(map(repr, pols), ", ")) are not two of `$_POLS`")
    # writedifx loops over the bins of a pulsar config file, and writes bin 0 only without one
    if isnothing(input.configs.pulsar_config_file[config_index+1])
        pulsar_bin == 0 ||
            fail("pulsar bin $pulsar_bin, expected 0: configuration $config_index has no pulsar config file")
    else
        pulsar_bin >= 0 || fail("pulsar bin $pulsar_bin is negative")
    end
    (; baseline, mjd, seconds, config_index, source_index, freq_index, pol_pair = Char.(pols), pulsar_bin, weight, uvw)
end
