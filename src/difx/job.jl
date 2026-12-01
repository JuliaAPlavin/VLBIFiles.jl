# One DiFX correlator job (its `.input`, the sibling `.calc` and the SWIN file in `.difx/`) read through the
# interface of `UVData`.

"""
    DifxJob

A DiFX correlator job, `load(DifxJob, "<dir>/<job>.input")` or `load(path)`, read as `UVData` is. Its other files
are found by the file stem: `<job>.calc` and `<job>.difx/`, which must hold a single SWIN file, of phase centre 0
and pulsar bin 0. One configuration without pulsar binning is supported; the `.im` is not read.

`freq_windows` are the output bands, the FREQ TABLE entries records are written under, in FREQ TABLE order; they
must be upper sideband and share bandwidth and record length. `ant_arrays` is one array of the TELESCOPE TABLE,
keyed 1…n; the job records no array centre, name, reference frequency or feed angles.
"""
Base.@kwdef struct DifxJob
    path::String
    input::DifxInput
    calc::DifxCalc
    swin_path::String
    out_freqs::Vector{Int}  # 0-based FREQ TABLE indices of `freq_windows`
    freq_windows::Vector{FrequencyWindow}
    ant_arrays::Vector{AntArray}
end

# difxio `antennaMountTypeNames` but XYNS and OTHER, which have no counterpart here
const _DIFX_MOUNTS = dictionary([
    "AZEL" => VLBIData.AntennaMountType.AltAzimuth, "EQUA" => VLBIData.AntennaMountType.Equatorial,
    "SPACE" => VLBIData.AntennaMountType.Orbiting, "XYEW" => VLBIData.AntennaMountType.XY,
    "NASR" => VLBIData.AntennaMountType.NaismithR, "NASL" => VLBIData.AntennaMountType.NaismithL])

function load(::Type{DifxJob}, path)
    path = abspath(path)
    endswith(path, ".input") || error("$path: a DiFX job is loaded from its `.input` file")
    stem = chopsuffix(path, ".input")
    calc_path, difx_dir = stem * ".calc", stem * ".difx"
    swins = filter(startswith("DIFX_"), readdir(difx_dir))
    length(swins) == 1 && endswith(only(swins), ".s0000.b0000") ||
        error("$difx_dir: holds the DIFX files $(isempty(swins) ? "(none)" : join(swins, ", ")); only a single one, " *
              "of phase centre 0 and pulsar bin 0 (`.s0000.b0000`), is supported")
    input = load(DifxInput, path)
    calc = load(DifxCalc, calc_path)
    length(input.configs) == 1 ||
        error("$path: $(length(input.configs)) configurations; only a job with a single configuration is supported")
    config = only(input.configs)
    isnothing(config.pulsar_config_file) ||
        error("$path: configuration $(config.name) has pulsar binning, which is not supported")
    out_freqs = _output_freqs(input, config)
    DifxJob(; path, input, calc, swin_path = joinpath(difx_dir, only(swins)), out_freqs,
        freq_windows = _difx_freq_windows(input, out_freqs, path),
        ant_arrays = [AntArray(; name="", freq=NaN * u"Hz",
                                 antennas=dictionary(enumerate(_difx_antennas(input, calc, path, calc_path))))])
end

# FREQ TABLE entries records are written under: each baseline frequency's TARGET FREQ (DiFX 2.7), otherwise
# the entry of datastream A's band in its first product (2.6)
function _output_freqs(input, config)
    sort!(unique(flatmap(config.baseline_indices) do b
        bl = input.baselines[b+1]
        map(bf -> @something(bf.target_freq, _band_freq(input.datastreams[bl.datastream_a+1], first(bf.products).band_a)),
            bl.freqs)
    end))
end

# FREQ TABLE index of band `band` (0-based) of a datastream: its recorded bands, then its zoom bands
function _band_freq(ds::DifxDatastream, band)
    nrec = length(ds.recorded_bands)
    band < nrec ? ds.recorded_freqs.freq_index[ds.recorded_bands.local_freq_index[band+1]+1] :
                  ds.zoom_freqs.freq_index[ds.zoom_bands.local_freq_index[band-nrec+1]+1]
end

function _difx_freq_windows(input, out_freqs, path)
    fqs = input.freqs[out_freqs .+ 1]
    describe(i) = "FREQ TABLE entry $(out_freqs[i])"
    for (i, f) in pairs(fqs)
        f.sideband == 'U' || error("$path: output band $(describe(i)) is lower sideband, which is not supported")
        # as writedifx requires
        f.chans_to_avg > 0 && f.nchan % f.chans_to_avg == 0 ||
            error("$path: output band $(describe(i)) has NUM CHANNELS $(f.nchan), not a multiple of CHANS TO AVG $(f.chans_to_avg)")
    end
    allequal(f.nchan ÷ f.chans_to_avg for f in fqs) && allequal(fqs.bw) ||
        error("$path: output bands $(join(out_freqs, ", ")) differ in record samples " *
              "($(join(fqs.nchan .÷ fqs.chans_to_avg, ", "))) or bandwidth ($(join(fqs.bw, ", ")))")
    # sample k is centred at f + (k + (a-1)/(2a))·a·BW/n: reference pixel 0.5 + 1/(2a), as difx2fits writes it
    map(enumerate(fqs)) do (ix, f)
        FrequencyWindow(; freqid=1, ix, freq=f.freq, width=f.bw, nchan=f.nchan ÷ f.chans_to_avg, sideband=1,
                        crpix=0.5 + 1 / (2 * f.chans_to_avg))
    end
end

function _difx_antennas(input, calc, path, calc_path)
    input.telescopes.name == calc.telescopes.name ||
        error("$calc_path: telescope names $(calc.telescopes.name) differ from those of the TELESCOPE TABLE of $path, " *
              "$(input.telescopes.name)")
    map(enumerate(calc.telescopes)) do (i, t)
        mount_type = @something get(_DIFX_MOUNTS, t.mount, nothing) error(
            "$calc_path: telescope $(t.name) has mount $(t.mount), not one of $(join(keys(_DIFX_MOUNTS), ", "))")
        Antenna(; name=Symbol(t.name), xyz=ustrip.(u"m", t.xyz), mount_type, poltypes=_receptors(input, i - 1, path))
    end
end

# the receptor pairs, R/X first as `VLBIData.feed_slot_map` orders them
const _RECEPTOR_PAIRS = ((:R, :L), (:X, :Y))

# receptor pair of telescope `t` (0-based)
function _receptors(input, t, path)
    letters = Set(Symbol.(flatmap(ds -> [ds.recorded_bands.pol; ds.zoom_bands.pol],
                                  filter(ds -> ds.telescope_index == t, input.datastreams))))
    i = @something findfirst(p -> issetequal(letters, p), _RECEPTOR_PAIRS) error(
        "$path: the datastream bands of telescope $(input.telescopes.name[t+1]) have polarizations " *
        "$(isempty(letters) ? "(none)" : join(sort!(collect(letters)), ", ")), not one receptor pair R, L or X, Y")
    _RECEPTOR_PAIRS[i]
end

"""
    sources(job::DifxJob) -> Dictionary

The sources of the `.calc`: 0-based index => `(; name::Symbol, coords::ICRSCoords)`, keyed as the `source_id` of
[`uvtable_wide`](@ref).
"""
sources(job::DifxJob) = Dictionary(0:length(job.calc.sources)-1,
    map(s -> (name = Symbol(s.name), coords = ICRSCoords(s.ra, s.dec)), job.calc.sources))

const _NSLOTPAIRS = 4

# cell of a row, band and slot pair (index into the stokes axis)
_cell(nband, row, band, s) = ((row - 1) * nband + band - 1) * _NSLOTPAIRS + s

"Lazy `(slot pair, channel)` matrix of a [`DifxJob`](@ref) row: the sum of the samples of each cell's records."
struct DifxVisMatrix{C} <: AbstractMatrix{ComplexF32}
    cells::C
    row::Int
end
Base.size(m::DifxVisMatrix) = (_NSLOTPAIRS, m.cells.nband * m.cells.nchan)
Base.@propagate_inbounds function Base.getindex(m::DifxVisMatrix, s::Int, k::Int)
    @boundscheck checkbounds(m, s, k)
    (; data, record_bytes, nchan, nband, starts, recno) = m.cells
    band, chan = divrem(k - 1, nchan) .+ 1
    c = _cell(nband, m.row, band, s)
    sum(@inbounds(starts[c]):@inbounds(starts[c+1])-1; init=zero(ComplexF32)) do j
        pos = @inbounds(recno[j]) * record_bytes + _SWIN_HEADER_BYTES + (chan - 1) * sizeof(ComplexF32)
        GC.@preserve data unsafe_load(Ptr{ComplexF32}(pointer(data, pos + 1)))
    end
end

"""
The rows' [`DifxVisMatrix`](@ref)es: the records of cell `c` are `recno[starts[c]:starts[c+1]-1]`, 0-based
record numbers in the mapped file `data` of equal-length records.
"""
struct DifxCells <: AbstractVector{DifxVisMatrix{DifxCells}}
    data::Vector{UInt8}
    record_bytes::Int
    nchan::Int
    nband::Int
    starts::Vector{Int}
    recno::Vector{Int}
end
Base.size(c::DifxCells) = ((length(c.starts) - 1) ÷ (c.nband * _NSLOTPAIRS),)
Base.IndexStyle(::Type{DifxCells}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(c::DifxCells, i::Int)
    @boundscheck checkbounds(c, i)
    DifxVisMatrix(c, i)
end

function prefetch!(c::DifxCells, rows::AbstractVector{<:Integer})
    checkbounds(c, rows)
    (; data, record_bytes, nband, starts, recno) = c
    recs = unique!(sort!(flatmap(r -> view(recno, starts[_cell(nband, r, 1, 1)]:starts[_cell(nband, r + 1, 1, 1)]-1), rows)))
    _foreach_run(recs) do a, b
        _willneed!(data, (a * record_bytes + 1):((b + 1) * record_bytes))
    end
end

"""
    uvtable_wide(job::DifxJob) -> StructArray

One row per integration and baseline, as for `UVData`. Records sharing a band and polarization product are
summed, weights too; uvw is negated to the FITS-IDI convention. Samples stay in the mapped file. `stokes` labels
the receptor-slot pairs (1,1), (2,2), (1,2), (2,1) of the telescopes' `poltypes`, as `[:RR, :LL, :RL, :LR]` when
telescopes differ in receptors; a cell without records is 0.
"""
function uvtable_wide(job::DifxJob)
    t = load(DifxSwin, job.swin_path, job.input)
    ants = only(job.ant_arrays).antennas
    nband = length(job.freq_windows)
    nchan = uniqueonly(fw.nchan for fw in job.freq_windows)
    band_of = dictionary(f => b for (b, f) in enumerate(job.out_freqs))
    stokes = let (p, q) = allequal(a.poltypes for a in ants) ? first(ants).poltypes : (:R, :L)
        map(VLBIData.feeds_to_stokes, [(p, p), (q, q), (p, q), (q, p)])
    end
    slot_index = VLBIData.feed_slot_map(stokes)
    receptor = dictionary(c => Symbol(c) for c in _POLS)
    slot(i, a, p) = @something findfirst(==(receptor[p]), ants[a].poltypes) error("$(job.swin_path): record $i has " *
        "polarization $p, not a receptor of telescope $(ants[a].name), which has $(join(ants[a].poltypes, ", "))")
    nsources = length(job.calc.sources)
    all(<(nsources), t.source_index) ||
        error("$(job.swin_path): a source index is outside the 0-based range of the $nsources sources of the .calc")

    rows = groupfind(r -> (r.mjd, r.seconds, r.baseline), t)
    weight = zeros(_NSLOTPAIRS, nband, length(rows))  # Float64 sums, stored as Float32
    cell = similar(t.baseline, Int)
    for (r, ix) in enumerate(rows)
        allequal(view(t.uvw, ix)) && allequal(view(t.source_index, ix)) ||
            error("$(job.swin_path): records $ix of one integration and baseline differ in uvw or source index")
        for i in ix
            band = @something get(band_of, t.freq_index[i], nothing) error("$(job.swin_path): record $i has freq " *
                "index $(t.freq_index[i]), not an output band of the configuration ($(join(job.out_freqs, ", ")))")
            a, b = divrem(t.baseline[i], 256)
            p, q = t.pol_pair[i]
            cell[i] = _cell(nband, r, band, slot_index[slot(i, a, p), slot(i, b, q)])
        end
    end
    # counting sort of the records by cell, file order within a cell: far faster than sortperm or grouping
    starts = zeros(Int, length(weight) + 1)
    foreach(c -> starts[c+1] += 1, cell)
    starts[1] = 1
    cumsum!(starts, starts)
    recno = similar(cell)
    next = starts[1:end-1]
    for (i, c) in pairs(cell)
        recno[next[c]] = i - 1
        next[c] += 1
        weight[c] += t.weight[i]
    end
    cells = DifxCells(t.visibility.data, _SWIN_HEADER_BYTES + sizeof(ComplexF32) * nchan, nchan, nband, starts, recno)
    W = Float32.(weight)
    bandk = repeat(1:nband; inner=nchan)

    heads = t[map(first, collect(rows))]
    srcs = sources(job)
    frq = frequencies(job.freq_windows)
    wt = StructArray((;
        baseline = map(bl -> Baseline(map(a -> ants[a].name, divrem(bl, 256))), heads.baseline),
        datetime = map((d, s) -> DateTime(modified_julian_day(d)) + round(Millisecond, s), heads.mjd, heads.seconds),
        uvw = map(-, heads.uvw),
        source = map(i -> srcs[i].name, heads.source_index),
        source_id = Int.(heads.source_index),
        int_time = fill(convert(typeof(1f0u"s"), only(job.input.configs).int_time), length(rows)),
        visibility = mapview(m -> KeyedArray(m; stokes, freq=frq), cells),
        weight = mapview(r -> KeyedArray(view(W, :, bandk, r); stokes, freq=frq), axes(W, 3)),
    ))
    _check_row_order(wt, job.path)
end
