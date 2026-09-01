struct GroupedHDU <: FITSIO.HDU
    fitsfile::FITSIO.FITSFile
    ext::Int
end

function _deduplicate_pnames!(pnames)
    for i in eachindex(pnames)
        while pnames[i] in @view pnames[begin:i-1]
            pnames[i] = "_" * pnames[i]
        end
    end
    pnames
end

function Base.read(hdu::GroupedHDU)
    FITSIO.assert_open(hdu)
    FITSIO.fits_movabs_hdu(hdu.fitsfile, hdu.ext)
    sz = FITSIO.fits_get_img_size(hdu.fitsfile) |> Tuple
    @assert first(sz) == 0
    h = FITSIO.read_header(hdu)
    ngroups = h["GCOUNT"]
    pcount = h["PCOUNT"]

    pnames = map(1:pcount) do i
        h["PTYPE$i"]
    end
    _deduplicate_pnames!(pnames)

    ps_scalezero = ntuple(pcount) do i
        get(h, "PSCAL$i", 1.0), get(h, "PZERO$i", 0.0)
    end
    haskey(h, "BSZERO") && @warn "FITS header contains BSZERO keyword, probably a typo"

    ptype = NTuple{pcount, Float32}
    result_grp = NamedTuple{Tuple(Symbol.(pnames))}(ntuple(_ -> Float64[], pcount))
    result_data = Array{Float32}(undef, Base.tail(sz)..., ngroups)

    T = FITSIO.type_from_bitpix(FITSIO.fits_get_img_equivtype(hdu.fitsfile))
    @assert T == Float32

    buf_grp = Array{Cfloat}(undef, pcount)
    buf_data = Array{Cfloat}(undef, Base.tail(sz))

    _fill_data!(ngroups, hdu, buf_grp, buf_data, result_grp, result_data, ptype, ps_scalezero)

    return (; result_grp..., DATA=result_data)
end

function _fill_data!(ngroups, hdu, buf_grp, buf_data, result_grp, result_data, ::Type{ptype}, ps_scalezero) where {ptype}
    for groupix in 1:ngroups
        status = Ref{Cint}(0)
        @ccall FITSIO.libcfitsio.ffggpe(
            hdu.fitsfile.ptr::Ptr{Cvoid},
            groupix::Clong,
            1::Clong,  # firstelem
            length(buf_grp)::Clong,
            buf_grp::Ptr{Cfloat},
            status::Ref{Cint},
        )::Cint
        FITSIO.fits_assert_ok(status[])

        anynul = Ref{Cint}(0)
        @ccall FITSIO.libcfitsio.ffgpve(
            hdu.fitsfile.ptr::Ptr{Cvoid},
            groupix::Clong,
            1::Clong,  # firstelem
            length(buf_data)::Clong,
            0.0::Cfloat,  # nulval
            buf_data::Ptr{Cfloat},
            anynul::Ref{Cint},
            status::Ref{Cint},
        )::Cint
        @assert anynul[] == 0
        FITSIO.fits_assert_ok(status[])

        map(Tuple(result_grp), ptype(buf_grp), ps_scalezero) do vres, val, scalezero
            push!(vres, muladd(val, scalezero...))
        end
        selectdim(result_data, ndims(result_data), groupix) .= buf_data
    end
end

using Mmap

"""
    MmapGroupContext

Memory-mapped context for one random-groups data unit.
"""
struct MmapGroupContext
    data::Vector{UInt8}
    data_start::Int
    group_bytes::Int
    pcount::Int
    data_elem_size::Int       # |BITPIX|/8 (typically 4 for BITPIX=-32)
    data_nelem_per_group::Int # prod(NAXIS2..NAXISm)
    ngroups::Int
end

function _mmap_groupedhdu_context(hdu::GroupedHDU)
    fits_movabs_hdu(hdu.fitsfile, hdu.ext)
    filepath = fits_file_name(hdu.fitsfile)
    isfile(filepath) || return nothing

    sz = FITSIO.fits_get_img_size(hdu.fitsfile) |> Tuple
    @assert first(sz) == 0 "Not a random-groups HDU (NAXIS1 != 0)"
    h = FITSIO.read_header(hdu)
    bitpix = h["BITPIX"]
    elem_size = abs(bitpix) ÷ 8
    @assert bitpix == -32 "Only BITPIX=-32 (Float32) random groups supported; got BITPIX=$bitpix"

    # Lazy DATA access does not apply BSCALE/BZERO.
    bscale = Float64(get(h, "BSCALE", 1.0))
    bzero  = Float64(get(h, "BZERO",  0.0))
    (bscale == 1.0 && bzero == 0.0) || throw(ArgumentError(
        "Random-groups data BSCALE=$bscale, BZERO=$bzero — non-trivial scaling " *
        "on the data array is not supported by lazycolumntable(::GroupedHDU). " *
        "Fall back to the eager Base.read(hdu) path for this file."))

    pcount = h["PCOUNT"]
    ngroups = h["GCOUNT"]
    data_nelem = prod(Base.tail(sz))   # NAXIS2 × NAXIS3 × ... × NAXISm
    group_bytes = (pcount + data_nelem) * elem_size

    addr = _fits_get_hduaddr(hdu.fitsfile)
    io = open(filepath, "r")
    data = Mmap.mmap(io, Vector{UInt8})
    close(io)
    ccall(:madvise, Cint, (Ptr{UInt8}, Csize_t, Cint), pointer(data), length(data), 2)  # MADV_SEQUENTIAL

    return MmapGroupContext(data, addr.datastart, group_bytes,
                            pcount, elem_size, Int(data_nelem), Int(ngroups))
end

"""
    MmapGroupDataRow{T}

A flat lazy view of one random-group data block. Consumers restore its dimensions.
"""
struct MmapGroupDataRow{T<:AbstractFloat} <: AbstractVector{T}
    ctx::MmapGroupContext
    pos::Int
    repeat::Int
end

Base.size(r::MmapGroupDataRow) = (r.repeat,)
Base.IndexStyle(::Type{<:MmapGroupDataRow}) = IndexLinear()

@inline function Base.getindex(r::MmapGroupDataRow{T}, i::Int) where {T<:AbstractFloat}
    @boundscheck checkbounds(r, i)
    ctx = r.ctx
    off = r.pos + (i - 1) * ctx.data_elem_size
    raw = GC.@preserve ctx ntoh(unsafe_load(Ptr{Float32}(pointer(ctx.data, off))))
    return T(raw)
end

"""
    MmapGroupColumn{ET}

Lazy column over all groups. Scalar parameters apply PSCAL/PZERO; DATA entries are
`MmapGroupDataRow` views.
"""
struct MmapGroupColumn{ET} <: AbstractVector{ET}
    ctx::MmapGroupContext
    byte_offset_in_group::Int
    repeat::Int
    pscal::Float64
    pzero::Float64
end

Base.size(c::MmapGroupColumn) = (c.ctx.ngroups,)
Base.IndexStyle(::Type{<:MmapGroupColumn}) = IndexLinear()

# Nonzero offsets require Float64 headroom, notably for Julian dates.
_column_eltype(pscal::Float64, pzero::Float64) = pzero == 0.0 ? Float32 : Float64

@inline function Base.getindex(c::MmapGroupColumn{ET}, g::Int) where {ET<:AbstractFloat}
    @boundscheck checkbounds(c, g)
    ctx = c.ctx
    pos = ctx.data_start + (g - 1) * ctx.group_bytes + c.byte_offset_in_group + 1
    raw = GC.@preserve ctx ntoh(unsafe_load(Ptr{Float32}(pointer(ctx.data, pos))))
    return ET(muladd(raw, c.pscal, c.pzero))
end

@inline function Base.getindex(c::MmapGroupColumn{MmapGroupDataRow{T}}, g::Int) where {T<:AbstractFloat}
    @boundscheck checkbounds(c, g)
    ctx = c.ctx
    pos = ctx.data_start + (g - 1) * ctx.group_bytes + c.byte_offset_in_group + 1
    return MmapGroupDataRow{T}(ctx, pos, c.repeat)
end

"""
    lazycolumntable(hdu::GroupedHDU) → NamedTuple

Return memory-mapped random-group columns, or `nothing` for non-file-backed HDUs.
"""
function lazycolumntable(hdu::GroupedHDU)
    ctx = _mmap_groupedhdu_context(hdu)
    ctx === nothing && return nothing
    h = FITSIO.read_header(hdu)

    pcount = ctx.pcount
    pnames = map(1:pcount) do i
        h["PTYPE$i"]
    end
    _deduplicate_pnames!(pnames)

    params = ntuple(pcount) do i
        pscal = Float64(get(h, "PSCAL$i", 1.0))
        pzero = Float64(get(h, "PZERO$i", 0.0))
        offset = (i - 1) * ctx.data_elem_size
        ET = _column_eltype(pscal, pzero)
        MmapGroupColumn{ET}(ctx, offset, 1, pscal, pzero)
    end

    data_col = MmapGroupColumn{MmapGroupDataRow{Float32}}(
        ctx, ctx.pcount * ctx.data_elem_size, ctx.data_nelem_per_group, 1.0, 0.0)
    data_lazy = mapview(colarray_postfunc(h, Val(:DATA)), data_col)

    sym_pnames = Tuple(Symbol.(pnames))
    return NamedTuple{(sym_pnames..., :DATA)}((params..., data_lazy))
end

materialize_columns(cols::NamedTuple{N, <:Tuple{Vararg{MmapGroupColumn}}}) where {N} = map(collect, cols)

function prefetch!(c::MmapGroupColumn, rows::AbstractUnitRange{<:Integer})
    ctx = c.ctx
    start = ctx.data_start + (first(rows) - 1) * ctx.group_bytes
    ccall(:madvise, Cint, (Ptr{UInt8}, Csize_t, Cint),
          pointer(ctx.data, start + 1), length(rows) * ctx.group_bytes, Cint(3))   # MADV_WILLNEED = 3
    return nothing
end
