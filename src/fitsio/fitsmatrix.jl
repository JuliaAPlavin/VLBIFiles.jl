using NamedDims: NamedDimsArray

# Lazy `(stokes, channel)` view over a flat FITS COMPLEX block.
const _BLOCK_AXES = (:COMPLEX, :stokes, :channel)
struct FitsVMatrix{T,P} <: AbstractMatrix{Complex{T}}
    block::P
    imsign::Vector{Int8}
end
FitsVMatrix(flat::AbstractArray, n_complex, n_stokes, n_chan, imsign) =
    FitsVMatrix(NamedDimsArray(reshape(flat, n_complex, n_stokes, n_chan), _BLOCK_AXES), imsign)
# Validate `imsign` before inbounds consumers access it.
function FitsVMatrix(block::AbstractArray{T,3}, imsign::Vector{Int8}) where T
    length(imsign) == size(block, :channel) ||
        error("imsign has $(length(imsign)) entries, expected one per channel ($(size(block, :channel)))")
    FitsVMatrix{T,typeof(block)}(block, imsign)
end
Base.size(v::FitsVMatrix) = (size(v.block, :stokes), size(v.block, :channel))
Base.@propagate_inbounds Base.getindex(v::FitsVMatrix, s::Int, k::Int) =
    complex(v.block[COMPLEX=1, stokes=s, channel=k],
            v.imsign[k] * v.block[COMPLEX=2, stokes=s, channel=k])

# Embedded weights occupy the third COMPLEX slot.
struct FitsWMatrixEmb{T,P} <: AbstractMatrix{T}
    block::P
end
FitsWMatrixEmb(flat::AbstractArray, n_complex, n_stokes, n_chan) =
    FitsWMatrixEmb(NamedDimsArray(reshape(flat, n_complex, n_stokes, n_chan), _BLOCK_AXES))
FitsWMatrixEmb(block::AbstractArray{T,3}) where T = FitsWMatrixEmb{T,typeof(block)}(block)
Base.size(w::FitsWMatrixEmb) = (size(w.block, :stokes), size(w.block, :channel))
Base.@propagate_inbounds Base.getindex(w::FitsWMatrixEmb, s::Int, k::Int) = w.block[COMPLEX=3, stokes=s, channel=k]

# Separate FITS-IDI weights contain one value per `(stokes, band)`.
const _WSEP_AXES = (:stokes, :band)
struct FitsWMatrixSep{T,P} <: AbstractMatrix{T}
    block::P
    nchan_per_IF::Int
    n_chan::Int
end
FitsWMatrixSep(flat::AbstractArray, n_stokes, nchan_per_IF, n_chan) =
    FitsWMatrixSep(NamedDimsArray(reshape(flat, n_stokes, n_chan ÷ nchan_per_IF), _WSEP_AXES), nchan_per_IF, n_chan)
FitsWMatrixSep(block::AbstractArray{T,2}, nchan_per_IF, n_chan) where T = FitsWMatrixSep{T,typeof(block)}(block, nchan_per_IF, n_chan)
Base.size(w::FitsWMatrixSep) = (size(w.block, :stokes), w.n_chan)
Base.@propagate_inbounds Base.getindex(w::FitsWMatrixSep, s::Int, k::Int) =
    w.block[stokes=s, band=(k-1) ÷ w.nchan_per_IF + 1]


# Lazy per-channel 2×2 matrices in feed order.
struct CoherencyView{T,C,F} <: AbstractVector{SMatrix{2,2,T,4}}
    mat::C
    slot::SMatrix{2,2,Int8,4}
    n_chan::Int
    absent::T
    value::F
end
Base.size(v::CoherencyView) = (v.n_chan,)
Base.@propagate_inbounds Base.getindex(v::CoherencyView, k::Int) = map(v.slot) do i
    @inline
    i == 0 ? v.absent : v.value(v.mat[i, k])
end
# Keep iteration on the same inlined path as indexed access.
Base.@propagate_inbounds Base.iterate(v::CoherencyView, c::Int=1) =
    c > v.n_chan ? nothing : (@inbounds(v[c]), c + 1)
# Missing numeric matrix entries use NaN.
_absent(::Type{Complex{T}}) where T = Complex{T}(NaN, NaN)
_absent(::Type{T}) where T = T(NaN)
# Reuse the shared Stokes-to-feed mapping across a column.
@inline coherencymatrices(mat, slot::SMatrix{2,2,Int8}; absent=_absent(eltype(mat)), value=identity) =
    CoherencyView(mat, slot, size(mat, 2), absent, value)
function coherencymatrices(col::AbstractVector; absent=_absent(eltype(eltype(col))), value=identity)
    slot = VLBIData.feed_slot_map(axiskeys(first(col), :stokes))   # stokes axis is shared across the column
    mapview(c -> coherencymatrices(c, slot; absent, value), col)
end
