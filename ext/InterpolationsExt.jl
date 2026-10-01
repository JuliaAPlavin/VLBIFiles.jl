module InterpolationsExt

using Interpolations
using VLBIFiles
using VLBIFiles: FitsImage

VLBIFiles.image_stored(fimg::FitsImage) = linear_interpolation(VLBIFiles.image_stored(VLBIFiles.KeyedArray, fimg); extrapolation_bc=zero(eltype(fimg.data)))

# better to subtract and then interpolate, than the other way around
VLBIFiles.image_residual(fimg::FitsImage) = linear_interpolation(VLBIFiles.image_residual(VLBIFiles.KeyedArray, fimg); extrapolation_bc=zero(eltype(fimg.data)))

end
