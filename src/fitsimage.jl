Base.@kwdef struct FitsImage{TD}
    path::String
    header::FITSHeader
    data::TD
end

AxisKeys.KeyedArray(fimg::FitsImage) = isnothing(fimg.data) ? error("Image data not loaded") : fimg.data::KeyedArray

load(::Type{KeyedArray}, path) = load(FitsImage, path).data

function load(::Type{FitsImage}, path; read_data=true)
    path = abspath(path)  # for RFC.File
    FITS(path) do f
        primary = f[1]
        header = read_header(primary)

        data = if read_data
            haskey(header, "BSCALE") && @assert header["BSCALE"] == 1
            haskey(header, "BZERO" ) && @assert header["BZERO" ] == 0
            uppercase(header["BUNIT"]) ∈ ("JY/BEAM", "JY/PIXEL") || @warn "Unknown BUNIT" header["BUNIT"]
            data = read(primary)
            ndims(data) ∈ (2, 4) || error("Unexpected data shape: $(size(data))")
            if ndims(data) == 4
                data = dropdims(data, dims=(3, 4))
            end
            KeyedArray(data; image_named_axiskeys(header)...)
        else
            nothing
        end

        return FitsImage(; path, header, data)
    end
end

AxisKeys.axiskeys(fi::FitsImage) = image_axiskeys(fi.header)
AxisKeys.named_axiskeys(fi::FitsImage) = image_named_axiskeys(fi.header)
image_axiskeys(fh::FITSHeader) = values(image_named_axiskeys(fh))
function image_named_axiskeys(fh::FITSHeader)
    mul = 1u"°" |> u"mas"
    ra  = axis_vals(fh, r"RA-+SIN", zero_reference=true) * mul
    dec = axis_vals(fh, r"DEC-+SIN", zero_reference=true) * mul
    (; ra, dec)
end

# The RA and Dec pixel steps, in degrees.
_pixel_cdelts(fi::FitsImage) = (axis_dict(fi.header, r"RA-+SIN")["CDELT"], axis_dict(fi.header, r"DEC-+SIN")["CDELT"])

function pixel_size(fi::FitsImage)
    ra_step, dec_step = abs.(_pixel_cdelts(fi))
    @assert ra_step == dec_step
    return ra_step * u"°" .|> u"mas"
end

function pixel_steps(fi::FitsImage)
    ra_step, dec_step = _pixel_cdelts(fi)
    @assert abs(ra_step) == abs(dec_step)
    return SVector(ra_step, dec_step) .* u"°" .|> u"mas"
end

function pixel_area(fi::FitsImage)
    ra_step, dec_step = abs.(_pixel_cdelts(fi))
    return (ra_step * u"°" .|> u"mas") * (dec_step * u"°" .|> u"mas")
end

load(::Type{Beam}, src) = Beam(load(FitsImage, src; read_data=false))
InterferometricModels.beam(x::Union{FitsImage,FITSHeader}) = Beam(x)

"""
    Beam(fi::FitsImage)

Restoring beam of the image: the `BMAJ`/`BMIN`/`BPA` header cards when present, else the
`AIPS CG` table, whose rows must all lie in the image channel and agree.
"""
InterferometricModels.Beam(fi::FitsImage) = haskey(fi.header, "BMAJ") ? Beam(fi.header) : _cg_beam(fi)
InterferometricModels.Beam(fh::FITSHeader) = _beam((; BMAJ=fh["BMAJ"], BMIN=fh["BMIN"], BPA=fh["BPA"]))

# FWHM axes and position angle in degrees, as in both header cards and AIPS CG rows
_beam(b) = Beam(EllipticGaussian,
    σ_major = InterferometricModels.fwhm_to_σ(b.BMAJ * u"°" .|> u"mas"),
    ratio_minor_major = b.BMIN / b.BMAJ,
    pa_major = deg2rad(b.BPA),
)

# AIPS Memo 117 §6.2: each row is the actual restoring beam of the channel at its FREQUENCY
function _cg_beam(fi::FitsImage)
    rows = FITS(fi.path) do f
        haskey(f, "AIPS CG") || error("no restoring beam in $(fi.path): no BMAJ/BMIN/BPA cards and no AIPS CG table")
        StructArrays.fromtable(unique_hdu(f, "AIPS CG"))
    end
    chan = axis_val(fi.header, "FREQ") ± abs(axis_dict(fi.header, "FREQ")["CDELT"]) / 2
    all(∈(chan), rows.FREQUENCY) ||
        error("AIPS CG rows at $(unique(rows.FREQUENCY)) Hz lie outside the image channel $chan Hz in $(fi.path)")
    beams = map(r -> (; r.BMAJ, r.BMIN, r.BPA), rows)
    allequal(beams) || error("AIPS CG rows disagree in $(fi.path): $(unique(beams))")
    _beam(first(beams))
end

frequency(fi::FitsImage) = axis_val(fi.header, "FREQ") * u"Hz" |> u"GHz"

"""
    ICRSCoords(fi::FitsImage; kind::Symbol)

Sky position recorded in a FITS image header:
- `kind=:crval`: `CRVAL` of the RA and Dec axes, the image reference position;
- `kind=:obs`: `OBSRA`/`OBSDEC`, the antenna pointing position.

The equinox is not read: positions are taken as ICRS.
"""
ICRSCoords(fi::FitsImage; kind::Symbol) = header_coords(fi.header, kind; ra_ctype=r"RA-+SIN", dec_ctype=r"DEC-+SIN")


function prepare_header(image::KeyedArray{<:Any,2}; unit::String="JY/PIXEL", freq::Union{Real,Nothing}=nothing)
    Unitful.unit(eltype(image)) == u"Jy" || error("Only images with Jy units are supported, corresponding to Jy/pix; got $(Unitful.unit(eltype(image)))")
    axks = axiskeys(image)
    pixsizes = step.(axks)
    map(NamedTuple{(:key,:value,:comment)}, [
        ("SIMPLE", true, "conforms to FITS standard"),
        ("BITPIX", -64, "array data type"),
        ("NAXIS", 2, "number of array dimensions"),
        ("NAXIS1", size(image, 1), ""),
        ("NAXIS2", size(image, 2), ""),
        ("EXTEND", true, ""),
        ("CTYPE1", "RA---SIN", ""),
        ("CTYPE2", "DEC--SIN", ""),
        ("CDELT1", ustrip(u"°", pixsizes[1]), ""),
        ("CDELT2", ustrip(u"°", pixsizes[2]), ""),
        ("FREQ", freq, ""),
        ("CRPIX1", -(first(axks[1]) / pixsizes[1] - 1), ""),
        ("CRPIX2", -(first(axks[2]) / pixsizes[2] - 1), ""),
        ("BUNIT", unit, ""),
        ("STOKES", "I", ""),
    ]) |> FITSHeader
end

function save(fname, image::KeyedArray{<:Any,2}; kwargs...)
    header = prepare_header(image; kwargs...)
    data = ustrip.(u"Jy", AxisKeys.keyless_unname(image))
    path = abspath(fname)
    mktempdir(dirname(path)) do dir
        tmp = joinpath(dir, basename(path))
        FITS(tmp, "w") do f
            FITSIO.write(f, data; header)
        end
        mv(tmp, path; force=true)
    end
end


image_stored(::Type{KeyedArray}, fimg::FitsImage) = fimg.data
image_clean(fimg::FitsImage; beam=Beam(fimg)) = ustrip ∘ intensity(convolve(load(MultiComponentModel, fimg.path), beam))

image_residual(::Type{KeyedArray}, fimg::FitsImage) = _image_op(-, image_stored(KeyedArray, fimg), image_clean(KeyedArray, fimg))

image_clean_with_residual(::Type{KeyedArray}, fimg::FitsImage; beam=Beam(fimg)) = _image_op(+, image_clean(KeyedArray, fimg; beam), image_residual(KeyedArray, fimg))
image_clean_with_residual(fimg::FitsImage; beam=Beam(fimg)) = _image_op(+, image_clean(fimg; beam), image_residual(fimg))

_image_op(op, a::KeyedArray, b::KeyedArray) = op.(a, b)
_image_op(op, a, b) = @inline xy -> op(a(xy), b(xy))
