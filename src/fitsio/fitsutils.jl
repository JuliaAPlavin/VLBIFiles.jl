function name(hdu::FITSIO.HDU)
    fits_movabs_hdu(hdu.fitsfile, hdu.ext)
    return fits_try_read_extname(hdu.fitsfile)
end

"All HDUs of `fits` named `extname`, in file order."
hdus_named(fits::FITS, extname::AbstractString) = [fits[i] for i in 1:length(fits) if name(fits[i]) == extname]

# Named access returns the first matching HDU, which would silently truncate repeated tables.
function unique_hdu(fits::FITS, extname::AbstractString)
    n = length(hdus_named(fits, extname))
    n == 1 || error("$n HDUs named $extname in $(fits.filename); expected exactly one")
    fits[extname]
end

# Ignore stray CTYPE cards beyond the declared axis count.
function axis_types(fh::FITSHeader)
    naxis = @oget fh["MAXIS"] fh["NAXIS"]
    @p pairs(fh) filtermap() do (k, v)
        m = match(r"^CTYPE(\d+)$", k)
        !isnothing(m) && parse(Int, m[1]) ≤ naxis ? v : nothing
    end
end

_ismatch(needle::AbstractString, haystack::AbstractString) = needle == haystack
_ismatch(needle::Regex, haystack::AbstractString) = occursin(needle, haystack)

function axis_ind(fh::FITSHeader, ctype)
    matching_card = @p pairs(fh) filteronly() do (k, v)
        v isa AbstractString && _ismatch(ctype, v)
    end
    key = matching_card.first
    m = match(r"^CTYPE(\d+)$", key)
    return parse(Int, m[1])
end

axes_dicts_all(fh::FITSHeader) = @p axis_types(fh) map(axis_dict(fh, _))

function axis_dict(fh::FITSHeader, ctype)
    ind = axis_ind(fh, ctype)
    re = (@oget fh["XTENSION"]) == "BINTABLE" ?
        Regex("^(MAXIS|CTYPE|CDELT|CRPIX|CRVAL)$(ind)\$") :  # fits idi / bintables in general
        Regex("^([A-Z]+)$(ind)\$")  # uvfits
    matching_cards = [match(re, k)[1] => v for (k, v) in pairs(fh) if occursin(re, k)]
    return Dict(matching_cards)
end

# The equinox is not read: positions are taken as ICRS.
function header_coords(fh::FITSHeader, kind::Symbol; ra_ctype, dec_ctype)
    ra, dec = if kind === :crval
        (axis_dict(fh, ra_ctype)["CRVAL"], axis_dict(fh, dec_ctype)["CRVAL"])
    elseif kind === :obs
        (fh["OBSRA"], fh["OBSDEC"])
    else
        throw(ArgumentError("invalid coordinate kind $(repr(kind)); expected :crval or :obs"))
    end
    ICRSCoords(ra * u"°", dec * u"°")
end

axis_val(args...; zero_reference=false) = axis_vals(args...; zero_reference) |> only
axis_vals(fh::FITSHeader, ctype; zero_reference=false) = axis_vals(axis_dict(fh, ctype); zero_reference)
_axis_length(dict::Dict) = @oget dict["NAXIS"] dict["MAXIS"]

function axis_vals(dict::Dict; zero_reference=false)
    n = _axis_length(dict)
    crpix = @oget dict["CRPIX"] 1   # degenerate axes may carry only CRVAL
    cdelt = @oget dict["CDELT"] 1
    if zero_reference
        return ((1:n) .- crpix) .* cdelt
    else
        return dict["CRVAL"] .+ ((1:n) .- crpix) .* cdelt
    end
end


# RA/DEC are singleton axes whose CRVAL is the phase centre, header metadata read by `ICRSCoords`, not a data coordinate.
function named_axiskeys_tablecol(fh::FITSHeader)
    ax_dicts = axes_dicts_all(fh)
    @p ax_dicts map() do r
        name = Symbol(r["CTYPE"])
        name => (name ∈ (:RA, :DEC) ? Base.OneTo(_axis_length(r)) : axis_vals(r))
    end NamedTuple
end

const val_to_stokes = Dict(
    -8 => :YX, -7 => :XY, -6 => :YY, -5 => :XX,
    -4 => :LR, -3 => :RL, -2 => :LL, -1 => :RR,
    1 => :I, 2 => :Q, 3 => :U, 4 => :V,
)

# Normalize the legacy FITS-IDI band-axis name; UVFITS keeps `IF`.
_idi_axname(k::Symbol) = k === :IF ? :BAND : k

function named_axiskeys_tablecol_fitsidi(fh::FITSHeader)
    base = named_axiskeys_tablecol(fh)
    updvals = map(keys(base), values(base)) do k, vals
        # COMPLEX labels are positional; writers disagree on their CRVAL origin.
        k == :COMPLEX ? [:re, :im, :wt][eachindex(vals)] :
        k == :STOKES  ? getindex.(Ref(val_to_stokes), vals) :
        vals
    end
    NamedTuple{map(_idi_axname, keys(base))}(updvals)
end

function named_axiskeys_tablecol_uvfits(fh::FITSHeader)
    base = named_axiskeys_tablecol(fh)
    updvals = map(keys(base), values(base)) do k, vals
        k == :COMPLEX            ? [:re, :im, :wt][eachindex(vals)] :   # positional; UVFITS COMPLEX CRVAL is meaningless
        k == :STOKES             ? getindex.(Ref(val_to_stokes), vals) :
        k ∈ (:FREQ, :IF, :RA, :DEC) ? vals :
        error("unexpected UVFITS data axis $k")
    end
    NamedTuple{keys(base)}(updvals)
end
