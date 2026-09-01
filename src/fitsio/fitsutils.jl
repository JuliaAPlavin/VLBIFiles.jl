using FITSIO: fits_get_num_rows, TableHDU, assert_open, fits_movabs_hdu, fits_get_colnum, fits_get_col_info, CFITSIO, fits_try_read_extname

function name(hdu::FITSIO.HDU)
    fits_movabs_hdu(hdu.fitsfile, hdu.ext)
    return fits_try_read_extname(hdu.fitsfile)
end

# Only the first MAXIS (bintable/FITS-IDI) or NAXIS (image/uvfits) axes are regular; any stray CTYPE
# card beyond that count is not an axis. Memo 114 §4.1.1. E.g., Obit writes a degenerate blank CTYPE7 past MAXIS=6.
function axis_types(fh::FITSHeader)
    naxis = @oget fh["MAXIS"] fh["NAXIS"]
    @p pairs(fh) filtermap() do (k, v)
        m = match(r"^CTYPE(\d+)$", k)
        !isnothing(m) && parse(Int, m[1]) ≤ naxis ? v : nothing
    end
end

_ismatch(needle::AbstractString, haystack::AbstractString) = needle == haystack
_ismatch(needle::Regex, haystack::AbstractString) = occursin(needle, haystack)
_ismatch(needle, haystack) = false

function axis_ind(fh::FITSHeader, ctype)
    matching_card = @p pairs(fh) filteronly() do (k, v)
        _ismatch(ctype, v)
    end
    key = matching_card.first
    m = match(r"^CTYPE(\d)$", key)
    return parse(Int, m[1])
end

axes_dicts_all(fh::FITSHeader) = @p axis_types(fh) map(axis_dict(fh, _))

function axis_dict(fh::FITSHeader, ctype)
    ind = axis_ind(fh, ctype)
    re = (@oget fh["XTENSION"]) == "BINTABLE" ?
        Regex("^(MAXIS|CTYPE|CDELT|CRPIX|CRVAL)$(ind)\$") :  # fits idi / bintables in general
        Regex("^([A-Z]+)$(ind)\$")  # uvfits, also hardcode whitelist?
    matching_cards = [match(re, k)[1] => v for (k, v) in pairs(fh) if occursin(re, k)]
    return Dict(matching_cards)
end

axis_val(args...; zero_reference=false) = axis_vals(args...; zero_reference) |> only
axis_vals(fh::FITSHeader, ctype; zero_reference=false) = axis_vals(axis_dict(fh, ctype); zero_reference)
function axis_vals(dict::Dict; zero_reference=false)
    n = @oget dict["NAXIS"] dict["MAXIS"]
    crpix = @oget dict["CRPIX"] 1   # degenerate axes (e.g. UVFITS singleton RA/DEC) carry only CRVAL
    cdelt = @oget dict["CDELT"] 1
    if zero_reference
        return ((1:n) .- crpix) .* cdelt
    else
        return dict["CRVAL"] .+ ((1:n) .- crpix) .* cdelt
    end
end


function named_axiskeys_tablecol(fh::FITSHeader)
    ax_dicts = axes_dicts_all(fh)
    @p ax_dicts map() do r
        name = Symbol(r["CTYPE"])
        name => axis_vals(r)
    end NamedTuple
end

const val_to_stokes = Dict(
    -8 => :YX, -7 => :XY, -6 => :YY, -5 => :XX,
    -4 => :LR, -3 => :RL, -2 => :LL, -1 => :RR,
    1 => :I, 2 => :Q, 3 => :U, 4 => :V,
)

# Obit/AIPS write the FITS-IDI band axis under the legacy name 'IF'; Memo 114 Table 12 calls it 'BAND'.
# UVFITS keeps 'IF', so normalize only on the FITS-IDI path.
_idi_axname(k::Symbol) = k === :IF ? :BAND : k

function named_axiskeys_tablecol_fitsidi(fh::FITSHeader)
    base = named_axiskeys_tablecol(fh)
    updvals = map(keys(base), values(base)) do k, vals
        # COMPLEX is positional: Memo 114 §4.1.1 fixes the ELEMENT ORDER (real, imaginary[, weight]) of
        # that axis, not how a writer numbers its coordinate. VLBA/DiFX declares it 1-based (CRVAL1=1,
        # values 1,2,3), JIVE — MkIV/tConvert, SFXC, DZB, i.e. the whole EVN archive — 0-based
        # (CRVAL1=0, values 0,1,2); AIPS FITLD reads both. The 2-element form (no embedded weight,
        # e-MERLIN) is the same axis truncated.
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
