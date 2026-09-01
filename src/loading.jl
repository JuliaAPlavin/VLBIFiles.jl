"""
    is_fits(src) -> Bool

Whether `src` is a FITS file: its first bytes are the mandatory `SIMPLE  =` card. Content, not a
file name and not a text marker — a binary header read as text is what a text-marker sniff gets
wrong.
"""
is_fits(src) = open(io -> startswith(String(read(io, 9)), "SIMPLE  ="), abspath(src))

# a difmap model is a text file whose first non-comment, non-blank line is a row of numbers (3 for a
# delta model, 7 or more for Gaussians); a comment-only file is an empty model
function is_difmap_model(src)
    for line in eachline(src)
        isvalid(line) || return false
        body = strip(first(split(line, '!'; limit=2)))
        isempty(body) && continue
        fields = split(body)
        return length(fields) >= 3 && all(f -> !isnothing(tryparse(Float64, rstrip(f, 'v'))), fields)
    end
    true
end

function guess_type(src)
    src = abspath(src)  # for RFC.File
    if is_fits(src)
        hdunames, ctypes = try
            FITS(src) do f
                map(name, f), axis_types(read_header(f[1]))
            end
        catch err
            error("cannot read $src as FITS: $(sprint(showerror, err))")
        end
        if "RA---SIN" ∈ ctypes
            return FitsImage
        elseif "COMPLEX" ∈ ctypes
            return UVData  # UVFITS
        elseif "UV_DATA" ∈ hdunames
            return UVData  # FITSIDI
        else
            error("Cannot guess data type using FITS header of $src")
        end
    end
    line = first(eachline(src))
    if isvalid(line) && startswith(line, "* This file processed by ")
        Alist
    elseif is_difmap_model(src)
        MultiComponentModel
    else
        error("Cannot guess data type of $src: not FITS, not an alist, and not a difmap model")
    end
end

load(src; kwargs...) = load(guess_type(src), src; kwargs...)
