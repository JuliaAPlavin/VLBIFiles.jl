function guess_type(src)
    src = abspath(src)  # for RFC.File
    line = first(eachline(src))
    if isvalid(line) && startswith(line, r"! \w+")
        MultiComponentModel
    elseif isvalid(line) && startswith(line, "* This file processed by ")
        Alist
    else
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
end

load(src; kwargs...) = load(guess_type(src), src; kwargs...)
