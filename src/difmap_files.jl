"""
    DifmapModel()
    CleanComponents()

The two on-disk forms of a component model, as explicit format arguments for
`load(MultiComponentModel, src, format)`: a difmap text model (`.mod`, `.IMOD`) and the `AIPS CC`
table of a FITS map. A caller that knows the format states it; the two-argument `load` sniffs the
file content (`is_fits`) and dispatches to one of these.
"""
struct DifmapModel end
struct CleanComponents end

load(T::Type{MultiComponentModel}, fimg::FitsImage) = load(T, fimg.path, CleanComponents())

load(T::Type{MultiComponentModel}, src) =
    load(T, abspath(src), is_fits(abspath(src)) ? CleanComponents() : DifmapModel())

function load(::Type{MultiComponentModel}, src, ::DifmapModel)
    has_data = any(line -> !isempty(strip(first(split(line, '!'; limit=2)))), eachline(src))
    mat = has_data ? readdlm(src, String, comments=true, comment_char='!')::Matrix{String} :
                     Matrix{String}(undef, 0, 7)
    cols = @p begin
        mat
        map(isempty(_) ? nothing : parse(Float64, rstrip(_, 'v')))
        eachcol()
        NamedTuple{(:flux, :radius, :theta_deg, :major, :ratio, :phi_deg, :T, :freq, :specindex)[1:length(__)]}(__)
    end
    if length(cols) == 3
        @p begin
            cols
            Tables.rows()
            map() do r
                flux = r.flux * u"Jy"
                coords = r.radius .* SVector(sincosd(r.theta_deg))*u"mas"
                Point(; flux, coords)
            end
            MultiComponentModel(__)
        end
    elseif length(cols) >= 7
        @p begin
            cols
            Tables.rows()
            map() do r
                flux = r.flux * u"Jy"
                coords = r.radius .* SVector(sincosd(r.theta_deg))*u"mas"
                σ_major = InterferometricModels.fwhm_to_σ(something(r.major, 0.0))*u"mas"
                if σ_major == 0
                    Point(; flux, coords)
                elseif r.ratio == 1
                    CircularGaussian(; flux, σ=σ_major, coords)
                else
                    EllipticGaussian(; flux, σ_major, ratio_minor_major=r.ratio, pa_major=deg2rad(r.phi_deg), coords)
                end
            end
            MultiComponentModel(Tuple(__))
        end
    else
        error("Unsupported: $(length(cols)) columns")
    end
end

function _last_hdu(f::FITS, extname)
    best_hdu = nothing
    best_ver = -1
    for i in 1:length(f)
        FITSIO.fits_movabs_hdu(f.fitsfile, i)
        FITSIO.fits_try_read_extname(f.fitsfile) == extname || continue
        ver = get(read_header(f[i]), "EXTVER", 0)
        ver >= best_ver && (best_hdu = f[i]; best_ver = ver)
    end
    best_hdu
end

function load(::Type{MultiComponentModel}, src, ::CleanComponents)
    mod = FITS(src) do f
        hdu = @something _last_hdu(f, "AIPS CC") error("no AIPS CC table in $src")
        @p hdu |>
            columntable |>
            rowtable |>
            map() do c
                ctype = get(c, Symbol("TYPE OBJ"), 0)
                common = (flux = c.FLUX*u"Jy", coords=SVector(c.DELTAX, c.DELTAY) * 3.6e6u"mas")
                if ctype == 0
                    Point(; common...)
                elseif ctype == 1
                    σ_major = InterferometricModels.fwhm_to_σ(c.var"MAJOR AX") * 3.6e6u"mas"
                    if c.var"MAJOR AX" == c.var"MINOR AX"
                        CircularGaussian(; common..., σ=σ_major)
                    else
                        EllipticGaussian(; common..., σ_major, ratio_minor_major=c.var"MINOR AX" / c.var"MAJOR AX", pa_major=deg2rad(c.var"POSANGLE"))
                    end
                else
                    error("Unsupported component type: `TYPE OBJ == $ctype`.")
                end
            end |>
            MultiComponentModel
    end
    if all(c -> c isa Point, components(mod))
        @assert isconcretetype(eltype(components(mod)))
    end
    return mod
end


function save(file, mod::MultiComponentModel)
    open(file, "w") do io
        write(io, "! Flux (Jy) Radius (mas)  Theta (deg)  Major FWHM (mas)  Axial ratio   Phi (deg) T \\\n! Freq (Hz)     SpecIndex\n")
        for comp in components(mod)
            @assert any(T -> comp isa T, (Point, CircularGaussian, EllipticGaussian))
            radius = hypot(coords(comp)...)
            theta° = atand(coords(comp)...)
            write(io, f"""{ustrip(u"Jy", flux(comp)):10.6g}v""")
            write(io, f""" {ustrip(u"mas", radius):11.6g}v""")
            write(io, f""" {theta°:11.6g}v""")
            if !(comp isa Point)
                write(io, f""" {ustrip(u"mas", fwhm_max(comp)):11.6g}v""")
                write(io, f""" {fwhm_min(comp) / fwhm_max(comp):11.6g}{comp isa EllipticGaussian ? "v" : " "}""")
                write(io, f""" {comp isa EllipticGaussian ? rad2deg(position_angle(comp)) : 0:10.6g} """)
                write(io, f""" {1:d}""")
            end
            write(io, "\n")
        end
    end
end
