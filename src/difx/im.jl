# DiFX `.im` file: delay-model polynomials per scan, interval, source and antenna. Writers: difxio `writeDifxIM`
# (calcif2), difxcalc11 `d_out.f`, mpifxcorr `utils/calcifMixed.py`; read by mpifxcorr `Model` and difxio
# `populateIM`; DiFX 2.6 and 2.7. Rows in writer order, optional only where a writer may omit them. Every
# antenna must have rows, as populateIM requires.

"Delay derivatives with respect to source offsets l, m (scans with `DELTA LM`); coefficient k in µs/sᵏ/rad or µs/sᵏ/rad²."
Base.@kwdef struct DifxIMLMDerivatives
    ddelay_dl::Vector{Float64}
    ddelay_dm::Vector{Float64}
    d2delay_dldl::Vector{Float64}
    d2delay_dldm::Vector{Float64}
    d2delay_dmdm::Vector{Float64}
end
@batteries DifxIMLMDerivatives

"Delay derivatives with respect to source position X, Y, Z (scans with `DELTA XYZ`); coefficient k in µs/sᵏ/m or µs/sᵏ/m²."
Base.@kwdef struct DifxIMXYZDerivatives
    ddelay_dx::Vector{Float64}
    ddelay_dy::Vector{Float64}
    ddelay_dz::Vector{Float64}
    d2delay_dxdx::Vector{Float64}
    d2delay_dxdy::Vector{Float64}
    d2delay_dxdz::Vector{Float64}
    d2delay_dydy::Vector{Float64}
    d2delay_dydz::Vector{Float64}
    d2delay_dzdz::Vector{Float64}
end
@batteries DifxIMXYZDerivatives

"""
    DifxIMModel

Polynomials of one source and antenna over one interval: coefficient k of each, in the row's unit per sᵏ, for
seconds from the interval start. Angles are in degrees. Optional rows are `nothing` when absent.
"""
Base.@kwdef struct DifxIMModel
    delay::Vector{Float64}  # µs, −(geometric + dry + wet)
    dry::Vector{Float64}  # µs, not negated
    wet::Vector{Float64}  # µs, not negated
    az::Vector{Float64}
    el_corr::Union{Nothing,Vector{Float64}}  # refraction-corrected
    el_geom::Union{Nothing,Vector{Float64}}
    par_angle::Union{Nothing,Vector{Float64}}
    sta::Union{Nothing,@NamedTuple{x::Vector{Float64}, y::Vector{Float64}, z::Vector{Float64}}}  # m; frame not recorded in the file
    u::Vector{Float64}  # m
    v::Vector{Float64}
    w::Vector{Float64}
    lm::Union{Nothing,DifxIMLMDerivatives}
    xyz::Union{Nothing,DifxIMXYZDerivatives}
end
@batteries DifxIMModel

"""
    DifxIMPoly

A polynomial interval starting at integer day `mjd` plus `sec`. `models[a+1, s+1]` is that of antenna `a` and
source `s`: source 0 is the scan's pointing centre, source `j+1` its phase centre `j`.
"""
Base.@kwdef struct DifxIMPoly
    mjd::Int
    sec::typeof(1u"s")
    models::_table_type(DifxIMModel, 2)
end
@batteries DifxIMPoly

"A scan of a `.im` file; sources by name, at most one of `delta_lm` and `delta_xyz`."
Base.@kwdef struct DifxIMScan
    pointing_src::String
    phase_centre_srcs::Vector{String}
    delta_lm::Union{Nothing,typeof(1.0u"rad")}
    delta_xyz::Union{Nothing,typeof(1.0u"m")}
    polys::_table_type(DifxIMPoly)
end
@batteries DifxIMScan

"Contents of a DiFX `.im` file, `load(DifxIM, path)`; row `i+1` of `scans` is the file's scan `i`."
Base.@kwdef struct DifxIM
    calc_server::String
    calc_program::String
    calc_version::Int
    start::DateTime
    poly_order::Int
    interval::typeof(1u"s")
    aberration_corr::String
    telescopes::Vector{String}
    scans::_table_type(DifxIMScan)
end
@batteries DifxIM

function load(::Type{DifxIM}, path)
    r = DifxLines(path)
    calc_server = _take!(r, "CALC SERVER")
    calc_program = _take!(r, "CALC PROGRAM")
    calc_version = _take!(r, "CALC VERSION", Int)
    start = _take_start!(r)
    poly_order = _count!(r, "POLYNOMIAL ORDER")
    interval = _take!(r, "INTERVAL (SECS)", typeof(1u"s"))
    aberration_corr = _take!(r, "ABERRATION CORR")
    telescopes = [_take!(r, "TELESCOPE $i NAME") for i in 0:_count!(r, "NUM TELESCOPES")-1]

    scans = StructArray(map(0:_count!(r, "NUM SCANS")-1) do s
        pointing_src = _take!(r, "SCAN $s POINTING SRC")
        phase_centre_srcs = [_take!(r, "SCAN $s PHS CTR $j SRC") for j in 0:_count!(r, "SCAN $s NUM PHS CTRS")-1]
        npoly = _count!(r, "SCAN $s NUM POLY")
        delta_lm = _take_optional!(r, "SCAN $s DELTA LM (rad)", typeof(1.0u"rad"))
        delta_xyz = _take_optional!(r, "SCAN $s DELTA XYZ (m)", typeof(1.0u"m"))
        isnothing(delta_lm) || isnothing(delta_xyz) || _fail(r, r.pos - 1, "scan $s has both DELTA LM and DELTA XYZ")
        polys = StructArray(map(0:npoly-1) do p
            mjd = _take!(r, "SCAN $s POLY $p MJD", Int)
            sec = _take!(r, "SCAN $s POLY $p SEC", typeof(1u"s"))
            # sources outermost in the file: the column-major order of `models`
            models = StructArray([_take_im_model!(r, src, ant, poly_order + 1; lm = !isnothing(delta_lm), xyz = !isnothing(delta_xyz))
                                  for ant in 0:length(telescopes)-1, src in 0:length(phase_centre_srcs)])
            DifxIMPoly(; mjd, sec, models)
        end)
        DifxIMScan(; pointing_src, phase_centre_srcs, delta_lm, delta_xyz, polys)
    end)
    _finish!(r)

    DifxIM(; calc_server, calc_program, calc_version, start, poly_order, interval, aberration_corr, telescopes, scans)
end

# derivative rows follow exactly when the scan has the corresponding DELTA
function _take_im_model!(r::DifxLines, src::Integer, ant::Integer, ncoef::Integer; lm::Bool, xyz::Bool)
    k = "SRC $src ANT $ant"
    req(name) = _take!(r, "$k $name", Vector{Float64}; check=_length(ncoef))
    opt(name) = _take_optional!(r, "$k $name", Vector{Float64}; check=_length(ncoef))
    delay, dry, wet, az = req("DELAY (us)"), req("DRY (us)"), req("WET (us)"), req("AZ")
    el_corr, el_geom, par_angle = opt("EL CORR"), opt("EL GEOM"), opt("PAR ANGLE")
    sta_x = opt("STA X (m)")
    sta = isnothing(sta_x) ? nothing : (; x = sta_x, y = req("STA Y (m)"), z = req("STA Z (m)"))
    DifxIMModel(;
        delay, dry, wet, az, el_corr, el_geom, par_angle, sta,
        u = req("U (m)"),
        v = req("V (m)"),
        w = req("W (m)"),
        lm = lm ? DifxIMLMDerivatives(;
            ddelay_dl = req("dDELAYdL"), ddelay_dm = req("dDELAYdM"),
            d2delay_dldl = req("d2DELAYdLdL"), d2delay_dldm = req("d2DELAYdLdM"), d2delay_dmdm = req("d2DELAYdMdM"),
        ) : nothing,
        xyz = xyz ? DifxIMXYZDerivatives(;
            ddelay_dx = req("dDELAYdX"), ddelay_dy = req("dDELAYdY"), ddelay_dz = req("dDELAYdZ"),
            d2delay_dxdx = req("d2DELAYdXdX"), d2delay_dxdy = req("d2DELAYdXdY"), d2delay_dxdz = req("d2DELAYdXdZ"),
            d2delay_dydy = req("d2DELAYdYdY"), d2delay_dydz = req("d2DELAYdYdZ"), d2delay_dzdz = req("d2DELAYdZdZ"),
        ) : nothing,
    )
end
