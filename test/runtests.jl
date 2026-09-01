using TestItems
using TestItemRunner

# Testitems tagged `:external_data` read a data file, so they need the test-data clone below. A
# single one, "FITS IDI large", also carries `:local_bigdata`: it reads a file too large to publish
# at all, and skips itself unless that file happens to be on this machine. Set
# VLBIFILES_NO_DATA to run the rest alone — the pure unit testitems, which touch no file, no clone
# and no network.
@run_package_tests filter=ti -> !haskey(ENV, "VLBIFILES_NO_DATA") || :external_data ∉ ti.tags


# Every data file the tests read lives in the companion repository
# https://github.com/aplavin/VLBIFiles.jl-testdata — the package's own fixtures under `pkg-data/`,
# the large real-correlator files under `astrogeo/`, `vlba-difx/`, `jive/`, `vsop/` and `misc/`.
# It is cloned into `test/VLBIFiles.jl-testdata/` the first time a testitem needs it and never
# touched again: an existing directory is used exactly as it is, with no fetch, no update and no
# network access at all. The clone tracks `main` (append-mostly repository, same owner), so a
# checkout moves forward only when you `git pull` in it. With neither a checkout nor network the
# testitems gated on `isfile` skip themselves, as they always did; the ones reading the package's
# own fixtures have nothing to test against and fail.
@testmodule TestData begin
    export testdata

    const ROOT = let
        dir = joinpath(@__DIR__, "VLBIFiles.jl-testdata")
        if !isdir(dir)
            @info "Cloning the VLBIFiles.jl test-data repository" dir
            success(`git clone --depth 1 https://github.com/aplavin/VLBIFiles.jl-testdata $dir`) ||
                @warn "Could not clone the test-data repository — tests that need data files will skip" dir
        end
        dir
    end

    "Path of a file in the test-data repository, e.g. `testdata(\"pkg-data/vis.fits\")`."
    testdata(parts...) = joinpath(ROOT, parts...)
end

@testitem "testdata root" tags=[:external_data] setup=[TestData] begin
    @test testdata() == TestData.ROOT
    @test testdata("pkg-data/vis.fits") == joinpath(TestData.ROOT, "pkg-data", "vis.fits")
    @test isdir(TestData.ROOT) == isfile(testdata("pkg-data/vis.fits"))   # all files or none
end

@testitem "uvw_wavelengths" begin
    using Unitful
    # FITS-IDI seconds form: uvw[s] * freq[Hz] = wavelengths
    @test VLBI.uvw_wavelengths(1.5e-6u"s", 8.4e9u"Hz") ≈ 12600.0
    # Length form
    @test VLBI.uvw_wavelengths(450.0u"m", 8.4u"GHz") ≈ Float64(450.0) * 8.4e9 / 299792458 atol=1e-6
    # Both forms agree on the same physical baseline
    uu_s = 1.5e-6u"s"
    uu_m = uu_s * u"c" |> u"m"
    @test VLBI.uvw_wavelengths(uu_s, 8.4u"GHz") ≈ VLBI.uvw_wavelengths(uu_m, 8.4u"GHz")
    # Float32 bit-exactness: must equal the old inline form `uvw / (c / freq)`
    # for any baseline+freq combination (used in real FITS-IDI processing)
    for uvw_m in (1.0f3u"m", 1.234567f4u"m", 2.2424022f6u"m"), freq in (4.84474f9u"Hz", 8.4f9u"Hz")
        old = ustrip(Unitful.NoUnits, uvw_m / (u"c" / freq))
        @test VLBI.uvw_wavelengths(uvw_m, freq) === old
    end
    # Unit safety: bare numbers should be rejected
    @test_throws MethodError VLBI.uvw_wavelengths(1.5, 8.4u"GHz")
    @test_throws MethodError VLBI.uvw_wavelengths(1.5u"s", 8.4)
end

@testitem "uvw_keys" begin
    @test VLBIFiles.uvw_keys((:UU,:VV,:WW,:DATE)) == (:UU,:VV,:WW)
    @test VLBIFiles.uvw_keys((Symbol("UU---SIN"),Symbol("VV---SIN"),Symbol("WW---SIN"))) ==
          (Symbol("UU---SIN"),Symbol("VV---SIN"),Symbol("WW---SIN"))
    @test VLBIFiles.uvw_keys((Symbol("UU-L"),Symbol("VV-L"),Symbol("WW-L"),:DATE)) ==
          (Symbol("UU-L"),Symbol("VV-L"),Symbol("WW-L"))
    @test VLBIFiles.uvw_keys((Symbol("UU---SIN"),Symbol("VV--SIN"),Symbol("WW-SIN"))) ==
          (Symbol("UU---SIN"),Symbol("VV--SIN"),Symbol("WW-SIN"))           # differing dash counts, same tag
    @test_throws Exception VLBIFiles.uvw_keys((:DATE,:TIME))                  # no UVW columns
    @test_throws Exception VLBIFiles.uvw_keys((Symbol("UU-L"),:VV,:WW))       # tags don't match
end

@testitem "generic loading" tags=[:external_data] setup=[TestData] begin
    @test VLBI.guess_type(testdata("pkg-data/map.fits")) == VLBI.FitsImage
    @test VLBI.guess_type(testdata("pkg-data/vis.fits")) == VLBI.UVData
    @test VLBI.guess_type(testdata("pkg-data/vis_multichan.vis")) == VLBI.UVData
    @test VLBI.guess_type(testdata("pkg-data/difmap_model.mod")) == MultiComponentModel
    @test VLBI.guess_type(testdata("pkg-data/difmap_model_empty.mod")) == MultiComponentModel
    @test VLBI.guess_type(testdata("pkg-data/alist_v6.fsumm")) == VLBI.Alist
end

@testitem "img don't read data" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    img = VLBI.load(testdata("pkg-data/map.fits"), read_data=false)
    @test_throws "not loaded" KeyedArray(img)

    @test VLBI.pixel_size(img) ≈ 0.2u"mas"  rtol=1e-5
    @test VLBI.pixel_steps(img) ≈ [-0.2u"mas", 0.2u"mas"]  rtol=1e-5
    @test VLBI.pixel_area(img) ≈ 0.04u"mas^2"  rtol=1e-5
    @test frequency(img) ≈ 4.344u"GHz"

    bm = beam(img)
    @test VLBI.load(Beam, testdata("pkg-data/map.fits")) === bm
    @test effective_area(bm) ≈ 6.5519451u"mas^2"  rtol=1e-5
    @test fwhm_max(bm) ≈ 4.02887356u"mas"  rtol=1e-5
    @test fwhm_min(bm) ≈ 1.43523228u"mas"  rtol=1e-5
    @test position_angle(bm) ≈ -0.046499863  rtol=1e-5
    @test intensity(ModelComponent(bm))(SVector(0.5u"mas", 0u"mas")) ≈ 0.714721  rtol=1e-5
end
    
@testitem "img read data" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys
    using SkyCoords

    img = VLBI.load(testdata("pkg-data/map.fits"), read_data=true)
    @test img.data == VLBI.load(VLBI.FitsImage, testdata("pkg-data/map.fits")).data
    KA = KeyedArray(img)
    @test KA == VLBI.load(KeyedArray, testdata("pkg-data/map.fits"))
    @test size(KA) == (512, 512)
    @test mean(KA) ≈ 2.4069064f-5
    @test maximum(KA) ≈ 0.021357307f0
    @test KA[123, 456] ≈ -7.372097f-5
    @test axiskeys(KA, :ra)  .|> ustrip ≈ 51:-0.2:-51.2  atol=1e-3
    @test axiskeys(KA, :dec) .|> ustrip ≈ -51.2:0.2:51   atol=1e-3
    @test axiskeys(KA, :ra) isa AbstractRange
    @test axiskeys(KA, :dec) isa AbstractRange
    
    @test ICRSCoords(img) ≈ ICRSCoords(0.0775|>deg2rad, 2.80333333333|>deg2rad)
end

@testitem "img save" begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using AxisKeys

    tmpf = tempname()
    
    img = KeyedArray(rand(512, 256), ra=range(-10, 10, length=512)u"mas", dec=range(-20, 20, length=256)u"mas")
    @test_throws Exception VLBI.save(tmpf, img)

    img = KeyedArray(rand(512, 256), ra=range(-10, 10, length=512)u"mas", dec=range(-20, 20, length=256)u"mas")*u"Jy"
    VLBI.save(tmpf, img; freq=123)

    img_r = VLBI.load(tmpf).data
    @test axiskeys(img_r, 1) ≈ axiskeys(img, 1)
    @test axiskeys(img_r, 2) ≈ axiskeys(img, 2)
    @test AxisKeys.keyless_unname(img_r) ≈ AxisKeys.keyless_unname(ustrip.(u"Jy", img))
    @test_broken VLBI.frequency(VLBI.load(tmpf)) == 123

    img = KeyedArray(rand(512, 256), ra=range(-5, 10, length=512)u"mas", dec=range(-7, 1, length=256)u"mas")*u"Jy"
    VLBI.save(tmpf, img)

    img_r = VLBI.load(tmpf).data
    @test axiskeys(img_r, 1) ≈ axiskeys(img, 1)
    @test axiskeys(img_r, 2) ≈ axiskeys(img, 2)
    @test AxisKeys.keyless_unname(img_r) ≈ AxisKeys.keyless_unname(ustrip.(u"Jy", img))
end

@testitem "img read clean" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    mod = VLBI.load(MultiComponentModel, testdata("pkg-data/map.fits"))
    @test length(components(mod)) == 361
    @test sum(flux, components(mod)) ≈ 0.038659f0u"Jy"
    @test mean(first ∘ coords, components(mod)) ≈ -0.913573508654587u"mas"
    @test mean(last ∘ coords, components(mod)) ≈ 8.145706523588233u"mas"

    @test VLBI.load(MultiComponentModel, VLBI.load(testdata("pkg-data/map.fits"))) == mod
end

@testitem "img read two CC tables" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    img = VLBI.load(KeyedArray, testdata("pkg-data/J0743-5619_S_2011_08_13_dew_map.fits"))
    @test size(img) == (512, 512)
    @test axiskeys(img, 1) ≈ (255.0:-1.0:-256.0)u"mas"  rtol=1e-5

    mod = VLBI.load(MultiComponentModel, testdata("pkg-data/J0743-5619_S_2011_08_13_dew_map.fits"))
    @test length(components(mod)) == 25  # reads last AIPS CC table (highest EXTVER)
end

@testitem "img stacked" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    img = VLBI.load(testdata("pkg-data/map_stacked.fits"), read_data=true)
    KA = KeyedArray(img)
    @test size(KA) == (512, 512)
    @test maximum(KA) ≈ 0.5073718945185344
    @test KA[123, 456] ≈ -1.0848011697817128e-5
    @test axiskeys(KA, :ra)  .|> ustrip ≈ 25.5:-0.1:-25.6  atol=1e-3
    bm = beam(img)
    @test fwhm_min(bm) == fwhm_max(bm)

    @test_broken mod = VLBI.load(MultiComponentModel, testdata("pkg-data/map_stacked.fits"))
end

@testitem "img clean/residual/combined" tags=[:external_data] setup=[TestData] begin
    using RectiGrids, AxisKeysExtra, Interpolations
    using Unitful, UnitfulAngles, UnitfulAstro
    using StaticArrays

    img = VLBI.load(testdata("pkg-data/map.fits"))
    nativebeam = Beam(img)
    newbeam = Beam(CircularGaussian, σ = 5u"mas")
    @test with_axiskeys(grid)(img) |> size == (512, 512)
    
    @test VLBI.image_stored(KeyedArray, img) === img.data
    @test VLBI.image_stored(KeyedArray, img)(0, 0) ≈ 0.021357307f0

    @test VLBI.image_clean(img; beam=nativebeam)(SVector(0,0)) ≈ 0.021302195437816945
    @test VLBI.image_clean(img; beam=nativebeam)(SVector(3,0)u"mas") ≈ 0.0003380008663429093
    @test VLBI.image_clean(img; beam=newbeam)(SVector(3,0)u"mas") ≈ 0.02823164807298988
    xy = rand(SVector{2,Float64})u"mas"
    @test VLBI.image_clean(img)(xy) == VLBI.image_clean(img; beam=nativebeam)(xy)

    @test VLBI.image_clean_with_residual(img)(xy) == VLBI.image_clean_with_residual(img; beam=nativebeam)(xy)
    @test VLBI.image_clean_with_residual(KeyedArray, img) == VLBI.image_clean(KeyedArray, img) + VLBI.image_residual(KeyedArray, img)
    @test VLBI.image_clean_with_residual(KeyedArray, img; beam=newbeam) == VLBI.image_clean(KeyedArray, img; beam=newbeam) + VLBI.image_residual(KeyedArray, img)

    xy = with_axiskeys(grid)(SVector, img) |> rand
    @testset "lazy-mat" for (lazy, materialized) in Any[
        (VLBI.image_stored(img), VLBI.image_stored(KeyedArray, img)),
        (VLBI.image_clean(img), VLBI.image_clean(KeyedArray, img)),
        (VLBI.image_clean(img; beam=newbeam), VLBI.image_clean(KeyedArray, img; beam=newbeam)),
        (VLBI.image_residual(img), VLBI.image_residual(KeyedArray, img)),
        (VLBI.image_clean_with_residual(img), VLBI.image_clean_with_residual(KeyedArray, img)),
        (VLBI.image_clean_with_residual(img; beam=newbeam), VLBI.image_clean_with_residual(KeyedArray, img; beam=newbeam)),
    ]
        @test lazy(SVector(0, 0)) > 0
        @test lazy(SVector(0, 0)) ≈ materialized(0, 0)
        @test lazy(xy) ≈ materialized(xy...)
    end
end

@testitem "img nonstandard header names" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    img = VLBI.load(testdata("pkg-data/sampling_mean.fits"), read_data=true)
    KA = KeyedArray(img)
    @test size(KA) == (256, 256)
    @test maximum(KA) ≈ 0.0022970616631588308
    @test KA[123, 222] ≈ 1.0227093348779382e-6
    @test axiskeys(KA, :ra)  .|> ustrip ≈ -0.3984375:0.003125:0.3984375  atol=1e-3
    @test_throws "key \"BMAJ\" not found" beam(img)
end

@testitem "img strange units" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    p = testdata("pkg-data/M87_EHT_2018_3644_b3.fits")
    if !isfile(p)
        @warn "test file not found, skipping" p
    else
        img = VLBI.load(p)
        KA = KeyedArray(img)
        @test size(KA) == (128, 128)
        @test maximum(KA) ≈ 7.676266878722255
        @test KA[23, 22] ≈ 0.01466615223632145
        @test axiskeys(KA, :ra)  .|> ustrip ≈ 0.07441406249999923:-0.001171874999999988:-0.07441406249999925
        @test_throws "key \"BMAJ\" not found" beam(img)
    end
end

@testitem "uvf simple" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using DataManipulation
    using Tables

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis.fits"))
    @test uv.header.object == "J1033+6051"
    @test Date(uv.header) === Date(2010, 12, 24)
    @test uv.header.stokes == [:RR, :LL, :RL, :LR]
    @test frequency(uv.header) ≈ 15.33u"GHz" rtol=1e-2
    @test length(uv.freq_windows) == 8
    @test length(uv.ant_arrays) == 1
    antarr = only(uv.ant_arrays)
    @test antarr.name == "VLBA"
    @test map(a -> a.name, antarr.antennas) |> collect == [:BR, :FD, :HN, :KP, :LA, :MK, :NL, :OV, :PT, :SC]

    @test frequency(uv.freq_windows[1]) == 1.5329522f10u"Hz"
    @test frequency(uv.freq_windows[1], VLBIFiles.Interval) == VLBIFiles.Interval(1.5325522f10u"Hz", 1.5333521f10u"Hz")
    @test VLBIFiles.frequencies(uv.freq_windows[1]) == (1.5329521664e10:8.0e6:1.5329521664e10)u"Hz"

    tbl_raw = uvtable(uv)
    @test length(tbl_raw) == 160560
    @test issetequal(sort(tbl_raw; by=r -> r.freq_spec), tbl_raw)
    tbl = filter(r -> r.stokes ∈ (:RR, :LL), tbl_raw)
    @test length(tbl) == 80280
    @test isconcretetype(eltype(tbl))
    @test tbl[12345] == (
        datetime = DateTime("2010-12-24T08:06:25"),
        stokes = :RR,
        freq_spec = VLBI.FrequencyWindow(1, 6, 1.5369459f10u"Hz", 8.0f6u"Hz", 1, 1, 1.0f0),
        spec = VLBI.VisSpec(VLBI.Baseline((:FD, :PT)), UV([4.28155f6, -2.8311578f7])),
        value = (0.48758677f0 - 0.09014242f0im) ±ᵤ 0.040410895f0
    )
    @test VLBI.antenna_names(tbl[12345]) == (:FD, :PT)
    @test VLBI.Baseline(tbl[12345]) == VLBI.Baseline((:FD, :PT))
    @test UV(tbl[12345]) == UV(4.28155f6, -2.8311578f7)
    @test VLBI.visibility(tbl[12345]) == (0.48758677f0 - 0.09014242f0im) ±ᵤ 0.040410895f0
end

@testitem "uvf antenna polarization" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using DataManipulation

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis.fits"))
    antarr = only(uv.ant_arrays)
    @test antarr[2].name == :FD
    @test antarr[2].poltypes == (:R, :L)

    tbl = uvtable(uv)
    @test antenna_names(tbl[1]) == (:FD, :HN)
    @test tbl[1].stokes == :RR
    @test tbl[1].value ≈ (0.54561967f0 - 0.03217088f0im) ±ᵤ 0.03644394f0

    uv_upd = @set only(uv.ant_arrays)[2].poltypes = (:X, :Y)
    tbl = uvtable(uv_upd)
    @test antenna_names(tbl[1]) == (:FD, :HN)
    @test tbl[1].stokes == :XR
    @test tbl[1].value ≈ (0.54561967f0 - 0.03217088f0im) ±ᵤ 0.03644394f0

    # AIPS Memo 117 §4.1: POLAA/POLAB stored in degrees, exposed as Antenna.feed_offsets in radians.
    # vis.fits has all-zero POLAA/POLAB, so feed_offsets are all (0.0, 0.0) — finite, not NaN.
    @test antarr[2].feed_offsets == (0.0, 0.0)
    @test all(a -> a.feed_offsets == (0.0, 0.0), values(antarr.antennas))
end

@testitem "FITS-IDI ANTENNA HDU per-antenna polarization" tags=[:external_data] setup=[TestData] begin
    # UVFITS keeps the feeds in its AN table, FITS-IDI in a separate ANTENNA HDU that `AntArray`
    # merges into ARRAY_GEOMETRY row by row (src/uvdata.jl). A VLBA file: POLTYA="R"/POLTYB="L"
    # with POLAA=POLAB=0 for every one of the 10 antennas, per AIPS Memo 114 §3.1.
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits"))
    ants = only(uv.ant_arrays).antennas
    @test length(ants) == 10
    @test all(a -> a.poltypes == (:R, :L), ants)
    @test all(a -> a.feed_offsets == (0.0, 0.0), ants)

    # the same HDU with linear feeds: all 14 WSRT dishes are X/Y, again with zero feed offsets
    uvw = VLBI.load(VLBI.UVData, testdata("jive/ep075f_WSRT.IDI1"))
    antsw = only(uvw.ant_arrays).antennas
    @test length(antsw) == 14
    @test all(a -> a.poltypes == (:X, :Y), antsw)
    @test all(a -> a.feed_offsets == (0.0, 0.0), antsw)
end

@testitem "uvf antenna feed_offsets defaults" begin
    # Direct unit test: building Antenna from a NamedTuple lacking POLAA falls back to NaN
    using StaticArrays
    using VLBIFiles: Antenna
    row = (
        ANNAME = "X1",
        STABXYZ = SVector(1.0, 2.0, 3.0),
        MNTSTA = 0,
        POLTYA = "R", POLTYB = "L",
        # No POLAA / POLAB here
    )
    a = Antenna(row)
    @test a.poltypes == (:R, :L)
    @test all(isnan, a.feed_offsets)

    # When POLAA/POLAB are present, conversion from degrees to radians is exact
    row_with = (
        ANNAME = "X2",
        STABXYZ = SVector(1.0, 2.0, 3.0),
        MNTSTA = 0,
        POLTYA = "R", POLTYB = "L",
        POLAA = 45.0, POLAB = 135.0,
    )
    a2 = Antenna(row_with)
    @test a2.feed_offsets == (deg2rad(45.0), deg2rad(135.0))
end

@testitem "closures calculations" tags=[:external_data] setup=[TestData] begin
    # using VLBIDataExtra: read_uvtbl, closures_a_single, closures_a_all, closures_p_single, closures_p_all
    # import VLBIDataExtra: VLBIData
    using DataManipulation
    using VLBIFiles.Uncertain

    file = testdata("pkg-data/vis.fits")
    uvtbl_raw = VLBI.load(file) |> uvtable
    uvtbl = filter(r -> r.stokes ∈ (:RR, :LL), uvtbl_raw)

    # compute closures from data:
    gr = @p uvtbl group_vg((;_.freq_spec, _.stokes, _.datetime)) first
    @test length(gr) == 10

    cla_gr = VLBI.VLBIData.closures_scan(ClosureAmpSpec, gr)
    @test length(cla_gr) == 15
    @test cla_gr[7][[:stokes, :value,]] == (
        stokes = :RR,
        value = (0.7357933f0 + 0.08911123f0im) ±ᵤ 0.15352207f0,
    )

    clp_gr = VLBI.VLBIData.closures_scan(ClosurePhaseSpec, gr)
    @test length(clp_gr) == 10
    @test clp_gr[7][[:stokes, :value,]] == (
        stokes = :RR,
        value = (0.1127984f0 - 0.023669038f0im) ±ᵤ 0.021634521f0,
    )

    cla_all = VLBI.VLBIData.closures_all(ClosureAmpSpec, uvtbl)
    @test length(cla_all) == 507852
    @test isconcretetype(eltype(cla_all))
    nt = NamedTuple{fieldnames(eltype(cla_gr))}
    @test (@p cla_all group_vg((;_.freq_spec, _.stokes, _.datetime)) first map(nt)) == collect(cla_gr)

    clp_all = VLBI.VLBIData.closures_all(ClosurePhaseSpec, uvtbl)
    @test length(clp_all) == 146772
    @test isconcretetype(eltype(clp_all))
    nt = NamedTuple{fieldnames(eltype(clp_gr))}
    @test (@p clp_all group_vg((;_.freq_spec, _.stokes, _.datetime)) first map(nt)) == collect(clp_gr)
end


@testitem "uvf average by frequency" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using VLBIFiles.Uncertain
    using Statistics
    using DataManipulation

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis.fits"))
    tbl = filter(r -> r.stokes ∈ (:RR, :LL), uvtable(uv))

    avg = VLBI.average_data(VLBI.ByFrequency(), tbl)
    @test length(avg) < length(tbl)
    @test isconcretetype(eltype(avg))

    # all rows get the same merged freq_spec
    @test allequal(avg.freq_spec)
    fs = avg.freq_spec[1]
    @test fs isa VLBI.FrequencyWindow
    @test fs.freq ≈ mean(VLBIFiles.frequencies(uv.freq_windows))   # band center over all channels
    @test fs.width ≈ sum(fw -> fw.width, uv.freq_windows)

    # most baselines×times have all 8 freq windows
    @test maximum(avg.count) == 8

    # stokes preserved
    @test Set(avg.stokes) == Set([:RR, :LL])
end

@testitem "uvf multichannel" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using Tables

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis_multichan.vis"))
    @test length(uv.freq_windows) == 8
    @test VLBIFiles.frequencies(uv.freq_windows[1]) == (4.600990208e9:500000.0:4.608490208e9)u"Hz"
    df = uvtable(uv)
    target = (
        datetime = DateTime("1996-06-05T19:16:45.001"),
        stokes = :LL,
        freq_spec = VLBI.FrequencyWindow(1, 3, 4.84099f9u"Hz", 8.0f6u"Hz", 16, 1, 1.0f0),
        spec = VLBI.VisSpec(VLBI.Baseline((:HN, :LA)), UV([3.623793f7, 1.2842684f7])),
        value = (-0.21484283f0 - 0.35979474f0im) ±ᵤ (1/√3.0233376f0)
    )
    res = filter(r -> VLBI.Baseline(r) == VLBI.Baseline((:HN, :LA)) && r.datetime == target.datetime && r.freq_spec == target.freq_spec && r.stokes == target.stokes, df)[1]
    @test res == target
    @test map(typeof, res) == map(typeof, target)
end

@testitem "uvf EHT 1" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using Tables
    using SkyCoords

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/hops_3600_OJ287_LO+HI.medcal_dcal_full.uvfits"))
    @test length(uv.freq_windows) == 2
    df = uvtable(uv)
    target = (
        datetime = Dates.DateTime("2017-04-10T00:58:45.005"), 
        stokes = :RR, 
        freq_spec = VLBI.FrequencyWindow(1, 1, 2.270707f11u"Hz", 1.856f9u"Hz", 1, 1, 1.0f0),
        spec = VLBI.VisSpec(VLBI.Baseline((:AP, :AZ)), UV([2.9648207f9, -4.4939464f9])), 
        value = (0.5662228f0 + 0.014944182f0im) ±ᵤ (1/√117.818825f0)
    )
    res = filter(r -> VLBI.Baseline(r) == VLBI.Baseline((:AP, :AZ)) && r.datetime == target.datetime && r.freq_spec == target.freq_spec && r.stokes == target.stokes, df)[1]
    @test res == target
    @test map(typeof, res) == map(typeof, target)

    @test ICRSCoords(uv) ≈ ICRSCoords(133.703645547231|>deg2rad, 20.10851132763757|>deg2rad)
end

@testitem "uvf EHT 2" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using Tables
    using SkyCoords

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/SR1_3C279_2017_101_hi_hops_netcal_StokesI.uvfits"))
    @test length(uv.freq_windows) == 1
    df = uvtable(uv)
    target = (
        datetime = Dates.DateTime("2017-04-11T02:14:55"), 
        stokes = :RR, 
        freq_spec = VLBI.FrequencyWindow(1, 1, 2.290707f11u"Hz", 1.856f9u"Hz", 1, 1, 1.0f0),
        spec = VLBI.VisSpec(VLBI.Baseline((:AA, :AP)), UV([684342.9f0, -1.8617382f6])), 
        value = (-1.1796279f0 - 7.8919725f0im) ±ᵤ (1/√40441.19f0)
    )
    res = filter(r -> VLBI.Baseline(r) == VLBI.Baseline((:AA, :AP)) && r.datetime == target.datetime && r.freq_spec == target.freq_spec && r.stokes == target.stokes, df)[1]
    @test res == target
    @test map(typeof, res) == map(typeof, target)

    @test ICRSCoords(uv) ≈ ICRSCoords(194.0465273618698|>deg2rad, -5.789312447441949|>deg2rad)
end

@testitem "uvf EHT 3" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using Statistics
    using StaticArrays
    using Tables
    using SkyCoords

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/datafile_01-01_230GHz.uvfits"))
    @test length(uv.freq_windows) == 1
    df = uvtable(uv)
    @test VLBI.visibility(df[1]) ≈ -0.0061733737f0 + 0.052109245f0im

    @test ICRSCoords(uv) ≈ ICRSCoords(187.70595|>deg2rad, 12.39112|>deg2rad)
end

@testitem "uvtable fitsidi" tags=[:external_data] setup=[TestData] begin
    using AxisKeys, Logging
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits"))
    t = uvtable(uv)
    @test length(t) == 128000               # 1000 records × 32 channels × 4 stokes, all weights > 0
    @test isconcretetype(eltype(t))
    @test propertynames(t) ⊇ (:datetime, :stokes, :freq_spec, :spec, :value)
    wt = VLBIFiles.uvtable_wide(uv)
    @test wt.visibility[2](stokes=:RR, freq=axiskeys(wt.visibility[2],:freq)[1]) ≈ ComplexF32(-0.00033012778, -0.0009707548)

    # a catalogue of 6 sources but a single one in the data: the narrow table must stay silent
    @test length(VLBIFiles.sources(uv)) == 6
    @test allequal(wt.source)
    @test_logs min_level=Logging.Warn uvtable(uv)
    uvj = VLBI.load(VLBI.UVData, testdata("jive/n09q2_1_1-shortened.IDI1"))   # 3 catalogue entries, 1 in the data
    @test length(VLBIFiles.sources(uvj)) == 3
    @test allequal(VLBIFiles.uvtable_wide(uvj).source)
    @test_logs min_level=Logging.Warn uvtable(uvj)
end

@testitem "sources" tags=[:external_data] setup=[TestData] begin
    using SkyCoords, Dictionaries
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis.fits"))        # single-source UVFITS
    s = VLBIFiles.sources(uv)
    @test s isa Dictionary{Int}
    @test s[1].name == Symbol(uv.header.object)
    @test s[1].coords isa ICRSCoords
    uvi = VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits"))   # FITS-IDI, SOURCE HDU id column is `ID_NO.`
    si = VLBIFiles.sources(uvi)
    @test si isa Dictionary{Int} && length(si) ≥ 1
    @test first(si).coords isa ICRSCoords
end

@testitem "FITS IDI small" tags=[:external_data] setup=[TestData] begin
    using AxisKeys
    using VLBIFiles: FITSIO
    using Dates

    p = testdata("pkg-data/BL146_1.fits")

    uvf = VLBI.load(VLBI.UVData, p)
    @test VLBI.load(p) isa VLBI.UVData

    @test length(uvf.freq_windows) == 4

    raw = VLBIFiles.lazycolumntable(FITSIO.FITS(uvf.path)["UV_DATA"])
    @test length(raw.SOURCE) == 1000
    @test raw.SOURCE[1] == 1
    @test raw.SOURCE isa VLBIFiles.MmapColumn
    @test named_axiskeys(raw.FLUX[1]) == (COMPLEX = [:re, :im], STOKES = [:RR, :LL, :RL, :LR], FREQ = 8.40595875e9:1.0e6:8.41295875e9, BAND = 1.0:1.0:4.0, RA = StepRangeLen(0.0, 0.0, 1), DEC = StepRangeLen(0.0, 0.0, 1))
    @test named_axiskeys(raw.WEIGHT[1]) == (STOKES = [:RR, :LL, :RL, :LR], BAND = 1.0:1.0:4.0)

    fits = FITSIO.FITS(uvf)
    hdu = fits["UV_DATA"]
    @test VLBIFiles.axis_types(FITSIO.read_header(hdu)) == ["COMPLEX", "STOKES", "FREQ", "BAND", "RA", "DEC"]
    @test VLBIFiles.axis_dict(FITSIO.read_header(hdu), "COMPLEX") == Dict(
        "CDELT" => 1.0,
        "MAXIS" => 2,
        "CTYPE" => "COMPLEX",
        "CRVAL" => 1.0,
        "CRPIX" => 1.0)
    @test VLBIFiles.axis_vals(FITSIO.read_header(hdu), "STOKES") == -1.0:-1.0:-4.0

    @test uvf.header.date_obs == Date(2007, 8, 23)
end

@testitem "FITS IDI large" tags=[:external_data, :local_bigdata] begin
    using AxisKeys
    using VLBIFiles: FITSIO
    using Dates

    p = "/Users/aplavin/work/galactic_scatter/2005+403/data/archival/vlba/UG002/VLBA_UG002O_ug002o_BIN0_SRC0_0_180821T142741.idifits"
    if !isfile(p)
        @warn "FITS IDI large test file not found, skipping" p
    else
        uvf = VLBI.load(VLBI.UVData, p)
        @test VLBI.load(p) isa VLBI.UVData

        @test length(uvf.freq_windows) == 16

        raw = VLBIFiles.lazycolumntable(FITSIO.FITS(uvf.path)["UV_DATA"])
        @test length(raw.SOURCE) == 1455779
        @test raw.SOURCE[1234] == 2
        @test raw.SOURCE isa VLBIFiles.MmapColumn
        @test named_axiskeys(raw.FLUX[1234]) == (COMPLEX = [:re, :im], STOKES = [:RR], FREQ = 2.220125e9:500000.0:2.251625e9, BAND = 1.0:1.0:16.0, RA = StepRangeLen(0.0, 0.0, 1), DEC = StepRangeLen(0.0, 0.0, 1))
        @test named_axiskeys(raw.WEIGHT[1234]) == (STOKES = [:RR], BAND = 1.0:1.0:16.0)

        fits = FITSIO.FITS(uvf)
        hdu = fits["UV_DATA"]
        @test VLBIFiles.axis_types(FITSIO.read_header(hdu)) == ["COMPLEX", "STOKES", "FREQ", "BAND", "RA", "DEC"]
        @test VLBIFiles.axis_dict(FITSIO.read_header(hdu), "COMPLEX") == Dict(
            "CDELT" => 1.0,
            "MAXIS" => 2,
            "CTYPE" => "COMPLEX",
            "CRVAL" => 1.0,
            "CRPIX" => 1.0)
        @test VLBIFiles.axis_vals(FITSIO.read_header(hdu), "STOKES") == -1.0:-1.0:-1.0

        @test uvf.header.date_obs == Date(2018, 8, 10)
    end
end

@testitem "FITS IDI single-Stokes 16 bands (leotest)" tags=[:external_data] setup=[TestData] begin
    using AxisKeys
    using VLBIFiles: FITSIO
    using Dates

    # What "FITS IDI large" pins on a file too big to publish, pinned here on one that is published:
    # a single Stokes and 16 bands, so a length-1 STOKES axis and the multi-band FLUX/WEIGHT shapes.
    p = testdata("astrogeo/leotest+1.5us.fits")

    uvf = VLBI.load(VLBI.UVData, p)
    @test VLBI.load(p) isa VLBI.UVData

    @test length(uvf.freq_windows) == 16

    raw = VLBIFiles.lazycolumntable(FITSIO.FITS(uvf.path)["UV_DATA"])
    @test length(raw.SOURCE) == 243
    @test raw.SOURCE[100] == 1
    @test raw.SOURCE isa VLBIFiles.MmapColumn
    @test named_axiskeys(raw.FLUX[100]) == (COMPLEX = [:re, :im], STOKES = [:RR], FREQ = 2.22599e9:250000.0:2.23374e9, BAND = 1.0:1.0:16.0, RA = StepRangeLen(0.0, 0.0, 1), DEC = StepRangeLen(0.0, 0.0, 1))
    @test named_axiskeys(raw.WEIGHT[100]) == (STOKES = [:RR], BAND = 1.0:1.0:16.0)

    fits = FITSIO.FITS(uvf)
    hdu = fits["UV_DATA"]
    @test VLBIFiles.axis_types(FITSIO.read_header(hdu)) == ["COMPLEX", "STOKES", "FREQ", "BAND", "RA", "DEC"]
    @test VLBIFiles.axis_dict(FITSIO.read_header(hdu), "COMPLEX") == Dict(
        "CDELT" => 1.0,
        "MAXIS" => 2,
        "CTYPE" => "COMPLEX",
        "CRVAL" => 1.0,
        "CRPIX" => 1.0)
    @test VLBIFiles.axis_vals(FITSIO.read_header(hdu), "STOKES") == -1.0:-1.0:-1.0

    @test uvf.header.date_obs == Date(2011, 5, 10)
end

@testitem "fitsidi Obit MeerKAT (non-standard axes/antennas)" tags=[:external_data] setup=[TestData] begin
    # Obit-written FITS-IDI (MeerKAT L-band polcal) that deviates from AIPS Memo 114 in four ways:
    #   1. a stray degenerate axis (CTYPE7=' ') beyond the declared MAXIS=6
    #   2. the BAND axis written under the legacy name 'IF'
    #   3. NO_CHAN=1 (data averaged to one channel/band) while the FREQUENCY table keeps the
    #      pre-averaging CH_WIDTH, so total_bw/ch_width=119 disagrees with the data matrix
    #   4. ARRAY_GEOMETRY.NOSTA=0 for every antenna; the real numbering (1..64) is in ANTENNA.ANTENNA_NO
    using AxisKeys
    using VLBIFiles: FITSIO
    using Dictionaries
    using StaticArrays
    using Unitful

    p = testdata("pkg-data/GOALS_GroupS2_Ref59_Cals_Avg.idi")
    if !isfile(p)
        @warn "MeerKAT Obit FITS-IDI fixture not found, skipping" p
    else
        uv = VLBI.load(VLBI.UVData, p)
        @test uv.header.stokes == [:XX, :YY, :XY, :YX]     # linear feeds

        # (3) eight bands, each a single averaged channel
        @test length(uv.freq_windows) == 8
        @test all(fw -> fw.nchan == 1, uv.freq_windows)
        @test VLBIFiles.frequencies(uv.freq_windows) ≈ (935.623046875e6 .+ (0:7) .* 99.47656e6) .* u"Hz" rtol=1e-4

        # (4) all 64 antennas recovered, keyed by the true ANTENNA_NO (1..64), names m000..m063
        arr = only(uv.ant_arrays)
        @test length(arr.antennas) == 64
        @test sort(collect(keys(arr.antennas))) == 1:64
        @test arr.antennas[1].name == :m000
        @test arr.antennas[64].name == :m063

        # (1)+(2) axis parsing: stray CTYPE7 dropped, legacy IF normalized to BAND
        fits = FITSIO.FITS(uv)
        hdu = fits["UV_DATA"]
        @test VLBIFiles.axis_types(FITSIO.read_header(hdu)) == ["COMPLEX", "STOKES", "FREQ", "IF", "RA", "DEC"]
        raw = VLBIFiles.lazycolumntable(hdu)
        @test named_axiskeys(raw.FLUX[1]).STOKES == [:XX, :YY, :XY, :YX]
        @test haskey(named_axiskeys(raw.FLUX[1]), :BAND)      # normalized from 'IF'
        @test length(named_axiskeys(raw.FLUX[1]).BAND) == 8

        # full pipeline: wide table -> per-baseline 2x2 coherency, 8 channels
        wt = VLBIFiles.uvtable_wide(uv)
        @test size(wt.visibility[1]) == (4, 8)               # (stokes, freq)
        V = VLBIFiles.coherencymatrices(wt.visibility)
        @test eltype(V) <: AbstractVector{<:StaticArrays.SMatrix{2,2}}
        @test length(V[1]) == 8                              # 8 channels of 2x2
    end
end

@testitem "mmap column read" tags=[:external_data] setup=[TestData] begin
    using VLBIFiles: FITSIO, FITSIO.Libcfitsio, MmapColumn, MmapTableContext
    using AxisKeys

    p = testdata("pkg-data/BL146_1.fits")

    fits = FITSIO.FITS(p)
    hdu = fits["UV_DATA"]
    tbl = VLBIFiles.lazycolumntable(hdu)

    # All scalar numeric columns should be MmapColumn
    @test tbl.SOURCE isa MmapColumn{Int32}
    @test tbl.BASELINE isa MmapColumn{Int32}
    @test tbl.DATE isa MmapColumn{Float64}
    @test tbl[Symbol("UU-L")] isa MmapColumn{Float32}
    @test tbl.INTTIM isa MmapColumn{Float32}

    # Array columns should also be MmapColumn
    # (FLUX and WEIGHT are wrapped in MappedArray by lazycolumntable)
    @test tbl.GATEID isa MmapColumn

    # Single element access
    @test tbl.SOURCE[1] == 1
    @test tbl.SOURCE[end] isa Int32
    @test tbl.BASELINE[1] isa Int32
    @test tbl.DATE[1] isa Float64

    # Collect scalar columns and verify against CFITSIO
    Libcfitsio.fits_movabs_hdu(hdu.fitsfile, hdu.ext)
    for colname in [:SOURCE, :BASELINE, :FREQID]
        mmap_vals = collect(tbl[colname])
        cfitsio_vals = Vector{Int32}(undef, length(tbl[colname]))
        colnum = Libcfitsio.fits_get_colnum(hdu.fitsfile, String(colname))
        Libcfitsio.fits_read_col(hdu.fitsfile, colnum, 1, 1, cfitsio_vals)
        @test mmap_vals == cfitsio_vals
    end
    for colname in [Symbol("UU-L"), :INTTIM]
        mmap_vals = collect(tbl[colname])
        cfitsio_vals = Vector{Float32}(undef, length(tbl[colname]))
        colnum = Libcfitsio.fits_get_colnum(hdu.fitsfile, String(colname))
        Libcfitsio.fits_read_col(hdu.fitsfile, colnum, 1, 1, cfitsio_vals)
        @test mmap_vals == cfitsio_vals
    end
    for colname in [:DATE, :TIME]
        mmap_vals = collect(tbl[colname])
        cfitsio_vals = Vector{Float64}(undef, length(tbl[colname]))
        colnum = Libcfitsio.fits_get_colnum(hdu.fitsfile, String(colname))
        Libcfitsio.fits_read_col(hdu.fitsfile, colnum, 1, 1, cfitsio_vals)
        @test mmap_vals == cfitsio_vals
    end

    # FLUX and WEIGHT access (through MappedArray wrapper)
    flux_val = tbl.FLUX[1]
    @test flux_val isa AbstractArray{Float32}
    @test size(flux_val) == (2, 4, 8, 4, 1, 1)
    @test named_axiskeys(flux_val) == (COMPLEX = [:re, :im], STOKES = [:RR, :LL, :RL, :LR], FREQ = 8.40595875e9:1.0e6:8.41295875e9, BAND = 1.0:1.0:4.0, RA = StepRangeLen(0.0, 0.0, 1), DEC = StepRangeLen(0.0, 0.0, 1))
    @test flux_val[1, 1, 1, 1, 1, 1] ≈ 2.9719133f0
    @test flux_val[2, 1, 1, 1, 1, 1] ≈ 0.0f0
    flux_rows = collect(parent(tbl.FLUX))
    @test flux_rows isa Vector{Vector{Float32}}
    @test length(flux_rows) == length(tbl.FLUX)
    @test length(first(flux_rows)) == length(flux_val)
    @test first(flux_rows) == collect(parent(tbl.FLUX)[1])

    weight_val = tbl.WEIGHT[1]
    @test weight_val isa AbstractArray{Float32}
    @test size(weight_val) == (4, 4)
    @test named_axiskeys(weight_val) == (STOKES = [:RR, :LL, :RL, :LR], BAND = 1.0:1.0:4.0)
    @test weight_val[1, 1] ≈ 0.9321895f0
    @test weight_val[4, 4] ≈ 0.9321895f0

    # GATEID (zero-repeat) rows are lazy, while collecting the column is eager
    gateid_row = tbl.GATEID[1]
    @test gateid_row isa AbstractVector{Int32}
    @test !(gateid_row isa Vector{Int32})
    @test collect(gateid_row) == Int32[]
    gateids = collect(tbl.GATEID)
    @test gateids isa Vector{Vector{Int32}}
    @test gateids[1] == Int32[]

    # StructArray wrapping
    sa = VLBIFiles.StructArray(tbl)
    @test length(sa) == 1000
    row = sa[1]
    @test row isa NamedTuple
    @test row.SOURCE == 1

    close(fits)

    # Test lazycolumntable on a table with string columns (ARRAY_GEOMETRY)
    # String columns should fall back to TableHDUColumn
    fits2 = FITSIO.FITS(p)
    hdu_ag = fits2["ARRAY_GEOMETRY"]
    tbl_ag = VLBIFiles.lazycolumntable(hdu_ag)

    @test tbl_ag.ANNAME isa VLBIFiles.TableHDUColumn  # string -> fallback
    @test tbl_ag.NOSTA isa MmapColumn{Int32}           # numeric -> mmap
    @test tbl_ag.STABXYZ isa MmapColumn{<:AbstractVector}  # numeric array -> mmap

    annames = collect(tbl_ag.ANNAME)
    @test annames == ["BR", "FD", "HN", "KP", "LA", "MK", "NL", "OV", "PT", "SC"]
    @test tbl_ag.ANNAME[1] == "BR"
    @test tbl_ag.ANNAME[end] == "SC"

    @test collect(tbl_ag.NOSTA) == Int32[1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    stabxyz_row = tbl_ag.STABXYZ[1]
    @test stabxyz_row isa AbstractVector{Float64}
    @test !(stabxyz_row isa Vector{Float64})
    @test collect(stabxyz_row) == [-2.1120651208e6, -3.705356507e6, 4.7268136972e6]
    stabxyz = collect(tbl_ag.STABXYZ)
    @test stabxyz isa Vector{Vector{Float64}}
    @test first(stabxyz) == collect(stabxyz_row)

    close(fits2)

    # Test materialize_columns (single-pass multi-column collect)
    fits3 = FITSIO.FITS(p)
    tbl3 = VLBIFiles.lazycolumntable(fits3["UV_DATA"])

    # Tuple of columns
    src_m, bl_m = VLBIFiles.materialize_columns((tbl3.SOURCE, tbl3.BASELINE))
    @test src_m == collect(tbl3.SOURCE)
    @test bl_m == collect(tbl3.BASELINE)

    # NamedTuple of columns
    result = VLBIFiles.materialize_columns((; SOURCE=tbl3.SOURCE, DATE=tbl3.DATE, INTTIM=tbl3.INTTIM))
    @test result.SOURCE == collect(tbl3.SOURCE)
    @test result.DATE == collect(tbl3.DATE)
    @test result.INTTIM == collect(tbl3.INTTIM)

    close(fits3)
end

@testitem "uvf NAXIS=6 no IF axis (DDTSUVDATA)" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates

    p = testdata("pkg-data/DDTSUVDATA.fits")

    uv = VLBI.load(VLBI.UVData, p)
    @test uv.header.date_obs == Date(1984, 1, 29)
    @test uv.header.stokes == [:RR, :LL, :RL, :LR]
    @test frequency(uv.header) ≈ 1.420014u"GHz" rtol=1e-4
    @test length(uv.freq_windows) == 1
    @test length(uv.ant_arrays) == 1
    @test length(only(uv.ant_arrays).antennas) == 28

    @test length(VLBIFiles.uvtable_wide(uv)) == 7956

    tbl = uvtable(uv)
    @test length(tbl) > 0
end

@testitem "uvf NAXIS=6 no IF axis (ATCA)" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using AxisKeys

    p = testdata("pkg-data/0332-391.uvfits")

    uv = VLBI.load(VLBI.UVData, p)
    @test uv.header.date_obs == Date(2001, 5, 20)
    @test uv.header.stokes == [:I, :Q, :U, :V]
    @test frequency(uv.header) ≈ 1.432u"GHz" rtol=1e-3
    @test length(uv.freq_windows) == 1
    @test uv.freq_windows[1].nchan == 13
    @test length(uv.ant_arrays) == 1
    @test length(only(uv.ant_arrays).antennas) == 6

    wt = VLBIFiles.uvtable_wide(uv)
    @test length(wt) == 22675

    # this file's FREQ axis descends (CDELT4 < 0, no FQ table ⇒ sideband from sign(CDELT)), and its
    # values are still sky-convention ones: UVFITS gets NO sideband conjugation, unlike FITS-IDI
    # where the same `sideband == -1` means a baseband spectrum (see `_sideband_imsign`)
    @test uv.freq_windows[1].sideband == -1
    @test issorted(axiskeys(wt.visibility[1], :freq); rev=true)
    @test all(==(1), AxisKeys.keyless_unname(wt.visibility[1]).imsign)   # every channel verbatim

    tbl = uvtable(uv)
    @test length(tbl) > 0
end

@testitem "uvf linear polarization (MWA)" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates

    p = testdata("pkg-data/mwa_1061316296.uvfits")

    uv = VLBI.load(VLBI.UVData, p)
    @test uv.header.stokes == [:XX, :YY, :XY, :YX]
    @test uv.header.date_obs == Date(2013, 8, 23)
    @test frequency(uv.header) ≈ 167.075u"MHz" rtol=1e-3
    @test length(uv.freq_windows) == 1
    @test length(uv.ant_arrays) == 1

    @test length(VLBIFiles.uvtable_wide(uv)) == 16256

    tbl = uvtable(uv)
    # All data in this file is flagged (weight=-0.0), so table is empty after filtering
    @test length(tbl) == 0
end

@testitem "uvf NAXIS=6 linear pol (PAPER)" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates

    p = testdata("pkg-data/paper_zen.uvfits")

    uv = VLBI.load(VLBI.UVData, p)
    @test uv.header.stokes == [:XY]
    @test uv.header.date_obs == Date(2014, 7, 27)
    @test frequency(uv.header) ≈ 100.0u"MHz" rtol=1e-3
    @test length(uv.freq_windows) == 1
    @test uv.freq_windows[1].nchan == 11
    @test length(uv.ant_arrays) == 1

    @test length(VLBIFiles.uvtable_wide(uv)) == 285

    tbl = uvtable(uv)
    @test length(tbl) > 0
end

@testitem "difmap model" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles

    mod = VLBI.load(testdata("pkg-data/difmap_model.mod"))
    @test length(components(mod)) == 4
    @test map(flux, components(mod)) |> collect ≈ [0.522, 0.0217, 0.0176, 0.2145]u"Jy"  rtol=0.01
    @test map(fwhm_max, components(mod)) |> collect ≈ [0.135, 0.463, 1.99, 0]u"mas"  rtol=0.01
    @test coords(components(mod)[1]) ≈ [-0.000662, -0.00123]u"mas" rtol=0.01

    mod_empty = VLBI.load(testdata("pkg-data/difmap_model_empty.mod"))
    @test isempty(components(mod_empty))

    mod_clean = VLBI.load(testdata("pkg-data/difmap_model_clean.mod"))
    @test length(components(mod_clean)) == 631
    @test isconcretetype(eltype(components(mod_clean)))
    @test eltype(components(mod_clean)) <: Point

    mod_map = VLBI.load(MultiComponentModel, testdata("pkg-data/map.fits"))

    tmpf = tempname()
    VLBI.save(tmpf, mod)
    @test VLBI.load(tmpf) == mod
    VLBI.save(tmpf, mod_empty)
    @test VLBI.load(tmpf) == mod_empty
    VLBI.save(tmpf, mod_clean)
    @test VLBI.load(tmpf) == mod_clean
    VLBI.save(tmpf, mod_map)
    @test VLBI.load(tmpf) ≈ mod_map  rtol=1e-4  # approx because saving to *.mod involves rounding; also Float32 vs 64
end

# @testitem "RFC" begin
#     using AstroRFC: RFC
#     using ProgressMeter
#     using PyCall

#     @testset "vis" begin
#         rfci = RFC.Files()
#         @showprogress for f in RFC.files(rfci, suffix="vis")
#             try
#                 uv = VLBI.load(f)
#                 df = uvtable(uv)
#                 @test df == uvtable(uv; impl=pyimport)
#             catch e
#                 @show abspath(f) e
#                 rethrow()
#             end
#         end
#     end

#     @testset "maps" begin
#         rfci = RFC.Files()
#         @showprogress for f in RFC.files(rfci, suffix="map", extension="fits")
#             try
#                 VLBI.load(f)
#             catch e
#                 @show f e
#                 rethrow()
#             end
#             try
#                 VLBI.load(MultiComponentModel, f)
#             catch e
#                 @show f e
#                 rethrow()
#             end
#             try
#                 VLBI.load(Beam, abspath(f))
#             catch e
#                 if e isa KeyError && e.key == "BMAJ"
#                     @warn "Missing BMAJ" f
#                 else
#                     @show f e
#                     rethrow()
#                 end
#             end
#         end
#     end
# end

@testitem "frequency correctness CRPIX=1" tags=[:external_data] setup=[TestData] begin
    using Unitful

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis.fits"))
    fw = uv.freq_windows[1]  # nchan=1, width=8MHz
    # With nchan=1 and CRPIX=1, the single channel center IS fw.freq
    @test VLBIFiles.frequencies(fw) ≈ [ustrip(fw.freq)]u"Hz"  rtol=1e-6
    # Average of a single channel = that channel's center
    @test frequency(fw, :average) ≈ fw.freq  rtol=1e-6
end

@testitem "frequency correctness CRPIX=1 multichan" tags=[:external_data] setup=[TestData] begin
    using Unitful

    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis_multichan.vis"))
    fw = uv.freq_windows[1]  # nchan=16, ch_width=500kHz
    freqs = VLBIFiles.frequencies(fw)
    # First channel center should be at fw.freq (not fw.freq + ch_width/2)
    @test freqs[1] ≈ fw.freq  rtol=1e-6
    # Last channel center should be at fw.freq + 15*ch_width
    ch_width = fw.width / fw.nchan
    @test freqs[end] ≈ fw.freq + 15 * ch_width  rtol=1e-6
end

@testitem "frequency correctness CRPIX≠1" tags=[:external_data] setup=[TestData] begin
    using Unitful

    p = testdata("pkg-data/BL146_1.fits")

    uvf = VLBI.load(VLBI.UVData, p)
    fw = uvf.freq_windows[1]  # nchan=8, CRPIX=0.53125

    # Correct channel 1 freq: CRVAL + BANDFREQ + CDELT*(1 - CRPIX)
    # = 8.40549e9 + 0 + 1e6*(1 - 0.53125) = 8405958750.0
    freqs = VLBIFiles.frequencies(fw)
    @test freqs[1] ≈ 8.40595875e9u"Hz"  rtol=1e-6
    @test freqs[end] ≈ 8.41295875e9u"Hz"  rtol=1e-6
end

@testitem "combine_windows contiguous" begin
    using Unitful
    FW = VLBIFiles.FrequencyWindow
    # two contiguous IFs sharing a 2 MHz channel step, 4 channels each, CRPIX=1
    a = FW(1, 1, 8.000f9u"Hz", 8f6u"Hz", 4, 1, 1f0)   # channel centers 8000,8002,8004,8006 MHz
    b = FW(1, 2, 8.008f9u"Hz", 8f6u"Hz", 4, 1, 1f0)   # channel centers 8008,8010,8012,8014 MHz
    c = VLBIFiles.combine_windows([a, b])
    @test c.nchan == 8
    @test c.width ≈ 16f6u"Hz"
    @test c.freq == a.freq
    # merged grid is exactly the two channel grids concatenated, still a StepRangeLen
    @test VLBIFiles.frequencies(c) isa StepRangeLen
    @test VLBIFiles.frequencies(c) ≈ vcat(VLBIFiles.frequencies(a), VLBIFiles.frequencies(b))
end

@testitem "combine_windows non-contiguous packs uniformly" begin
    using Unitful
    FW = VLBIFiles.FrequencyWindow
    a = FW(1, 1, 8.000f9u"Hz", 8f6u"Hz", 4, 1, 1f0)
    b = FW(1, 2, 8.020f9u"Hz", 8f6u"Hz", 4, 1, 1f0)   # 12 MHz gap after a's last channel
    c = VLBIFiles.combine_windows([a, b])
    @test c.nchan == 8
    # channels packed onto one uniform 2 MHz grid, ignoring the gap
    @test VLBIFiles.frequencies(c) isa StepRangeLen
    @test step(VLBIFiles.frequencies(c)) ≈ 2f6u"Hz"
    # so the packed grid is NOT the real (gapped) channel frequencies
    @test !(VLBIFiles.frequencies(c) ≈ vcat(VLBIFiles.frequencies(a), VLBIFiles.frequencies(b)))
end

@testitem "_aggfreq representative frequency is the band center" begin
    using Unitful, Statistics
    FW = VLBIFiles.FrequencyWindow
    # multichannel IFs: the single representative freq must be the mean over ALL channels (band
    # center), not the mean of the per-IF channel-1 reference freqs
    a = FW(1, 1, 8.000f9u"Hz", 8f6u"Hz", 4, 1, 1f0)
    b = FW(1, 2, 8.008f9u"Hz", 8f6u"Hz", 4, 1, 1f0)
    agg = VLBIFiles.VLBIData._aggfreq([a, b])
    @test agg.nchan == 1
    @test agg.width ≈ 16f6u"Hz"
    @test agg.freq ≈ mean(VLBIFiles.frequencies([a, b]))       # band center = 8007 MHz
    @test !(agg.freq ≈ mean(fw -> fw.freq, [a, b]))            # ≠ mean-of-references (8004 MHz)
end

@testitem "alist" tags=[:external_data] setup=[TestData] begin
    using Dates
    using Unitful, UnitfulAstro, UnitfulAngles
    using VLBIFiles.Uncertain
    using StaticArrays
    using DataManipulation

    df = VLBI.load(testdata("pkg-data/alist_v6.fsumm"))
    @test df == VLBI.load(VLBI.Alist, testdata("pkg-data/alist_v6.fsumm"))
    @test length(df) == 318
    @test isconcretetype(eltype(df))

    # correct sources and baselines parsed
    @test sort(unique(getfield.(df, :source))) == [Symbol("3C273"), Symbol("3C279"), Symbol("J1337-1257"), Symbol("J1512-0905"), Symbol("J1751+0939")]
    @test sort(unique(getfield.(df, :stokes))) == [:LL, :RR, :XL, :XX, :YR, :YY]

    # first row: auto-correlation
    r1 = df[1]
    @test r1.source == Symbol("J1512-0905")
    @test r1.datetime == DateTime(2016, 4, 8, 9, 8, 0)
    @test VLBI.antenna_names(r1) == (:L, :L)
    @test UV(r1) == UV(0.0, 0.0)
    @test r1.snr ≈ 377927.47

    # cross-correlation entry
    r33 = df[33]
    @test r33.source == Symbol("3C279")
    @test VLBI.antenna_names(r33) == (:A, :S)
    @test r33.stokes == :XL
    @test r33.snr ≈ 96.028893
    @test UV(r33) == UV(6208e6, -3597e6)
    @test abs(VLBI.visibility(r33)) ≈ 2.5406718e-4  rtol=1e-4

    # freq_spec synthesized from ref_freq
    @test r1.freq_spec ≈ 228.166197u"GHz"  rtol=1e-4
end

@testitem "uvf multi-array baselines" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates

    p = testdata("pkg-data/J1256-0547_X_2020_10_18_pet_vis.fits")

    uv = VLBI.load(VLBI.UVData, p)
    @test uv.header.object == "J1256-0547"
    @test uv.header.date_obs == Date(2020, 10, 18)
    @test length(uv.ant_arrays) == 3
    @test length(uv.ant_arrays[1].antennas) == 8
    @test length(uv.ant_arrays[2].antennas) == 9
    @test length(uv.ant_arrays[3].antennas) == 10

    # Reading data should produce no "Antenna index out of bounds" warnings
    bls = (@test_nowarn VLBIFiles.uvtable_wide(uv)).baseline

    # Baselines from array 2 (has antenna 9 = SC) should resolve correctly
    all_names = Set{Symbol}()
    for b in bls
        push!(all_names, b.antennas...)
    end
    @test :SC in all_names
    @test :PT in all_names
    @test !any(n -> startswith(string(n), "ANT"), all_names)

    # Verify array index is used correctly in Baseline_from_fits
    # Array 1 (frac=0.0): 8 antennas, Array 2 (frac≈0.01): 9, Array 3 (frac≈0.02): 10
    @test VLBIFiles.Baseline_from_fits(258.0, uv.ant_arrays) === VLBI.Baseline((:BR, :FD))    # array 1
    @test VLBIFiles.Baseline_from_fits(Float32(265.01), uv.ant_arrays) === VLBI.Baseline((:BR, :SC))  # array 2, ant 9
    @test VLBIFiles.Baseline_from_fits(Float32(266.02), uv.ant_arrays) === VLBI.Baseline((:BR, :SC))  # array 3, ant 10
end

@testitem "grouphdu double BSCALE/BZERO scaling" tags=[:external_data] setup=[TestData] begin
    using VLBIFiles: FITSIO, GroupedHDU
    using VLBIFiles.FITSIO: FITS, read_header, fits_movabs_hdu, fits_get_img_size, fits_assert_ok, libcfitsio

    # Read original file (BSCALE=1, BZERO=0)
    f_orig = FITS(testdata("pkg-data/vis.fits"))
    hdu_orig = GroupedHDU(f_orig.fitsfile, 1)
    result_orig = read(hdu_orig)
    close(f_orig)

    # Create modified copy with non-trivial BSCALE/BZERO
    tmpfile = tempname() * ".fits"
    cp(testdata("pkg-data/vis.fits"), tmpfile)
    f_mod = FITS(tmpfile, "r+")
    FITSIO.fits_movabs_hdu(f_mod.fitsfile, 1)
    status = Ref{Cint}(0)
    @ccall FITSIO.libcfitsio.ffuky(f_mod.fitsfile.ptr::Ptr{Cvoid}, 82::Cint, "BSCALE"::Cstring, Ref(2.0)::Ptr{Cdouble}, C_NULL::Ptr{Cvoid}, status::Ref{Cint})::Cint
    FITSIO.fits_assert_ok(status[])
    @ccall FITSIO.libcfitsio.ffuky(f_mod.fitsfile.ptr::Ptr{Cvoid}, 82::Cint, "BZERO"::Cstring, Ref(10.0)::Ptr{Cdouble}, C_NULL::Ptr{Cvoid}, status::Ref{Cint})::Cint
    FITSIO.fits_assert_ok(status[])
    close(f_mod)

    # Read modified file through GroupedHDU
    f_mod2 = FITS(tmpfile)
    hdu_mod = GroupedHDU(f_mod2.fitsfile, 1)
    result_mod = read(hdu_mod)
    close(f_mod2)
    rm(tmpfile)

    # Correct physical values: raw_on_disk * BSCALE + BZERO
    # Since original had BSCALE=1,BZERO=0, result_orig.DATA contains raw values
    expected = result_orig.DATA .* 2 .+ 10

    @test result_mod.DATA ≈ expected
end

@testitem "grouphdu missing BSCALE keyword" tags=[:external_data] setup=[TestData] begin
    using VLBIFiles: FITSIO, GroupedHDU
    using VLBIFiles.FITSIO: FITS, read_header, fits_movabs_hdu, fits_get_img_size, fits_assert_ok, libcfitsio

    # Read original file
    f_orig = FITS(testdata("pkg-data/vis.fits"))
    result_orig = read(GroupedHDU(f_orig.fitsfile, 1))
    close(f_orig)

    # Create copy with BSCALE removed
    tmpfile = tempname() * ".fits"
    cp(testdata("pkg-data/vis.fits"), tmpfile)
    f = FITS(tmpfile, "r+")
    FITSIO.fits_movabs_hdu(f.fitsfile, 1)
    status = Ref{Cint}(0)
    @ccall FITSIO.libcfitsio.ffdkey(f.fitsfile.ptr::Ptr{Cvoid}, "BSCALE"::Cstring, status::Ref{Cint})::Cint
    FITSIO.fits_assert_ok(status[])
    close(f)

    # Should produce identical results (BSCALE defaults to 1.0 per FITS standard)
    f2 = FITS(tmpfile)
    result = read(GroupedHDU(f2.fitsfile, 1))
    close(f2)
    rm(tmpfile)

    @test result.DATA == result_orig.DATA
end

@testitem "grouphdu missing PSCAL/PZERO keywords" tags=[:external_data] setup=[TestData] begin
    using VLBIFiles: FITSIO, GroupedHDU
    using VLBIFiles.FITSIO: FITS, read_header, fits_movabs_hdu, fits_get_img_size, fits_assert_ok, libcfitsio

    # Read original file
    f_orig = FITS(testdata("pkg-data/vis.fits"))
    result_orig = read(GroupedHDU(f_orig.fitsfile, 1))
    close(f_orig)

    # Create copy with PSCAL4 and PZERO6 removed
    # vis.fits has PSCAL4=1.0 and PZERO6=0.0, matching FITS defaults
    tmpfile = tempname() * ".fits"
    cp(testdata("pkg-data/vis.fits"), tmpfile)
    f = FITS(tmpfile, "r+")
    FITSIO.fits_movabs_hdu(f.fitsfile, 1)
    status = Ref{Cint}(0)
    @ccall FITSIO.libcfitsio.ffdkey(f.fitsfile.ptr::Ptr{Cvoid}, "PSCAL4"::Cstring, status::Ref{Cint})::Cint
    FITSIO.fits_assert_ok(status[])
    @ccall FITSIO.libcfitsio.ffdkey(f.fitsfile.ptr::Ptr{Cvoid}, "PZERO6"::Cstring, status::Ref{Cint})::Cint
    FITSIO.fits_assert_ok(status[])
    close(f)

    # Should produce identical results (PSCAL defaults to 1.0, PZERO to 0.0)
    f2 = FITS(tmpfile)
    result = read(GroupedHDU(f2.fitsfile, 1))
    close(f2)
    rm(tmpfile)

    @test result.DATA == result_orig.DATA
end

@testitem "antenna catalog" tags=[:external_data] setup=[TestData] begin
    using LinearAlgebra

    cat = VLBI.ngehtsim_antenna_catalog()
    @test length(cat) == 113
    @test all(a -> a isa Antenna, cat)
    @test allunique(a.name for a in cat)

    alma = only(filter(a -> a.name == :ALMA, cat))
    @test alma.mount_type == VLBIData.AntennaMountType.AltAzimuth
    @test alma.poltypes == (:X, :Y)
    @test 6.3e6 < norm(alma.xyz) < 6.4e6

    apex = only(filter(a -> a.name == :APEX, cat))
    @test apex.mount_type == VLBIData.AntennaMountType.NaismithR
    @test apex.poltypes == (:R, :L)

    ali = only(filter(a -> a.name == :ALI, cat))
    @test ali.mount_type == VLBIData.AntennaMountType.Unknown
    @test ali.poltypes == (:U, :U)
    @test 6.3e6 < norm(ali.xyz) < 6.4e6

    # cross-check geodetic→ECEF against real ECEF from EHT UVFITS
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/SR1_3C279_2017_101_hi_hops_netcal_StokesI.uvfits"))
    fits_smt = only(filter(a -> a.name == :AZ, values(only(uv.ant_arrays).antennas)))
    cat_smt = only(filter(a -> a.name == :SMT, cat))
    @test norm(fits_smt.xyz - cat_smt.xyz) < 100  # meters

    fits_jcmt = only(filter(a -> a.name == :JC, values(only(uv.ant_arrays).antennas)))
    cat_jcmt = only(filter(a -> a.name == :JCMT, cat))
    @test norm(fits_jcmt.xyz - cat_jcmt.xyz) < 100  # meters
end

# Measuring 0-alloc indexing: a bare `@allocated m[i,j]` at testitem top-level reports a spurious
# ~16 bytes because the non-const local return value is boxed across the dynamic scope (a plain
# Vector{Float32} getindex shows the same artifact). `allocs` does the @allocated inside its own
# compiled loop, so the genuine per-index cost (0) is what's measured.
@testitem "FitsVMatrix" begin
    function allocs(m, i, j, n)
        a = 0
        for _ in 1:n
            a += @allocated m[i, j]
        end
        a
    end
    nc, ns, nch = 2, 4, 3
    blk = Float32.(1:nc*ns*nch)
    c = VLBIFiles.FitsVMatrix(blk, nc, ns, nch, ones(Int8, nch))  # all +1: no channel conjugated
    @test size(c) == (ns, nch)
    @test c[1,1] == Complex{Float32}(1, 2)                       # re=blk[1], im=blk[2]
    @test c[2,1] == Complex{Float32}(3, 4)                       # next stokes, same channel
    @test c[1,2] == Complex{Float32}(nc*ns+1, nc*ns+2)           # next channel
    @test allocs(c, 2, 3, 100) == 0

    # per-channel imaginary sign: -1 conjugates that channel, +1 leaves it alone, and the element type
    # is unchanged (Int8 × Float32 = Float32)
    cc = VLBIFiles.FitsVMatrix(blk, nc, ns, nch, Int8[1, -1, 1])
    @test eltype(cc) == Complex{Float32}
    @test cc[1,1] === c[1,1] && cc[1,3] === c[1,3]
    @test cc[1,2] === conj(c[1,2]) && cc[2,2] === conj(c[2,2])
    @test allocs(cc, 2, 3, 100) == 0

    # one imsign entry per channel, checked at construction: getindex is `@propagate_inbounds` and
    # consumers iterate under `@inbounds`, so a short vector would read out of bounds instead of throwing
    @test_throws "imsign has 2 entries" VLBIFiles.FitsVMatrix(blk, nc, ns, nch, Int8[1, -1])
    @test_throws "imsign has 4 entries" VLBIFiles.FitsVMatrix(blk, nc, ns, nch, Int8[1, -1, 1, 1])
end

@testitem "weight matrices" begin
    function allocs(m, i, j, n)
        a = 0
        for _ in 1:n
            a += @allocated m[i, j]
        end
        a
    end
    nc, ns, nch, nIF = 3, 2, 2, 2; ntot = nch*nIF
    blk = Float32.(1:nc*ns*ntot)
    we = VLBIFiles.FitsWMatrixEmb(blk, nc, ns, ntot)
    @test size(we) == (ns, ntot)
    @test we[1,1] == blk[3]                    # weight = 3rd COMPLEX entry of (stokes 1, channel 1)
    @test we[2,1] == blk[nc+3]
    wblk = Float32.(1:ns*nIF)
    ws = VLBIFiles.FitsWMatrixSep(wblk, ns, nch, ntot)
    @test ws[1,1] == wblk[1]                    # band 1, stokes 1
    @test ws[1,nch+1] == wblk[ns+1]             # band 2, stokes 1 (broadcast across the band's channels)
    @test allocs(we, 2, 2, 100) == 0 && allocs(ws, 2, 2, 100) == 0
end

@testitem "lazycolumntable groupdata labeling" tags=[:external_data] setup=[TestData] begin
    using AxisKeys
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis.fits"))
    cols = VLBIFiles.lazycolumntable(VLBIFiles.GroupedHDU(VLBIFiles.FITS(uv.path).fitsfile, 1))
    nd = cols.DATA[1]
    @test nd isa KeyedArray
    @test AxisKeys.dimnames(nd) == (:COMPLEX, :STOKES, :FREQ, :IF, :RA, :DEC)
    @test axiskeys(nd, :COMPLEX) == [:re, :im, :wt]
    @test axiskeys(nd, :STOKES)  == uv.header.stokes          # [:RR,:LL,:RL,:LR]
    @test nd(COMPLEX=:re, STOKES=:RR, FREQ=axiskeys(nd,:FREQ)[1], IF=1,
             RA=axiskeys(nd,:RA)[1], DEC=axiskeys(nd,:DEC)[1]) == cols.DATA[1][1]   # bit-match flat row
    isconcrete(col) = isconcretetype(eltype(col))
    @test isconcrete(cols.DATA)                                # concrete eltype (closure over locals)
end

@testitem "uvtable_wide" tags=[:external_data] setup=[TestData] begin
    using AxisKeys, Unitful, StaticArrays, Dates
    for path in (testdata("pkg-data/vis.fits"), testdata("pkg-data/BL146_1.fits"))     # UVFITS, FITS-IDI
        uv = VLBI.load(VLBI.UVData, path)
        wt = VLBIFiles.uvtable_wide(uv)
        @test propertynames(wt) ⊇ (:baseline, :datetime, :uvw, :source, :source_id, :visibility, :weight)
        @test wt.baseline isa AbstractVector{<:Baseline{Symbol}}
        @test wt.datetime isa AbstractVector{DateTime}
        @test eltype(wt.uvw) <: SVector{3,<:Quantity}
        row = wt[1]
        @test axiskeys(row.visibility, :stokes) == uv.header.stokes
        @test length(axiskeys(row.visibility, :freq)) == sum(fw -> fw.nchan, uv.freq_windows)
        @test row.visibility isa KeyedArray && row.weight isa KeyedArray
    end
end

@testitem "multi-source FITS-IDI" tags=[:external_data] setup=[TestData] begin
    # SOURCE lists the whole experiment's catalogue (4 entries, the `PT` ones never observed here) while
    # the data carry ids 2 and 4 only -- the ids a wide table maps through are not 1:n.
    uv = VLBI.load(VLBI.UVData, testdata("astrogeo/VLBA_BD152IE_gatedie_BIN0_SRC0_0_121231T205433.excerpt.idifits"))
    srcs = VLBIFiles.sources(uv)
    @test sort(collect(keys(srcs))) == [1, 2, 3, 4]
    @test [srcs[i].name for i in 1:4] == [Symbol("J1136+1551PT"), Symbol("J1136+1551"), Symbol("J1257-1027PT"), Symbol("J1257-1027")]

    wt = VLBIFiles.uvtable_wide(uv)
    @test wt.source isa AbstractVector{Symbol}
    @test length(wt) == 7896
    @test unique(collect(zip(wt.source_id, wt.source))) == [(2, Symbol("J1136+1551")), (4, Symbol("J1257-1027"))]
    @test count(==(Symbol("J1136+1551")), wt.source) == 4582
    @test count(==(Symbol("J1257-1027")), wt.source) == 3314

    @test_logs (:warn, r"narrow uvtable drops source identity") match_mode=:any uvtable(uv)
end

@testitem "multi-source UVFITS refused" tags=[:external_data] setup=[TestData] begin
    # OBJECT='MULTI' plus a per-row SOURCE random parameter. Neither those ids nor the AIPS SU table
    # naming them are read, so the reader refuses instead of stamping one fabricated name on every row.
    for rel in ("misc/mirsplit.excerpt.UVFITS",
                "misc/05BBA01_VENUS22.LTA_LL.1FITS.excerpt.fits",
                "misc/05BBA01_VENUS22.LTB_LL.1FITS.excerpt.fits")
        uv = VLBI.load(VLBI.UVData, testdata(rel))
        @test uv.header.object == "MULTI"
        msg = "per-row SOURCE random parameter (multi-source format)"
        @test_throws msg VLBIFiles.uvtable_wide(uv)
        @test_throws msg uvtable(uv)
        @test_throws msg VLBIFiles.sources(uv)   # same refusal, not a fabricated :MULTI catalogue
    end
end

@testitem "coherencymatrices" tags=[:external_data] setup=[TestData] begin
    using AxisKeys, StaticArrays
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis.fits"))
    wt = VLBIFiles.uvtable_wide(uv)
    mat = wt.visibility[1]
    V = VLBIFiles.coherencymatrices(wt.visibility)           # column: slot computed once
    cm = V[1]                                                # one record's per-channel 2×2 view
    @test eltype(cm) <: SMatrix{2,2,<:Complex,4}
    f = axiskeys(mat, :freq)
    @test cm[1][1,1] == mat(stokes=:RR, freq=f[1])           # [1,1] slot = RR
    sub = mat(stokes=[:RR,:LL])
    cmsub = VLBIFiles.coherencymatrices(sub, SMatrix{2,2,Int8}(1, 0, 0, 2))
    @test all(isnan, cmsub[1][2,1])                          # cross-hand (slot 0) absent ⇒ NaN

    # 0-alloc via a function barrier; the accumulator is consumed (not returned) so @allocated never boxes
    # the result scalar — a bare top-level @allocated would box that artifact and fail spuriously.
    function bench_cm(cm)
        s = zero(eltype(cm))
        @inbounds for k in eachindex(cm); s += cm[k]; end
        s === zero(eltype(cm)) && error()                    # touch s without returning it
        nothing
    end
    function bench_col(V)
        s = zero(eltype(V[1]))
        @inbounds for r in eachindex(V); s += V[r][1]; end
        s === zero(eltype(V[1])) && error()
        nothing
    end
    bench_cm(cm); bench_col(V)                               # compile
    @test (@allocated bench_cm(cm)) == 0
    @test (@allocated bench_col(V)) == 0
end

@testitem "faithful warnings" tags=[:external_data] setup=[TestData] begin
    using Logging
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/paper_zen.uvfits"))
    logger = Test.TestLogger()
    Logging.with_logger(logger) do
        VLBIFiles.uvtable_wide(uv)
    end
    n = count(r -> occursin("not time-sorted", r.message), logger.logs)
    @test n == 1
end

@testitem "prefetch!" tags=[:external_data] setup=[TestData] begin
    # FITS-IDI: MmapColumn (table) + a mapview-wrapped column (FLUX)
    uvi = VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits"))
    coli = VLBIFiles.lazycolumntable(VLBIFiles.FITS(uvi.path)["UV_DATA"])
    @test VLBIFiles.prefetch!(coli.BASELINE, 1:10) === nothing          # MmapColumn leaf
    @test VLBIFiles.prefetch!(coli.FLUX, 1:10) === nothing              # mapview over MmapColumn → recursive unwrap
    @test VLBIFiles.prefetch!(VLBIFiles.uvtable_wide(uvi).visibility, 1:10) === nothing  # L1 mapview chain
    # UVFITS: MmapGroupColumn + DATA mapview
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/vis.fits"))
    colu = VLBIFiles.lazycolumntable(VLBIFiles.GroupedHDU(VLBIFiles.FITS(uv.path).fitsfile, 1))
    @test VLBIFiles.prefetch!(colu.BASELINE, 1:10) === nothing          # MmapGroupColumn leaf
    @test VLBIFiles.prefetch!(colu.DATA, 1:10) === nothing              # mapview over MmapGroupColumn
    @test VLBIFiles.prefetch!(VLBIFiles.uvtable_wide(uv).visibility, 1:10) === nothing
end

@testitem "UV_DATA axis order" tags=[:external_data] setup=[TestData] begin
    using VLBIFiles: FITSIO

    p = testdata("pkg-data/BL146_1.fits")
    ax = FITSIO.FITS(p) do fits
        VLBIFiles.axis_types(FITSIO.read_header(fits["UV_DATA"]))
    end
    @test ax == ["COMPLEX", "STOKES", "FREQ", "BAND", "RA", "DEC"]
    @test VLBIFiles._assert_idi_axis_order(ax, p)
    @test VLBIFiles._assert_idi_axis_order(["COMPLEX", "STOKES", "FREQ", "IF", "RA", "DEC"], p)   # Obit's legacy band name

    # everything downstream reads the matrix positionally (the (COMPLEX, stokes, FREQ×BAND) reshape,
    # the per-channel freq axis, imsign), so a permuted or truncated axis list must not get through
    @test_throws "expected COMPLEX, STOKES, FREQ, BAND" VLBIFiles._assert_idi_axis_order(
        ["COMPLEX", "STOKES", "BAND", "FREQ", "RA", "DEC"], p)
    @test_throws "expected COMPLEX, STOKES, FREQ, BAND" VLBIFiles._assert_idi_axis_order(
        ["STOKES", "COMPLEX", "FREQ", "BAND", "RA", "DEC"], p)
    @test_throws "expected COMPLEX, STOKES, FREQ, BAND" VLBIFiles._assert_idi_axis_order(
        ["COMPLEX", "STOKES", "FREQ"], p)
end

@testitem "UVW TUNIT (unit)" begin
    using VLBIFiles.FITSIO: FITSHeader

    # one UVW column with the given TUNIT card; `nothing` writes no card at all
    hdr(unit) = FITSHeader(["TFIELDS", "TTYPE1", (unit === nothing ? () : ("TUNIT1",))...],
                           Any[1, "UU", (unit === nothing ? () : (unit,))...],
                           fill("", unit === nothing ? 2 : 3))
    ok(unit) = VLBIFiles._assert_uvw_seconds(hdr(unit), (:UU,)) === nothing

    # 'SECONDS' is what every real-observation file writes, and the case it is written in is not a
    # unit: Obit's ASDM→FITS-IDI converter writes 'seconds' for the very same light-travel seconds
    @test ok("SECONDS")
    @test ok("seconds")
    @test ok("Seconds")
    @test ok("SEC") && ok("sec") && ok("s") && ok("S")
    @test ok("SECONDS ") && ok("  seconds")     # TUNIT is a padded FITS string
    # an all-blank card carries no unit, exactly like the absent card older files have
    @test ok("        ")
    @test ok("")
    @test ok(nothing)

    # a genuinely different unit is still a hard error: UVW are decoded as seconds downstream
    @test_throws "TUNIT=METERS" VLBIFiles._assert_uvw_seconds(hdr("METERS"), (:UU,))
    @test_throws "SECONDS, S, SEC" VLBIFiles._assert_uvw_seconds(hdr("METERS"), (:UU,))
    @test_throws "TUNIT=M" VLBIFiles._assert_uvw_seconds(hdr("M"), (:UU,))
    @test_throws "TUNIT=lambda" VLBIFiles._assert_uvw_seconds(hdr("lambda"), (:UU,))

    # every UVW column is checked, not just the first
    h3 = FITSHeader(["TFIELDS", "TTYPE1", "TUNIT1", "TTYPE2", "TUNIT2", "TTYPE3", "TUNIT3"],
                    Any[3, "UU", "seconds", "VV", "SECONDS", "WW", "        "], fill("", 7))
    @test VLBIFiles._assert_uvw_seconds(h3, (:UU, :VV, :WW)) === nothing
    h3m = FITSHeader(["TFIELDS", "TTYPE1", "TUNIT1", "TTYPE2", "TUNIT2", "TTYPE3", "TUNIT3"],
                     Any[3, "UU", "seconds", "VV", "METERS", "WW", "seconds"], fill("", 7))
    @test_throws "column VV has TUNIT=METERS" VLBIFiles._assert_uvw_seconds(h3m, (:UU, :VV, :WW))
end

@testitem "parse_fits_date" begin
    using Dates
    @test VLBIFiles.parse_fits_date("2026-01-09") == Date(2026, 1, 9)
    @test VLBIFiles.parse_fits_date("2026-01-09T22:40:17") == Date(2026, 1, 9)
    @test VLBIFiles.parse_fits_date("24/12/10") == Date(1910, 12, 24)   # old DD/MM/YY form
end

@testitem "FITS-IDI auxiliary tables" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, UnitfulAstro, UnitfulAngles, StaticArrays
    using VLBIFiles.FITSIO: FITS
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits"))

    ν = band_frequencies(uv)
    @test ν ≈ [8.40549, 8.41349, 8.42149, 8.42949]u"GHz"

    # the frequency-table/NO_BAND agreement is checked for every file, not only for the ones with a
    # lower-sideband band to resolve: this one is all-USB (and gets no per-band transform at all)
    @test length(uv.freq_windows) == 4 && all(fw -> fw.sideband == 1, uv.freq_windows)
    @test VLBIFiles._lsb_bands(uv, 4) === nothing
    @test_throws "NO_BAND=5" VLBIFiles._lsb_bands(uv, 5)

    imod = interferometer_model(uv)
    @test length(imod) == 640
    @test propertynames(imod) == (:time, :interval, :source_rawid, :antenna_no,
        :gdelay_1, :gdelay_2, :grate_1, :grate_2, :pdelay_1, :pdelay_2, :prate_1, :prate_2)
    @test imod.time[1] == DateTime("2007-08-23T11:36:00")
    @test imod.interval[1] ≈ 120u"s"  rtol=1e-6   # TIME_INTERVAL is Float32 days
    @test eltype(imod.gdelay_1) == SVector{6,Float64} && eltype(imod.pdelay_1) == SMatrix{6,4,Float64,24}
    # phase delay is the group delay scaled by the band reference frequency: no dispersive content
    @test all(r -> all(b -> r.pdelay_1[:, b] ≈ r.gdelay_1 .* ustrip(u"Hz", ν[b]), eachindex(ν)), imod)
    # the rate polynomial is the term-by-term derivative of the delay one, padded with a zero
    @test all(r -> r.grate_1[1:5] == (1:5) .* r.gdelay_1[2:6] && r.grate_1[6] == 0, imod)

    mc = model_comps(uv)
    @test length(mc) == 1060
    @test mc.time[1] == DateTime("2007-08-23T11:32:00")
    @test mc.atmos[1] ≈ 9.27327833282649e-9u"s" && mc.gdelay[1] ≈ -0.017916157920669775u"s"

    calc = calc_table(uv)
    @test length(calc) == 5
    @test calc.time == DateTime(2007, 8, 22) .+ Day.(0:4)   # whole days, unlike the fractional-day tables
    @test calc.ut1_utc[1] ≈ -0.163558u"s" && calc.iat_utc[1] == 33u"s"
    @test calc.xp[1] ≈ 0.20934u"arcsecond" && calc.yp[1] ≈ 0.28233u"arcsecond"

    pc = phase_cal(uv)
    @test length(pc) == 241
    @test pc.freq_1[1] ≈ [8.406 8.414 8.422 8.430; 8.412 8.420 8.428 8.436]u"GHz"   # [tone, band]
    @test pc.cable_cal[1] ≈ 2.0622005462646485e-11u"s"  rtol=1e-6
    @test eltype(pc.pcal_1) == SMatrix{2,4,ComplexF32,8}
    # all-USB hardware-correlator file (no CORRVERS card: its version is FXCORVER = 4.22): the tones
    # take the fast path — no sideband classification at all, every value verbatim from disk
    @test VLBIFiles._corrvers(uv) === nothing
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 4), pc.freq_1, nothing, "PC_FREQ_1") === nothing
    FITS(testdata("pkg-data/BL146_1.fits")) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2, 100, 241)) do k
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 4) &&
                pc.pcal_1[k] == complex.(reshape(re[:, k], 2, 4), reshape(im[:, k], 2, 4))
        end
    end

    ts = system_temperature(uv)
    @test length(ts) == 398
    @test ts.tsys_1[1] ≈ [39.29757, 38.861565, 39.64064, 38.759552]u"K"  rtol=1e-6

    gc = gain_curve(uv)
    @test length(gc) == 10
    @test gc.dpfu_1[1] ≈ fill(0.118, 4)u"K/Jy"  rtol=1e-6
    @test gc.dpfu_2[1] ≈ fill(0.116, 4)u"K/Jy"  rtol=1e-6
    @test gc.nterm_1[1] == fill(1, 4) && gc.gain_1[1][:, 1] == [1, 0, 0, 0, 0, 0]

    w = weather(uv)
    @test w.time[1] isa DateTime
    @test !hasproperty(w, :wind_gust)   # not a Memo 114 column, absent from this file

    # three of this file's FLAG rows are per-band/per-pol ("BBC Synth Unlocked"), which the
    # antenna+timerange representation cannot express — they are widened to the whole antenna,
    # loudly, and the widened rows are otherwise ordinary predicate rows
    fl = @test_warn "widened" flags(uv)
    @test length(fl) == 1058
    @test count(r -> r.reason == "BBC Synth Unlocked", fl) == 3
    @test fl[199] == (antenna_no = 2, source_rawid = 4,
        timerange = VLBIFiles.ClosedInterval(DateTime("2007-08-23T12:27:32.471"), DateTime("2007-08-23T12:27:35.453")),
        reason = "BBC Synth Unlocked")
end

@testitem "FITS-IDI model tables (BK255AQ)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, UnitfulAngles, Statistics, StaticArrays

    p = testdata("vlba-difx/VLBA_BK255AQ_bk255aq_BIN0_SRC0_0_260127T224017.excerpt.idifits")
    uv = VLBI.load(VLBI.UVData, p)
    imod = interferometer_model(uv)
    mc = model_comps(uv)
    @test length(imod) == 11196 && length(mc) == 11196
    @test (imod.time, imod.antenna_no, imod.source_rawid) == (mc.time, mc.antenna_no, mc.source_rawid)

    # 725 contiguous 120 s intervals; the last one starts on the day AFTER RDATE — the tables count
    # days from RDATE midnight continuously (TIME = 1.2653 d), they do not reset at midnight
    @test length(unique(imod.time)) == 725
    @test extrema(imod.time) == (DateTime("2026-01-09T06:12:00"), DateTime("2026-01-10T06:22:00"))
    @test all(x -> isapprox(x, 120u"s"; rtol=1e-6), imod.interval)   # TIME_INTERVAL is Float32 days

    # the polynomials decompose exactly: total = geometry + atmosphere − clock
    @test maximum(i -> abs(imod.gdelay_1[i][1]*u"s" - (mc.gdelay[i] + mc.atmos[i] - mc.clock_1[i])), eachindex(imod)) ≤ 1e-17u"s"
    @test maximum(i -> abs(imod.grate_1[i][1] - (mc.grate[i] + mc.datmos[i] - mc.dclock_1[i])), eachindex(imod)) ≤ 1e-20
    # no polarization dependence in this correlator model
    @test imod.gdelay_1 == imod.gdelay_2 && imod.pdelay_1 == imod.pdelay_2 && mc.clock_1 == mc.clock_2

    ν = ustrip.(u"Hz", band_frequencies(uv))
    @test ν == [15112.25, 15240.25, 15368.25, 15496.25] .* 1e6   # band edges (channel 1), not centres
    pderr = maximum(eachindex(imod)) do i
        maximum(b -> abs(imod.pdelay_1[i][1, b] / ν[b] - imod.gdelay_1[i][1]), eachindex(ν))
    end
    @test pderr ≤ 1e-17

    # consecutive polynomials of one (antenna, source) join at dt = 120 s to double precision,
    # pinning the grid spacing and the `time` conversion. Continuity cannot by itself distinguish an
    # interval-start epoch from an interval-centre one — that comes from the recomputation reported
    # in astrometry/explore/REPORT-model.md §1.4; here the raw epoch is pinned by imod[1].time below.
    rowix = Dict((imod.time[i], imod.antenna_no[i], imod.source_rawid[i]) => i for i in eachindex(imod))
    succ = map(eachindex(imod)) do i
        get(rowix, (imod.time[i] + Second(120), imod.antenna_no[i], imod.source_rawid[i]), nothing)
    end
    joined = findall(!isnothing, succ)
    @test length(joined) == 7883
    # 2e-17 s is a few ulp of the ~13 ms delay itself
    @test maximum(i -> abs(evalpoly(120.0, Tuple(imod.gdelay_1[i])) - imod.gdelay_1[succ[i]][1]), joined) ≤ 2e-17

    # pinned rows
    @test imod[1].time == DateTime("2026-01-09T06:12:00") && imod[1].antenna_no == 1 && imod[1].source_rawid == 1
    @test imod[1].gdelay_1[1] == -0.012896901761811144
    @test mc[5000] == (time = DateTime("2026-01-09T16:58:00"), source_rawid = 24, antenna_no = 3,
        atmos = 1.4146063174462302e-8u"s", datmos = 1.1402555700464393e-12,
        gdelay = -0.011653201439881956u"s", grate = 9.492498600154922e-7,
        clock_1 = 1.3285771088083237e-5u"s", dclock_1 = 2.7396585688954645e-13,
        clock_2 = 1.3285771088083237e-5u"s", dclock_2 = 2.7396585688954645e-13)

    calc = calc_table(uv)
    @test length(calc) == 5
    @test calc.time == DateTime(2026, 1, 8) .+ Day.(0:4)
    @test calc.ut1_utc[2] ≈ 0.07226u"s" && calc.iat_utc[2] == 37u"s"
    @test calc.xp[2] ≈ 0.10061u"arcsecond" && calc.yp[2] ≈ 0.33781u"arcsecond"
    @test all(iszero, calc.dpsi) && all(iszero, calc.deps)   # no celestial pole offsets applied
end

@testitem "FITS-IDI instrumental tables (BK255AQ)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, UnitfulAstro, Statistics, StaticArrays
    using VLBIFiles.FITSIO: FITS

    p = testdata("vlba-difx/VLBA_BK255AQ_bk255aq_BIN0_SRC0_0_260127T224017.excerpt.idifits")
    uv = VLBI.load(VLBI.UVData, p)

    pc = phase_cal(uv)
    @test length(pc) == 18159
    @test pc.time[1] == DateTime("2026-01-09T06:14:14")
    @test pc.interval[1] ≈ 30u"s"  rtol=1e-6
    # two tones per band, 95 MHz apart, the same all session and for both polarizations
    @test allequal(pc.freq_1) && pc.freq_1 == pc.freq_2
    @test pc.freq_1[1] ≈ [15129 15257 15385 15513; 15224 15352 15480 15608]u"MHz"
    @test pc.freq_1[1][:, 1] .+ (0:3)' .* 128u"MHz" ≈ pc.freq_1[1]
    @test pc.pcal_1[1][1, 1] === -0.0025232236f0 - 0.00016750582f0im
    # DiFX 2.9 relabels every band upper-sideband (DiFX ≥ 2.2 never writes SIDEBAND = -1), so the
    # tones take the fast path: no classification, values and frequencies verbatim from disk
    @test all(fw -> fw.sideband == 1, uv.freq_windows)
    @test VLBIFiles._corrvers(uv) == "DIFX-2.9.0" && VLBIFiles._difx_version("DIFX-2.9.0") ≥ v"2.1"
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 4), pc.freq_1, "DIFX-2.9.0", "PC_FREQ_1") === nothing
    FITS(p) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2, 5000, length(pc))) do k
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 4) &&
                pc.pcal_1[k] == complex.(reshape(re[:, k], 2, 4), reshape(im[:, k], 2, 4))
        end
    end
    # CABLE_CAL is sampled once per scan; difx2fits NaNs the last record of each scan
    @test pc.cable_cal[1] ≈ 1.3554585e-9u"s"  rtol=1e-6
    @test count(ismissing, pc.cable_cal) == 3298
    @test !any(x -> !ismissing(x) && isnan(ustrip(x)), pc.cable_cal)

    ts = system_temperature(uv)
    @test length(ts) == 15909
    @test ts.time[1] == DateTime("2026-01-09T06:14:18")
    @test ts.tsys_1[1] ≈ [58.85, 54.29, 59.77, 75.33]u"K"  rtol=1e-6
    @test ts.tsys_2[1] ≈ [58.39, 53.90, 57.63, 69.68]u"K"  rtol=1e-6

    gc = gain_curve(uv)
    @test length(gc) == 10
    @test gc.dpfu_1[1][1] ≈ 0.112u"K/Jy"  rtol=1e-6
    @test gc.dpfu_2[1][1] ≈ 0.108u"K/Jy"  rtol=1e-6
    @test gc.gain_1[1][:, 1] ≈ [1.0, -0.0005401, 0, 0, 0, 0]  rtol=1e-6
    @test gc.gain_1[9][:, 1] ≈ [1.0, -0.0001604, 0, 0, 0, 0]  rtol=1e-6

    w = weather(uv)
    @test length(w) == 2858
    @test w.time[1] == DateTime("2026-01-09T06:10:58.454")
    @test w[1].temperature == -0.8f0u"°C" && w[1].pressure == 991.7f0u"mbar" && w[1].dewpoint == -3.2f0u"°C"
    @test w[1].wind_velocity == 0.9f0u"m/s" && w[1].precipitation == 0u"cm"
    # MK (antenna 6) has no working met sensors — the all-zero records are kept as they are
    @test count(==(6), w.antenna_no) == 239
    @test all(iszero, w.pressure[w.antenna_no .== 6])

    fl = flags(uv)
    @test length(fl) == 12977
    @test fl[1] == (antenna_no = 1, source_rawid = 0,
        timerange = VLBIFiles.ClosedInterval(DateTime("2026-01-09T06:16:57.359"), DateTime("2026-01-09T06:17:08.246")),
        reason = "Antenna elevation error")
    @test map(r -> count(==(r), fl.reason), ["Antenna azimith error", "Antenna elevation error",
            "Subref rotation error", "Subref focus error", "Ellipsoid posn error",
            "Syn 1 out of lock (L404)", "Syn 2 out of lock (L404)"]) == [5351, 5048, 2365, 207, 2, 2, 2]
    @test all(r -> minimum(r.timerange) ≤ maximum(r.timerange), fl)
    # the BR synthesiser unlock, the one hardware event of the session
    syn = filter(r -> startswith(r.reason, "Syn"), fl)
    @test all(r -> r.antenna_no == 1, syn)
    @test count(r -> r.timerange == VLBIFiles.ClosedInterval(DateTime("2026-01-09T19:25:20.065"), DateTime("2026-01-09T19:30:17.020")), syn) == 2
end

@testitem "NO_POL (unit)" begin
    using VLBIFiles.FITSIO: FITSHeader
    using VLBIFiles.StructArrays: StructArray

    hdr(npol) = FITSHeader(["NO_BAND", (npol === nothing ? () : ("NO_POL",))...],
                           Any[2, (npol === nothing ? () : (npol,))...],
                           fill("", npol === nothing ? 1 : 2))
    # a SYSTEM_TEMPERATURE-shaped table: one row per polarization column, `nothing` for a column the
    # file does not have at all, `Float32[]` for the zero-repeat (TFORM '0E') one Obit declares
    tbl(t1, t2) = StructArray((; TSYS_1 = [t1], (t2 === nothing ? (;) : (; TSYS_2 = [t2]))...))
    npol(t, h) = VLBIFiles._npol(t, h, "SYSTEM_TEMPERATURE", (:TSYS_2,))
    band = Float32[1, 2]

    # NO_POL is authoritative, and the two shapes it admits are the two shapes files come in
    @test npol(tbl(band, nothing), hdr(1)) == 1
    @test npol(tbl(band, band), hdr(2)) == 2
    # a zero-repeat *_2 column carries no values: that is a single-pol table declaring the column,
    # exactly what Obit's ASDM→FITS-IDI converter writes, and NO_POL=1 is consistent with it
    @test npol(tbl(band, Float32[]), hdr(1)) == 1

    # ...but column presence alone decides nothing, so every disagreement with NO_POL is an error
    @test_throws "NO_POL=2" npol(tbl(band, nothing), hdr(2))          # nothing to read from
    @test_throws "NO_POL=2" npol(tbl(band, Float32[]), hdr(2))        # ...nor from a zero-repeat column
    @test_throws "NO_POL=1" npol(tbl(band, band), hdr(1))             # a populated column it disowns

    # the keyword itself must be there and must name a polarization count
    @test_throws "no NO_POL" npol(tbl(band, nothing), hdr(nothing))
    @test_throws "NO_POL=0" npol(tbl(band, nothing), hdr(0))
    @test_throws "NO_POL=4" npol(tbl(band, band), hdr(4))

    # an empty table shows nothing about its columns' width, and then the keyword alone stands
    empt(t2) = StructArray((; TSYS_1 = Vector{Float32}[], (t2 ? (; TSYS_2 = Vector{Float32}[]) : (;))...))
    @test npol(empt(false), hdr(1)) == 1
    @test npol(empt(true), hdr(1)) == 1
    @test npol(empt(true), hdr(2)) == 2
    @test_throws "NO_POL=2" npol(empt(false), hdr(2))
end

@testitem "FITS-IDI single-polarization aux tables (NO_POL=1)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, UnitfulAstro, StaticArrays
    using VLBIFiles.FITSIO: FITS

    # the two-polarization control: every *_2 column is there, as it always was
    uv2 = VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits"))
    @test hasproperty(interferometer_model(uv2), :gdelay_2) && hasproperty(interferometer_model(uv2), :prate_2)
    @test hasproperty(model_comps(uv2), :clock_2)
    @test hasproperty(phase_cal(uv2), :freq_2) && hasproperty(phase_cal(uv2), :pcal_2)
    @test hasproperty(system_temperature(uv2), :tsys_2)
    @test hasproperty(gain_curve(uv2), :dpfu_2)

    # Single-polarization files declare NO_POL=1 in every auxiliary table and write the *_1 columns
    # alone — there is no *_2 column to read. Three real ones, covering all five per-polarization
    # readers: two single-pol difx2fits products (model tables) and one VLBA hardware-correlator VSOP
    # file (the instrumental ones).
    pl, pk, pv = testdata("astrogeo/leotest+1.5us.fits"), testdata("misc/K08161.0.FITS"),
                 testdata("vsop/v050c.fits.1-8")
    if !isfile(pl) || !isfile(pk) || !isfile(pv)
        @info "Skipping single-polarization aux-table test, files not found in: $(testdata())"
    else
        # ── leotest+1.5us (DiFX, 16 bands, RR only): the model tables ────────────────────────────
        uv = VLBI.load(VLBI.UVData, pl)
        @test uv.header.stokes == [:RR]
        imod = interferometer_model(uv)
        @test length(imod) == 12
        @test propertynames(imod) == (:time, :interval, :source_rawid, :antenna_no,
            :gdelay_1, :grate_1, :pdelay_1, :prate_1)
        @test !hasproperty(imod, :gdelay_2) && !hasproperty(imod, :prate_2)
        @test imod.time[1] == DateTime("2011-05-10T13:04:00")
        @test imod.interval[1] ≈ 120u"s"  rtol=1e-6
        @test eltype(imod.gdelay_1) == SVector{6,Float64} && eltype(imod.pdelay_1) == SMatrix{6,16,Float64,96}
        @test imod.gdelay_1[1][1] == -0.013831706927609379
        # the phase-delay polynomial is still the group-delay one scaled by the band frequency
        ν = ustrip.(u"Hz", band_frequencies(uv))
        @test all(r -> all(b -> r.pdelay_1[:, b] ≈ r.gdelay_1 .* ν[b], eachindex(ν)), imod)

        mc = model_comps(uv)
        @test length(mc) == 12
        @test propertynames(mc) == (:time, :source_rawid, :antenna_no, :atmos, :datmos,
            :gdelay, :grate, :clock_1, :dclock_1)
        @test !hasproperty(mc, :clock_2)
        @test mc.atmos[1] ≈ 1.1563606613748126e-8u"s" && mc.gdelay[1] ≈ -0.013830658377615993u"s"
        @test mc.clock_1[1] ≈ 1.05e-6u"s"

        # a table with no rows at all is still single-polarization, and says so the same way
        ts = system_temperature(uv)
        @test isempty(ts) && !hasproperty(ts, :tsys_2)

        # ── K08161.0 (DiFX, 16 bands, RR only) ───────────────────────────────────────────────────
        uvk = VLBI.load(VLBI.UVData, pk)
        @test length(interferometer_model(uvk)) == 4 && !hasproperty(interferometer_model(uvk), :gdelay_2)
        mck = model_comps(uvk)
        @test length(mck) == 4 && !hasproperty(mck, :clock_2)
        @test mck.time[1] == DateTime("2008-06-09T07:00:00")
        @test mck.atmos[1] ≈ 1.2618856429456137e-8u"s" && mck.clock_1[1] ≈ 2.6321200000001123e-5u"s"
        gck = gain_curve(uvk)
        @test isempty(gck) && !hasproperty(gck, :dpfu_2)

        # ── v050c (VSOP, VLBA hardware correlator, 2 bands, LL only): the instrumental tables ────
        uvv = VLBI.load(VLBI.UVData, pv)
        @test uvv.header.stokes == [:LL]
        pc = phase_cal(uvv)
        @test length(pc) == 2
        @test propertynames(pc) == (:time, :interval, :source_rawid, :antenna_no, :freq_1, :pcal_1, :cable_cal)
        @test !hasproperty(pc, :freq_2) && !hasproperty(pc, :pcal_2)
        @test pc.time[1] == DateTime("1999-04-01T20:01:19.766")
        @test pc.antenna_no == [1, 3]
        @test eltype(pc.pcal_1) == SMatrix{3,2,ComplexF32,6}
        # 3 tones per band; band 1 is not even monotonic in tone frequency, which is harmless here —
        # both bands are upper sideband, so no band is classified or transformed at all
        @test all(fw -> fw.sideband == 1, uvv.freq_windows)
        @test VLBIFiles._lsb_bands(uvv, 2) === nothing
        @test pc.freq_1[1] ≈ [4.801 4.817; 4.813 4.829; 4.802 4.818]u"GHz"
        @test pc.cable_cal[1] ≈ 7.42640869140625e-10u"s"
        FITS(pv) do f
            hdu = f["PHASE-CAL"]
            fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
            @test all((1, 2)) do k
                ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 3, 2) &&
                    pc.pcal_1[k] == complex.(reshape(re[:, k], 3, 2), reshape(im[:, k], 3, 2))
            end
        end

        tsv = system_temperature(uvv)
        @test length(tsv) == 6 && !hasproperty(tsv, :tsys_2)
        @test propertynames(tsv) == (:time, :interval, :source_rawid, :antenna_no, :tsys_1)
        @test tsv.tsys_1[1] ≈ [56.566113, 58.806274]u"K"  rtol=1e-6

        gcv = gain_curve(uvv)
        @test length(gcv) == 4 && !hasproperty(gcv, :dpfu_2) && !hasproperty(gcv, :nterm_2)
        @test gcv.antenna_no == [1, 2, 3, 6]   # BR, HN, NL and SC: the stations with a curve
        @test gcv.dpfu_1[1] ≈ fill(0.128, 2)u"K/Jy"  rtol=1e-6
        @test gcv.nterm_1[1] == fill(1, 2) && gcv.gain_1[1][:, 1] == [1, 0, 0, 0, 0, 0]
    end
end

@testitem "CORRVERS parsing (unit)" begin
    v = VLBIFiles._difx_version
    # the five real files this reader is checked against
    @test v("DIFX-2.0.1") == v"2.0.1"        # BL178AC
    @test v("DIFX-2.1") == v"2.1"            # BL178AL, BL178AT, BD152IE — the release that fixed both bugs
    @test v("DiFX-1.5.4") == v"1.5.4"        # V389B — difx2fits of that era spelled it this way
    @test v("DIFX-2.8.1") == v"2.8.1"        # BL286BC, a track too large to publish
    @test v("DIFX-2.9.0") == v"2.9.0"        # BK255AQ
    # spelling variants of the same thing
    @test v("difx-2.5.2") == v("DIFX_2.5.2") == v("DIFX 2.5.2") == v("2.5.2") == v("v2.5.2") == v"2.5.2"
    @test v("  DIFX-2.6  ") == v"2.6"
    # strings that name no release: a hard error where it matters, never a guess
    @test v("DIFX-trunk") === nothing
    @test v("DIFX-DEVEL") === nothing
    @test v("unknown") === nothing
    @test v("DIFX-2.5.2-rc1") === nothing
    @test v(nothing) === nothing             # no CORRVERS card at all (hardware correlators)
    # a branch names no release either, but is recognized as the writer it is
    ra = VLBIFiles._is_difx_ra
    @test v("DiFX-ra") === nothing && ra("DiFX-ra") && ra("DIFX-RA") && ra(" difx_ra ")
    @test !ra(nothing) && !ra("DIFX-trunk") && !ra("DIFX-2.0.1") && !ra("DiFX-radio")
    # the gate itself: the DiFX 2.1 release fixed both PHASE-CAL bugs
    @test v("DIFX-2.0.1") < v"2.1" && v("DiFX-1.5.4") < v"2.1"
    @test v("DIFX-2.1") ≥ v"2.1" && v("DIFX-2.8.1") ≥ v"2.1"
end

@testitem "PHASE-CAL sideband classification (unit)" begin
    using StaticArrays

    # PC_FREQ rows of a 2-band file: band 1 is USB and always ascends, band 2 is the one under test.
    # SMatrix is column-major, i.e. [tone, band].
    row(a, b) = SMatrix{2,2,Float64}(1.0e9, 1.1e9, a, b)
    ops(lsb, rows, corrvers) = VLBIFiles._tone_sideband_ops(lsb, rows, corrvers, "PC_FREQ_1")
    asc, desc = [row(2.0e9, 2.1e9)], [row(2.1e9, 2.0e9)]

    # all-USB files: the fast path, whatever the writer
    @test ops(nothing, asc, "DIFX-2.0.1") === nothing
    @test ops(nothing, asc, nothing) === nothing
    @test ops([false, false], asc, nothing) == [:none, :none]     # no LSB band ⇒ no version needed
    @test ops([false, true], SMatrix{2,2,Float64}[], nothing) === nothing   # no rows to classify

    # descending PC_FREQ: the classic (AIPS PCCOR) convention — values conjugated, and freq reversed
    # along with them. Independent of the writer version, which such files need not carry.
    @test ops([false, true], desc, nothing) == [:none, :both]
    @test ops([false, true], desc, "DIFX-2.0.1") == [:none, :both]
    @test ops([false, true], desc, "DIFX-2.8.1") == [:none, :both]

    # ascending PC_FREQ: the difx2fits classes, separated by the DiFX 2.1 fixes and nothing else
    @test ops([false, true], asc, "DIFX-2.0.1") == [:none, :values]   # the tone-order + sign bugs
    @test ops([false, true], asc, "DiFX-1.5.4") == [:none, :values]
    @test ops([false, true], asc, "DIFX-2.1") == [:none, :none]       # fixed: the table is clean
    @test ops([false, true], asc, "DIFX-2.1.1") == [:none, :none]
    @test ops([false, true], asc, "DIFX-2.8.1") == [:none, :none]

    # the RadioAstron branch names no release but is a known writer, of the pre-2.1 class
    @test ops([false, true], asc, "DiFX-ra") == [:none, :values]
    @test ops([false, true], asc, "DIFX-RA") == [:none, :values]
    @test ops([false, true], desc, "DiFX-ra") == [:none, :both]   # its ordering still decides first

    # a band with a SINGLE tone has no ordering to read at all: the classic convention's descending
    # PC_FREQ can never show up in it, so no file of that shape can pin the phase sense — such a band
    # is returned untransformed, loudly, rather than refused for a version it could never be told by
    one = [SMatrix{1,2,Float64}(1.0e9, 2.0e9)]
    @test (@test_warn "single tone" ops([false, true], one, nothing)) == [:none, :none]
    @test (@test_warn "single tone" ops([false, true], one, "DIFX-trunk")) == [:none, :none]
    @test ops([false, true], one, "DIFX-2.0.1") == [:none, :values]   # a writer that IS named decides
    @test ops([false, true], one, "DIFX-2.8.1") == [:none, :none]

    # ...and an ascending band whose writer is unknown is a hard error, not a coin flip
    @test_throws "does not identify its correlator version" ops([false, true], asc, nothing)
    @test_throws "no CORRVERS HISTORY card" ops([false, true], asc, nothing)
    @test_throws "CORRVERS = DIFX-trunk names no release" ops([false, true], asc, "DIFX-trunk")

    # a band that is neither strictly ascending nor strictly descending belongs to no class
    @test_throws "cannot be resolved" ops([false, true], [row(2.0e9, 2.0e9)], "DIFX-2.0.1")
    @test_throws "cannot be resolved" ops([false, true],
        [SMatrix{3,2,Float64}(1e9, 1.1e9, 1.2e9, 2.0e9, 2.2e9, 2.1e9)], "DIFX-2.0.1")
    # ...nor does one whose order flips from row to row
    @test_throws "not consistently monotonic" ops([false, true], [asc[1], desc[1]], "DIFX-2.0.1")

    # NaN-padded tone axis: an error exactly when the band gets reversed, since the padding sits at
    # the start of the axis and reversing would pair the tones with the wrong frequencies
    nanasc = [SMatrix{2,2,Float64}(1.0e9, 1.1e9, NaN, 2.1e9)]
    nandesc = [SMatrix{3,2,Float64}(1e9, 1.1e9, 1.2e9, NaN, 2.1e9, 2.0e9)]
    @test_throws "NaN-padded" ops([false, true], nanasc, "DIFX-2.0.1")
    @test_throws "NaN-padded" ops([false, true], nandesc, nothing)
    @test ops([false, true], nanasc, "DIFX-2.8.1") == [:none, :none]   # nothing moves, nothing to check
end

@testitem "PHASE-CAL sideband transforms (unit)" begin
    using StaticArrays

    # [tone, band] phasors of a 2-band file, band 2 lower-sideband: whichever class it belongs to, the
    # values end up conjugated AND reversed in tone order. The tone-pair delay is therefore untouched
    # and the band-centre phase is negated.
    m = SMatrix{2,2,ComplexF32}(cis(0.3f0), cis(1.1f0), cis(-0.4f0), cis(0.9f0))
    @test VLBIFiles._tones_to_sky(m, nothing) === m
    @test VLBIFiles._tones_to_sky(m, [:none, :none]) === m
    f = VLBIFiles._tones_to_sky(m, [:none, :values])
    @test VLBIFiles._tones_to_sky(m, [:none, :both]) === f    # both classes move the values alike
    @test f[:, 1] == m[:, 1]                                  # USB band untouched
    @test f[:, 2] == conj.(reverse(m[:, 2]))                  # LSB band conjugated and reversed
    pairdelay(x) = rem(angle(x[2]) - angle(x[1]), 2π, RoundNearest)
    midphase(x) = rem(angle(x[1]) + pairdelay(x) / 2, 2π, RoundNearest)
    @test pairdelay(f[:, 2]) ≈ pairdelay(m[:, 2])  rtol=1e-6  # the tone-pair delay is unchanged...
    @test midphase(f[:, 2]) ≈ -midphase(m[:, 2])   rtol=1e-6  # ...and the band-centre phase negated

    # PC_FREQ moves only for the classic (`:both`) class, which writes the band descending
    fr = SMatrix{2,2,Float64}(1.0e9, 1.1e9, 2.1e9, 2.0e9)
    @test VLBIFiles._tonefreqs_to_sky(fr, nothing) === fr
    @test VLBIFiles._tonefreqs_to_sky(fr, [:none, :values]) === fr       # already ascending there
    fs = VLBIFiles._tonefreqs_to_sky(fr, [:none, :both])
    @test fs[:, 1] == fr[:, 1] && fs[:, 2] == reverse(fr[:, 2]) && issorted(fs[:, 2])

    # the returned-table invariant of the classic class: `freq[:, b]` ascends and `pcal[t, b]` is
    # still the (conjugated) phasor of `freq[t, b]` it was paired with on disk
    vs = VLBIFiles._tones_to_sky(m, [:none, :both])
    @test all(t -> fs[t, 2] == fr[3 - t, 2] && vs[t, 2] == conj(m[3 - t, 2]), 1:2)
end

@testitem "FITS-IDI lower-sideband acceptance (BL178AC)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, Statistics, AxisKeys
    using VLBIFiles.FITSIO: FITS

    # the published excerpt keeps this scan and every auxiliary table verbatim, so every assertion
    # below holds on it exactly as on the 5.9 GB original it was cut from
    p = testdata("vlba-difx/VLBA_BL178AC_bl178ac_BIN0_SRC0_0_111228T171125.excerpt.idifits")
    if !isfile(p)
        @info "Skipping BL178AC lower-sideband acceptance test, file not found: $p"
    else
        uv = VLBI.load(VLBI.UVData, p)
        # VLBA 15 GHz, 8 IFs alternating LSB/USB, 16 channels × 0.5 MHz
        @test map(fw -> fw.sideband, uv.freq_windows) == Int8[-1, 1, -1, 1, -1, 1, -1, 1]
        nchan = 16
        wt = VLBIFiles.uvtable_wide(uv)

        # scan 4 of the session (3C84 = 0316+413), baseline KP–LA, RR
        t1, t2 = DateTime("2011-12-12T02:09:30"), DateTime("2011-12-12T02:12:44")
        ix = findall(i -> t1 ≤ wt.datetime[i] ≤ t2 &&
                          Set(wt.baseline[i].antennas) == Set((:KP, :LA)), eachindex(wt))
        @test !isempty(ix)
        s = findfirst(==(:RR), uv.header.stokes)
        vis = [[wt.visibility[i][s, k] for k in 1:8nchan] for i in ix]
        freqs = axiskeys(wt.visibility[ix[1]], :freq)
        # per-IF delay from the adjacent-channel phase step, channels in ascending sky frequency
        delays = map(1:8) do b
            ks = collect((b - 1) * nchan + 1 : b * nchan)
            ks = ks[sortperm(freqs[ks])]
            acc = sum(v -> sum(j -> conj(v[ks[j]]) * v[ks[j + 1]], 1:nchan-1), vis)
            angle(acc) / (2π * ustrip(u"Hz", freqs[ks[2]] - freqs[ks[1]])) * 1e9
        end
        # ONE physical delay: all 8 IFs agree in sign and magnitude (the overall sign is that of the
        # file's baseline orientation). Before the sideband conjugation the four LSB IFs read
        # −90…−108 ns against the USB IFs' +82…+106 ns — one delay with two signs.
        @test allequal(sign.(delays))
        @test all(d -> 80 < abs(d) < 110, delays)
        @test 90 < abs(median(delays)) < 105

        # the tone phasors are on the same convention: a station's instrumental phase wander is common
        # to its whole comb, so the per-IF tone phases of one station correlate POSITIVELY across
        # sidebands (they correlated −0.97 before `_tones_to_sky`)
        pc = phase_cal(uv)
        # DIFX-2.0.1: ascending PC_FREQ, but values conjugated and in reversed tone order (the two
        # difx2fits bugs DiFX 2.1 fixed) — the `:values` class, which leaves PC_FREQ alone
        @test VLBIFiles._corrvers(uv) == "DIFX-2.0.1"
        @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 8), pc.freq_1, "DIFX-2.0.1", "PC_FREQ_1") ==
              [:values, :none, :values, :none, :values, :none, :values, :none]
        @test all(m -> issorted(m[:, 1]) && issorted(m[:, 2]), pc.freq_1)   # ascending in every band
        @test pc.freq_1 == pc.freq_2
        FITS(p) do f
            hdu = f["PHASE-CAL"]
            fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
            @test all((1, 2, 9000, length(pc))) do k
                raw = complex.(reshape(re[:, k], 2, 8), reshape(im[:, k], 2, 8))
                ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 8) &&            # PC_FREQ verbatim
                    pc.pcal_1[k][:, 2:2:8] == raw[:, 2:2:8] &&                        # USB bands verbatim
                    pc.pcal_1[k][:, 1:2:7] == conj.(raw[[2, 1], 1:2:7])               # LSB conj + reversed
            end
        end
        ks = findall(==(1), pc.antenna_no)
        wrapπ(x) = rem(x, 2π, RoundNearest)
        φ = [(z1 = pc.pcal_1[k][1, b]; z2 = pc.pcal_1[k][2, b];
              wrapπ(angle(z1) + wrapπ(angle(z2) - angle(z1)) / 2)) for k in ks, b in 1:8]
        δ = reduce(hcat, [wrapπ.(φ[:, b] .- angle(sum(cis, φ[:, b]))) for b in 1:8])
        @test all(b -> cor(δ[:, b], δ[:, b + 1]) > 0.9, 1:2:7)     # LSB vs USB of the same BBC pair
    end
end

@testitem "FITS-IDI lower-sideband acceptance, DiFX 2.1 (BL178AL)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, Statistics, AxisKeys
    using VLBIFiles.FITSIO: FITS

    # The other half of the DiFX 2.1 story, and the reason the version gate exists. BL178AL is the
    # SAME experiment and setup as BL178AC (MOJAVE, VLBA 15 GHz, 8 IFs alternating LSB/USB, 16×0.5 MHz)
    # correlated six months later with DiFX 2.1 instead of 2.0.1 — so the two files differ in the
    # writer and in nothing else. And they come out on OPPOSITE conventions:
    #
    #   UV_DATA    both baseband — the LSB visibilities need conjugating, as on every writer
    #   PHASE-CAL  BL178AC conjugated + tone-reversed (`:values`), BL178AL clean (`:none`)
    #
    # No property of the PHASE-CAL table separates the two: both write ascending PC_FREQ, and both
    # give the same tone-pair delays (the DiFX ≤ 2.0.1 pair of bugs cancels in that statistic). Only
    # the tone PHASE tells them apart, and only against the other sideband — which is what the
    # correlation test below measures, coming out at the exact mirror of BL178AC's.
    # as for BL178AC: the excerpt carries the whole scan and every table verbatim, so the
    # assertions read the same values as on the 5.0 GB original
    p = testdata("vlba-difx/VLBA_BL178AL_bl178al_BIN0_SRC0_0_120712T141309.excerpt.idifits")
    if !isfile(p)
        @info "Skipping BL178AL DiFX 2.1 lower-sideband acceptance test, file not found: $p"
    else
        uv = VLBI.load(VLBI.UVData, p)
        @test map(fw -> fw.sideband, uv.freq_windows) == Int8[-1, 1, -1, 1, -1, 1, -1, 1]
        @test VLBIFiles._corrvers(uv) == "DIFX-2.1"
        nchan = 16

        # ── PHASE-CAL: nothing is transformed, and the file is returned verbatim ──────────────────
        pc = phase_cal(uv)
        @test length(pc) == 16751
        @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 8), pc.freq_1, "DIFX-2.1", "PC_FREQ_1") ==
              fill(:none, 8)                                        # every band, LSB ones included
        @test all(m -> issorted(m[:, 1]) && issorted(m[:, 2]), pc.freq_1)   # ascending as written
        @test pc.freq_1 == pc.freq_2
        FITS(p) do f
            hdu = f["PHASE-CAL"]
            fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
            @test all((1, 2, 9000, length(pc))) do k
                ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 8) &&
                    pc.pcal_1[k] == complex.(reshape(re[:, k], 2, 8), reshape(im[:, k], 2, 8))
            end
        end

        # ...and that verbatim table is already the physical one. Same statistic as on BL178AC — a
        # station's instrumental phase wander is common to its whole comb, so the per-IF band-centre
        # tone phases must correlate POSITIVELY across sidebands — over every antenna and every IF
        # pair, since single IFs do drop out (BR's IF 7 here). Measured: LSB–USB pairs +0.994 (median
        # of 144), 97 % positive. Conjugating the LSB tones, as the reader did unconditionally before
        # the version gate, gives exactly −0.994 — this is the assertion that revert breaks.
        wrapπ(x) = rem(x, 2π, RoundNearest)
        sb = map(fw -> fw.sideband, uv.freq_windows)
        same, cross = Float64[], Float64[]
        for ant in unique(pc.antenna_no)
            ks = findall(==(ant), pc.antenna_no)
            length(ks) < 30 && continue
            φ = [(z1 = pc.pcal_1[k][1, b]; z2 = pc.pcal_1[k][2, b];
                  wrapπ(angle(z1) + wrapπ(angle(z2) - angle(z1)) / 2)) for k in ks, b in 1:8]
            δ = reduce(hcat, [wrapπ.(φ[:, b] .- angle(sum(cis, φ[:, b]))) for b in 1:8])
            for i in 1:8, j in i+1:8
                push!(sb[i] == sb[j] ? same : cross, cor(δ[:, i], δ[:, j]))
            end
        end
        @test length(cross) == 144 && length(same) == 108
        @test median(cross) > 0.9 && mean(>(0), cross) > 0.95
        # the same-sideband pairs are the control: no transform can touch them, so they stay +0.994
        # whichever convention the reader picks, and they show the +0.994 above is not a fluke of the
        # statistic itself
        @test median(same) > 0.9 && mean(>(0), same) > 0.95

        # ── UV_DATA: unaffected by all of the above, still baseband, still conjugated at read ─────
        @test VLBIFiles._sideband_imsign(uv.freq_windows) ==
              repeat(Int8[-1, 1], inner=nchan, outer=4)
        wt = VLBIFiles.uvtable_wide(uv)
        # 0923+392 (4C 39.25), the strongest scan of the session, baseline FD–LA, RR
        t1, t2 = DateTime("2012-06-25T23:31:14"), DateTime("2012-06-25T23:36:00")
        ix = findall(i -> t1 ≤ wt.datetime[i] ≤ t2 &&
                          Set(wt.baseline[i].antennas) == Set((:FD, :LA)), eachindex(wt))
        @test length(ix) == 111
        s = findfirst(==(:RR), uv.header.stokes)
        freqs = axiskeys(wt.visibility[ix[1]], :freq)
        delays = map(1:8) do b
            ks = collect((b - 1) * nchan + 1 : b * nchan)
            ks = ks[sortperm(freqs[ks])]
            acc = sum(i -> sum(j -> conj(wt.visibility[i][s, ks[j]]) * wt.visibility[i][s, ks[j + 1]],
                               1:nchan-1), ix)
            angle(acc) / (2π * ustrip(u"Hz", freqs[ks[2]] - freqs[ks[1]])) * 1e9
        end
        # ONE physical delay across all 8 IFs: −79.6, −78.9, −51.2, −37.9, −51.2, −53.6, −57.4, −55.9 ns.
        # In the file the four LSB IFs carry the first, third, fifth and seventh of those with the sign
        # flipped (+79.6, +51.2, +51.2, +57.4) — one delay with two signs until the conjugation.
        @test allequal(sign.(delays))
        @test all(d -> 35 < abs(d) < 85, delays)
        @test 50 < abs(median(delays)) < 60
    end
end

@testitem "PHASE-CAL single-tone lower-sideband bands (bw089)" tags=[:external_data] setup=[TestData] begin
    using Unitful, StaticArrays
    using VLBIFiles.FITSIO: FITS

    # VLBA hardware correlator (FXCORVER 4.22, no CORRVERS card) with lower-sideband bands and a
    # PHASE-CAL table of ONE tone per band. With one tone there is no tone order to read, so AIPS
    # PCCOR's descending-PC_FREQ detector can physically never fire and nothing in the file — nor in
    # any file of this shape — can pin the phase sense. The values are returned as they are on disk,
    # with a warning saying so, instead of the version error a one-tone file could never answer.
    p = testdata("astrogeo/2008_05_04_bw089_03.fits")
    if !isfile(p)
        @info "Skipping bw089 single-tone PHASE-CAL test, file not found: $p"
    else
        uv = VLBI.load(VLBI.UVData, p)
        @test map(fw -> fw.sideband, uv.freq_windows) == Int8[-1, 1, -1, 1]
        @test VLBIFiles._corrvers(uv) === nothing
        pc = @test_warn "single tone" phase_cal(uv)
        @test length(pc) == 9                       # 9 antennas x 1 record
        @test eltype(pc.pcal_1) == SMatrix{1,4,ComplexF32,4}
        @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 4), pc.freq_1, nothing, "PC_FREQ_1") ==
              [:none, :none, :none, :none]
        FITS(p) do f
            hdu = f["PHASE-CAL"]
            fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
            fq2, re2, im2 = read(hdu, "PC_FREQ_2"), read(hdu, "PC_REAL_2"), read(hdu, "PC_IMAG_2")
            @test all(1:length(pc)) do k         # every value verbatim, LSB bands included
                ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 1, 4) &&
                    ustrip.(u"Hz", pc.freq_2[k]) == reshape(fq2[:, k], 1, 4) &&
                    pc.pcal_1[k] == complex.(reshape(re[:, k], 1, 4), reshape(im[:, k], 1, 4)) &&
                    pc.pcal_2[k] == complex.(reshape(re2[:, k], 1, 4), reshape(im2[:, k], 1, 4))
            end
        end
    end
end

@testitem "PHASE-CAL DiFX-ra writer (raes03v)" tags=[:external_data] setup=[TestData] begin
    using Unitful, Statistics, StaticArrays
    using VLBIFiles.FITSIO: FITS

    # `CORRVERS = DiFX-ra` is the RadioAstron branch of DiFX: it names no release, so the version gate
    # used to refuse its lower-sideband PHASE-CAL bands outright. The branch forked before the DiFX 2.1
    # fixes of 2012-05 and did not carry them, which this file (correlated 2012-12) shows directly —
    # see `_tone_sideband_ops` for the statistics. It is therefore the DiFX ≤ 2.0.1 class, `:values`.
    p = testdata("astrogeo/2012_04_17_raes03v_C_01.excerpt.fits")
    if !isfile(p)
        @info "Skipping DiFX-ra PHASE-CAL test, file not found: $p"
    else
        uv = VLBI.load(VLBI.UVData, p)
        @test map(fw -> fw.sideband, uv.freq_windows) == Int8[-1, 1]
        @test VLBIFiles._corrvers(uv) == "DiFX-ra"
        @test VLBIFiles._difx_version("DiFX-ra") === nothing      # it names no release, and never will
        pc = phase_cal(uv)
        @test length(pc) == 371
        @test eltype(pc.pcal_1) == SMatrix{2,2,ComplexF32,4}
        @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 2), pc.freq_1, "DiFX-ra", "PC_FREQ_1") ==
              [:values, :none]
        @test all(m -> issorted(m[:, 1]) && issorted(m[:, 2]), pc.freq_1)   # ascending in every band
        @test pc.freq_1 == pc.freq_2
        FITS(p) do f
            hdu = f["PHASE-CAL"]
            fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
            @test all((1, 2, 200, length(pc))) do k
                raw = complex.(reshape(re[:, k], 2, 2), reshape(im[:, k], 2, 2))
                ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 2) &&   # PC_FREQ verbatim
                    pc.pcal_1[k][:, 2] == raw[:, 2] &&                       # the USB band verbatim
                    pc.pcal_1[k][:, 1] == conj.(raw[[2, 1], 1])              # LSB conj + reversed
            end
        end

        # the acceptance statistic: a station's instrumental phase wander is common to its whole comb,
        # so the band-centre tone phases of one station must correlate POSITIVELY across the sidebands.
        # As stored they correlate −0.941; only conjugating the LSB band (which `:values` does) turns
        # that around, and the tone-order half of the transform is what keeps the tone-pair delay put.
        wrapπ(x) = rem(x, 2π, RoundNearest)
        midphase(z1, z2) = wrapπ(angle(z1) + wrapπ(angle(z2) - angle(z1)) / 2)
        cors = map(Iterators.product(unique(pc.antenna_no), (pc.pcal_1, pc.pcal_2))) do (a, vals)
            ks = findall(==(a), pc.antenna_no)
            φ = [midphase(vals[k][1, b], vals[k][2, b]) for k in ks, b in 1:2]
            δ = reduce(hcat, [wrapπ.(φ[:, b] .- angle(sum(cis, φ[:, b]))) for b in 1:2])
            cor(δ[:, 1], δ[:, 2])
        end
        @test length(cors) == 8 && all(>(0), cors) && median(cors) > 0.9
    end
end

@testitem "PHASE-CAL all-upper-sideband fast path (BD152IE)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, StaticArrays
    using VLBIFiles.FITSIO: FITS

    # DIFX-2.1 is the first release carrying the 2012-05 sideband fixes, and it already labels every
    # band upper-sideband: nothing is classified, nothing moves, both polarizations come off disk
    # exactly as they are stored.
    p = testdata("astrogeo/VLBA_BD152IE_gatedie_BIN0_SRC0_0_121231T205433.excerpt.idifits")
    uv = VLBI.load(VLBI.UVData, p)
    @test map(fw -> fw.sideband, uv.freq_windows) == Int8[1, 1, 1, 1]
    @test VLBIFiles._corrvers(uv) == "DIFX-2.1" && VLBIFiles._difx_version("DIFX-2.1") ≥ v"2.1"
    pc = phase_cal(uv)
    @test length(pc) == 599
    @test pc.time[1] == DateTime("2012-12-13T12:44:38.996")
    @test eltype(pc.pcal_1) == SMatrix{2,4,ComplexF32,8} && eltype(pc.pcal_2) == SMatrix{2,4,ComplexF32,8}
    @test VLBIFiles._lsb_bands(uv, 4) === nothing
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 4), pc.freq_1, "DIFX-2.1", "PC_FREQ_1") === nothing
    FITS(p) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        fq2, re2, im2 = read(hdu, "PC_FREQ_2"), read(hdu, "PC_REAL_2"), read(hdu, "PC_IMAG_2")
        @test all((1, 2, 300, length(pc))) do k
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 4) &&
                ustrip.(u"Hz", pc.freq_2[k]) == reshape(fq2[:, k], 2, 4) &&
                pc.pcal_1[k] == complex.(reshape(re[:, k], 2, 4), reshape(im[:, k], 2, 4)) &&
                pc.pcal_2[k] == complex.(reshape(re2[:, k], 2, 4), reshape(im2[:, k], 2, 4))
        end
    end

    # difx2fits writes one ANTENNA block per correlator job: 50 rows here, 10 antennas over 5 jobs.
    # The blocks agree on everything `AntArray` takes from them (src/uvdata.jl), so they collapse to
    # one antenna each instead of erroring on a time-dependent antenna.
    FITS(p) do f
        @test length(read(f["ANTENNA"], "ANNAME")) == 50
    end
    ants = only(uv.ant_arrays).antennas
    @test length(ants) == 10 && sort(collect(keys(ants))) == 1:10
    @test all(a -> a.poltypes == (:R, :L), ants)
    @test all(a -> a.feed_offsets == (0.0, 0.0), ants)
end

@testitem "FITS-IDI LBA file, no PHASE-CAL table (V389B)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful

    # DiFX 1.5.4 with a lower-sideband band, but no PHASE-CAL table at all: nothing to classify, and
    # the missing-table error is the same as it ever was. Its UV_DATA LSB band is all zeros, so only
    # the metadata is worth asserting here.
    p = testdata("misc/V389B.0.excerpt.FITS")
    uv = VLBI.load(VLBI.UVData, p)
    @test map(fw -> fw.sideband, uv.freq_windows) == Int8[1, -1]
    @test map(fw -> fw.freq, uv.freq_windows) == Float32[1.368e9, 1.432e9]u"Hz"
    # difx2fits of that era spelled the version 'DiFX-1.5.4' — the parser must still place it
    # below the DiFX 2.1 fixes, which is what makes a PHASE-CAL band of such a file `:values`
    @test VLBIFiles._corrvers(uv) == "DiFX-1.5.4"
    @test VLBIFiles._difx_version(VLBIFiles._corrvers(uv)) == v"1.5.4" < v"2.1"
    @test_throws "No PHASE-CAL table" phase_cal(uv)
    @test length(interferometer_model(uv)) > 0    # the tables it does have still read
end

@testitem "UVFITS FQ sign conventions (real files)" tags=[:external_data] setup=[TestData] begin
    using Unitful

    # AIPS TABFQ: an IF descends iff CH WIDTH < 0 or SIDEBAND < 0 -- AIPS itself always writes
    # SIDEBAND = +1 and keeps the direction in the sign of CH WIDTH. These real files cover the
    # combinations. Three of them were too large to publish whole, so the test-data repository
    # carries `.excerpt` copies: fewer visibility groups, every table (`AIPS FQ` included) verbatim,
    # which is all these assertions read.
    function withfile(f, rel)
        p = testdata(rel)
        if isfile(p)
            f(p)
        else
            @info "Skipping FQ sign convention test, file not found: $p"
        end
    end

    # GMRT GVFITS, lower sideband: CH WIDTH = -125000, TOTAL BANDWIDTH = +1.6e7, SIDEBAND = +1.
    # Reference axis from AIPS TABFQ (casacore and pyuvdata agree): step -125000 Hz.
    withfile("misc/05BBA01_VENUS22.LTA_LL.1FITS.excerpt.fits") do p
        fw = only(VLBI.load(VLBI.UVData, p).freq_windows)
        @test fw.sideband == -1
        @test fw.nchan == 128
        @test fw.width == 1.6f7u"Hz"
        frq = VLBIFiles.frequencies(fw)
        @test frq[1] == 243937500u"Hz"
        @test frq[end] == 228062500u"Hz"
        @test issorted(frq, rev=true)
    end

    # ...and its ascending twin from the same observation: unchanged by the sign rule.
    withfile("misc/05BBA01_VENUS22.LTB_LL.1FITS.excerpt.fits") do p
        fw = only(VLBI.load(VLBI.UVData, p).freq_windows)
        @test fw.sideband == 1
        @test fw.nchan == 128
        frq = VLBIFiles.frequencies(fw)
        @test frq[1] == 244062500u"Hz"
        @test frq[end] == 259937500u"Hz"
        @test issorted(frq)
    end

    # SMA MIR: CH WIDTH < 0 and TOTAL BANDWIDTH < 0 and SIDEBAND = -1. The negative total bandwidth
    # used to give a negative nchan and throw from `frequencies`.
    withfile("misc/sma_masses/Per35.SWARM.1.3mm.s1.lsb.1.151006.uvfits") do p
        fw = only(VLBI.load(VLBI.UVData, p).freq_windows)
        @test fw.sideband == -1
        @test fw.nchan == 1024
        @test fw.width == 1.664f9u"Hz"
        frq = VLBIFiles.frequencies(fw)
        @test issorted(frq, rev=true)
        @test frq[1] - frq[end] ≈ fw.width * (fw.nchan - 1) / fw.nchan
    end
    withfile("misc/sma_masses/SVS13C.sub.SWARM.lsb.s3.170127.excerpt.uvfits") do p
        fw = only(VLBI.load(VLBI.UVData, p).freq_windows)
        @test fw.sideband == -1
        @test fw.nchan == 16384
        @test issorted(VLBIFiles.frequencies(fw), rev=true)
    end

    # CARMA via casacore: CH WIDTH < 0, SIDEBAND = -1, TOTAL BANDWIDTH > 0. Already read as descending
    # before the fix -- the rule is OR, not XOR, so it must stay descending.
    withfile("misc/mirsplit.excerpt.UVFITS") do p
        fws = VLBI.load(VLBI.UVData, p).freq_windows
        @test length(fws) == 16
        @test all(fw -> fw.sideband == -1 && fw.nchan == 39, fws)
        @test all(fw -> issorted(VLBIFiles.frequencies(fw), rev=true), fws)
    end
end

@testitem "FITS-IDI zero-based COMPLEX axis (JIVE)" tags=[:external_data] setup=[TestData] begin
    using Unitful, Statistics, AxisKeys
    using VLBIFiles.FITSIO: FITS, read_header

    # JIVE writes the UV_DATA COMPLEX axis 0-based -- CTYPE1='COMPLEX', MAXIS1=3, CRVAL1=0, CDELT1=1,
    # CRPIX1=1, i.e. coordinate values 0,1,2 -- where VLBA/DiFX writes CRVAL1=1 (values 1,2,3). Memo 114
    # fixes the ELEMENT ORDER of that axis (real, imaginary, weight), not its coordinate numbering, so
    # the components are identified by position; AIPS FITLD reads both spellings the same way. Both
    # files below are real observations from the EVN archive and cover the two JIVE correlators.
    pn, pe = testdata("jive/n09q2_1_1-shortened.IDI1"), testdata("jive/ep075f_WSRT.IDI1")
    if !isfile(pn) || !isfile(pe)
        @info "Skipping JIVE zero-based COMPLEX axis test, files not found in: $(testdata("jive"))"
    else
        # ── SFXC (EVN, 43 GHz, 8 bands x 16 channels, LL only): the plain reading test ────────────
        uv = VLBI.load(VLBI.UVData, pn)
        @test uv.header.stokes == [:LL]
        @test map(fw -> fw.sideband, uv.freq_windows) == fill(Int8(1), 8)
        wt = VLBIFiles.uvtable_wide(uv)
        @test length(wt) == 1062
        vis = [wt.visibility[i][1, k] for i in eachindex(wt), k in 1:8*16]
        @test count(!iszero, vis) / length(vis) > 0.9
        @test 0 < median(abs.(vis)) < Inf
        FITS(pn) do f
            fh = read_header(f["UV_DATA"])
            @test (fh["MAXIS1"], fh["CRVAL1"], fh["CDELT1"], fh["CRPIX1"]) == (3, 0.0, 1.0, 1.0)  # the trigger
            fq = f["FREQUENCY"]
            bandfreq, ch_width = vec(read(fq, "BANDFREQ")), vec(read(fq, "CH_WIDTH"))
            frq = [fh["REF_FREQ"] + bandfreq[b] + (k - 1) * ch_width[b] for b in 1:8 for k in 1:16]
            # band frequencies are carried as Float32 (~4 kHz at 43 GHz), hence a tolerance in channels
            @test maximum(abs, ustrip.(u"Hz", axiskeys(wt.visibility[1], :freq)) .- frq) < 0.01 * ch_width[1]
        end

        # ── WSRT/DZB (EVN, 4.9 GHz, 8 bands x 64 channels, 4 stokes) ─────────────────────────────
        uv = VLBI.load(VLBI.UVData, pe)
        # DZB carries the sideband in the sign of CH_WIDTH and writes SIDEBAND = +1 throughout, so it is
        # the OR-rule of `read_freqs` that resolves the alternating pairs
        @test map(fw -> fw.sideband, uv.freq_windows) == Int8[-1, 1, -1, 1, -1, 1, -1, 1]
        wt = VLBIFiles.uvtable_wide(uv)
        @test length(wt) == 3150
        nb, nch = length(uv.freq_windows), uv.freq_windows[1].nchan
        frq = ustrip.(u"Hz", axiskeys(wt.visibility[1], :freq))
        # the two bands of a pair share their BANDFREQ and run in opposite directions about that LO
        @test all(b -> frq[(b-1)*nch + 1] == frq[b*nch + 1], 1:2:nb)
        @test all(b -> issorted(frq[(b-1)*nch+1 : b*nch], rev=(uv.freq_windows[b].sideband < 0)), 1:nb)

        # End-to-end conjugation check, the statistic of the DZB verdict: a station delay is one
        # physical quantity, so the per-band delay of an LSB band must agree in sign with that of its
        # USB partner. Computed from what VLBIFiles returns -- its channel frequencies (which descend
        # within an LSB band) and its `_sideband_imsign` conjugation. Without the conjugation every LSB
        # delay comes out negated, i.e. the agreement below becomes its own complement (7 %).
        sb = map(fw -> fw.sideband, uv.freq_windows)
        tl, tu, cohs = Float64[], Float64[], Float64[]
        for bl in unique(wt.baseline)
            bl.antennas[1] == bl.antennas[2] && continue
            ix = findall(==(bl), wt.baseline)
            length(ix) < 20 && continue
            τ, coh = map(1:nb) do b
                ks = (b - 1) * nch + 1 : b * nch
                acc, den = zero(ComplexF64), 0.0
                for i in ix, s in 1:2, k in ks[begin:end-1]   # the two parallel-hand stokes
                    (wt.weight[i][s, k] > 0 && wt.weight[i][s, k + 1] > 0) || continue
                    p = conj(wt.visibility[i][s, k]) * wt.visibility[i][s, k + 1]
                    acc += p; den += abs(p)
                end
                (angle(acc) / (2π * (frq[ks[2]] - frq[ks[1]])) * 1e9, abs(acc) / den)
            end |> x -> (first.(x), last.(x))
            for b in 1:2:nb
                lo, hi = sb[b] < 0 ? (b, b + 1) : (b + 1, b)
                push!(tl, τ[lo]); push!(tu, τ[hi]); push!(cohs, min(coh[lo], coh[hi]))
            end
        end
        # only pairs whose USB delay is coherent and well away from zero, where the sign is meaningful
        strong = findall(i -> cohs[i] > 0.5 && abs(tu[i]) > 1, eachindex(tu))
        @test length(strong) ≥ 200
        @test mean(i -> sign(tl[i]) == sign(tu[i]), strong) > 0.9          # 93.2 % of 251 pairs
        @test median(abs(tl[i] - tu[i]) for i in strong) < 1.5             # 0.63 ns, against 5.45 ns...
        @test median(abs(tu[i]) for i in strong) > 2                       # ...for |τ_L + τ_U|, on a 3.1 ns delay
    end
end

@testitem "blank FLAG placeholder rows (DZB)" tags=[:external_data] setup=[TestData] begin
    # The DZB FLAG table of every JIVE file holds exactly one row, and that row is the file's blank
    # fill showing through: every integer field is 0x20202020 = 538976288 (four ASCII blanks),
    # TIMERANG is the same bit pattern read as Float32 (1.36e-19), REASON is blank. It is an
    # uninitialised placeholder, not a flag, and it is skipped with a warning.
    p = testdata("jive/ep075f_WSRT.IDI1")
    if !isfile(p)
        @info "Skipping DZB blank FLAG test, file not found: $p"
    else
        uv = VLBI.load(VLBI.UVData, p)
        fl = @test_warn "blank" flags(uv)
        @test isempty(fl)
        @test propertynames(fl) == (:antenna_no, :source_rawid, :timerange, :reason)
    end

    # a real flag table of the same era is untouched, and reads without any warning at all
    pb = testdata("astrogeo/2008_05_04_bw089_03.fits")
    if !isfile(pb)
        @info "Skipping bw089 flags test, file not found: $pb"
    else
        fl = @test_logs flags(VLBI.load(VLBI.UVData, pb))
        @test length(fl) == 29
        @test sort(unique(fl.reason)) == ["Antenna off source", "Source change in progress", "Subreflector error"]
    end

    # ...as is the committed file whose per-band rows go through the widening path
    @test length(@test_warn "widened" flags(VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits")))) == 1058
end

@testitem "RDATE fallback to ARRAY_GEOMETRY" tags=[:external_data] setup=[TestData] begin
    using Dates
    using VLBIFiles.FITSIO: FITS, FITSHeader, read_header, get_comment

    # RDATE is the epoch the auxiliary tables' TIME columns count from. Memo 114 has every such table
    # carry it, and every writer but one does — WSRT/DZB (JIVE) writes it in ARRAY_GEOMETRY alone,
    # where §3.2 makes it mandatory. Taking it from there is exact rather than a guess: on all twelve
    # FITS-IDI files at hand (difx2fits 1.5.4 through 2.9.0, the VLBA hardware correlator, DZB, SFXC,
    # e-MERLIN) every table's RDATE equals the ARRAY_GEOMETRY one, verbatim.
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits"))
    hdr = FITS(testdata("pkg-data/BL146_1.fits")) do f
        # the empirical claim itself, on a file that does write RDATE everywhere
        rdates = unique(read_header(f[i])["RDATE"] for i in 1:length(f) if haskey(read_header(f[i]), "RDATE"))
        @test rdates == ["2007-08-23"]
        read_header(f["SYSTEM_TEMPERATURE"])
    end
    @test VLBIFiles._reference_date(uv, hdr) == Date(2007, 8, 23)    # the table's own RDATE, as before
    ks = filter(!=("RDATE"), keys(hdr))
    nordate = FITSHeader(ks, Any[hdr[k] for k in ks], [get_comment(hdr, k) for k in ks])
    @test !haskey(nordate, "RDATE")
    @test VLBIFiles._reference_date(uv, nordate) == Date(2007, 8, 23)

    # ...and the file the fallback exists for: DZB writes no RDATE in any table header, so its FLAG
    # and SYSTEM_TEMPERATURE tables are datable only through ARRAY_GEOMETRY.
    p = testdata("jive/ep075f_WSRT.IDI1")
    if !isfile(p)
        @info "Skipping DZB RDATE fallback test, file not found: $p"
    else
        uvd = VLBI.load(VLBI.UVData, p)
        FITS(p) do f
            @test !haskey(read_header(f["FLAG"]), "RDATE")
            @test read_header(f["ARRAY_GEOMETRY"])["RDATE"] == "2013-05-26"
            @test VLBIFiles._reference_date(uvd, read_header(f["FLAG"])) == Date(2013, 5, 26)
        end
    end
end

@testitem "duplicated table names (e-MERLIN)" tags=[:external_data] setup=[TestData] begin
    # `fits[extname]` answers with the FIRST HDU of that name and says nothing about the others, so a
    # file that repeats a table name is read as its first copy alone. Real files do repeat one: this
    # e-MERLIN FITS-IDI holds TWO UV_DATA HDUs of 63 rows each, i.e. half the visibilities would go
    # missing silently. Every named-table lookup refuses such a file instead.
    p = testdata("misc/emerlin_multiuv.IDI1")
    if !isfile(p)
        @info "Skipping duplicated table name test, file not found: $p"
    else
        @test_throws "UV_DATA" VLBI.load(VLBI.UVData, p)
        @test_throws "2 HDUs" VLBI.load(VLBI.UVData, p)
    end

    # ...and a file with one HDU per table name reads exactly as before
    uv = VLBI.load(VLBI.UVData, testdata("pkg-data/BL146_1.fits"))
    @test length(VLBIFiles.uvtable_wide(uv)) == 1000
    @test length(system_temperature(uv)) == 398
end

@testitem "_" begin
    import Aqua
    Aqua.test_all(VLBIFiles; ambiguities=false, piracies=false)

    import CompatHelperLocal as CHL
    CHL.@check()
end
