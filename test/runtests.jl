using TestItems
using TestItemRunner

# Testitems tagged `:external_data` read a file from the companion data repository below; those
# also tagged `:local_bigdata` need a file too large to publish at all, under the data root named by
# VLBIFILES_DATA (the layout of the lustre root: `$VLBIFILES_DATA/tracks/<session>/...`). They are
# skipped loudly, and reported as skipped, when that variable is unset — see their `skip` expression.
# Set VLBIFILES_NO_DATA to run the pure unit testitems alone.
@run_package_tests filter=ti ->
    !haskey(ENV, "VLBIFILES_NO_DATA") || :external_data ∉ ti.tags


# Clone test data once; existing checkouts are never updated automatically.
@testmodule TestData begin
    export testdata

    const ROOT = let
        sibling = normpath(joinpath(@__DIR__, "..", "..", "VLBIFiles.jl-testdata"))
        dir = abspath(get(ENV, "VLBIFILES_TESTDATA", sibling))
        if !isdir(dir)
            @info "Cloning the VLBIFiles.jl test-data repository" dir
            success(`git clone --depth 1 https://github.com/aplavin/VLBIFiles.jl-testdata $dir`) ||
                error("Could not clone the test-data repository into $dir — tests that need data files cannot run")
        end
        dir
    end

    "Path of a file in the test-data repository, e.g. `testdata(\"pkg-data/vis.fits\")`."
    testdata(parts...) = joinpath(ROOT, parts...)
end

@testitem "testdata root" tags=[:external_data] setup=[TestData] begin
    @test isdir(TestData.ROOT)
    @test isfile(testdata("pkg-data/vis.fits"))
end

@testitem "uvw_wavelengths" begin
    using Unitful
    # FITS-IDI seconds form: uvw[s] * freq[Hz] = wavelengths
    @test @inferred(uvw_wavelengths(1.5e-6u"s", 8.4e9u"Hz")) ≈ 12600.0
    # Length form
    @test @inferred(uvw_wavelengths(450.0u"m", 8.4u"GHz")) ≈ 450.0 * 8.4e9 / 299792458 atol=1e-6
    # Both forms agree on the same physical baseline
    uu_s = 1.5e-6u"s"
    uu_m = uu_s * u"c" |> u"m"
    @test uvw_wavelengths(uu_s, 8.4u"GHz") ≈ uvw_wavelengths(uu_m, 8.4u"GHz")
    # Float32 inputs stay Float32, accurate to Float32 rounding (expected: uvw·ν/c of the inputs in BigFloat)
    for (uvw_m, freq, expected) in ((1.0f3u"m", 4.84474f9u"Hz", 16160.313465924482),
                                    (1.0f3u"m", 8.4f9u"Hz", 28019.38399664477),
                                    (1.234567f4u"m", 4.84474f9u"Hz", 199509.89588433542),
                                    (1.234567f4u"m", 8.4f9u"Hz", 345918.06623684306),
                                    (2.2424022f6u"m", 4.84474f9u"Hz", 3.623792327669436e7),
                                    (2.2424022f6u"m", 8.4f9u"Hz", 6.283072971769023e7))
        @test @inferred(uvw_wavelengths(uvw_m, freq)) isa Float32
        @test uvw_wavelengths(uvw_m, freq) ≈ expected rtol=2e-7
    end
    # Unit safety: bare numbers should be rejected
    @test_throws MethodError uvw_wavelengths(1.5, 8.4u"GHz")
    @test_throws MethodError uvw_wavelengths(1.5u"s", 8.4)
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
    @test VLBIFiles.guess_type(testdata("pkg-data/map.fits")) == VLBIFiles.FitsImage
    @test VLBIFiles.guess_type(testdata("pkg-data/vis.fits")) == VLBIFiles.UVData
    @test VLBIFiles.guess_type(testdata("pkg-data/vis_multichan.vis")) == VLBIFiles.UVData
    @test VLBIFiles.guess_type(testdata("pkg-data/difmap_model.mod")) == MultiComponentModel
    @test VLBIFiles.guess_type(testdata("pkg-data/difmap_model_empty.mod")) == MultiComponentModel
    @test VLBIFiles.guess_type(testdata("pkg-data/alist_v6.fsumm")) == VLBIFiles.Alist
    @test VLBIFiles.guess_type(testdata("pkg-data/BL146_1.fits")) == VLBIFiles.UVData            # FITS-IDI
    @test VLBIFiles.guess_type(testdata("astrogeo/leotest+1.5us.fits")) == VLBIFiles.UVData      # FITS-IDI, 16 bands
end

@testitem "model format: declared explicitly, sniffed by content" begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using VLBIFiles.FITSIO: FITS, FITSHeader, TableHDU

    dir = mktempdir()
    # a BU-style `.IMOD`: the header line is `!` followed by spaces only, with no word in it
    imod = joinpath(dir, "0851+202Q.2026-05-01.IMOD")
    write(imod, "!" * " "^59 * "\n   1.000000    0.000000    0.000000\n   0.250000    2.000000   90.000000\n")
    m = VLBIFiles.load(MultiComponentModel, imod, VLBIFiles.DifmapModel())
    @test length(components(m)) == 2
    @test coords(components(m)[2]) ≈ SVector(2.0, 0.0)u"mas"
    @test !VLBIFiles.is_fits(imod)
    @test VLBIFiles.guess_type(imod) == MultiComponentModel
    @test VLBIFiles.load(MultiComponentModel, imod) == m
    @test VLBIFiles.load(imod) == m

    empty = joinpath(dir, "empty.mod")
    write(empty, "! Flux (Jy) Radius (mas)  Theta (deg)\n")
    @test VLBIFiles.guess_type(empty) == MultiComponentModel
    @test isempty(components(VLBIFiles.load(MultiComponentModel, empty)))

    prose = joinpath(dir, "notes.txt")
    write(prose, "! a comment\nthese are words, not a model\n")
    @test_throws ErrorException VLBIFiles.guess_type(prose)

    # a FITS map with an `AIPS CC` table: the content sniff sees the SIMPLE card, whatever the name
    fits = joinpath(dir, "map.IMAP")
    FITS(fits, "w") do f
        header = FITSHeader(["CTYPE1", "CRPIX1", "CDELT1", "CTYPE2", "CRPIX2", "CDELT2", "BUNIT"],
                            Any["RA---SIN", 1.0, -1 / 3.6e6, "DEC--SIN", 1.0, 1 / 3.6e6, "JY/BEAM"],
                            fill("", 7))
        write(f, reshape(Float32[1, 2, 3, 4], 2, 2); header)
        write(f, ["FLUX", "DELTAX", "DELTAY", "MAJOR AX", "MINOR AX", "POSANGLE", "TYPE OBJ"],
              [Float32[1.0, 0.25], Float32[0, 2 / 3.6e6], Float32[0, 0], Float32[0, 0],
               Float32[0, 0], Float32[0, 0], Float32[0, 0]];
              hdutype = TableHDU, name = "AIPS CC", ver = 1)
    end
    @test VLBIFiles.is_fits(fits)
    @test VLBIFiles.guess_type(fits) == VLBIFiles.FitsImage
    cc = VLBIFiles.load(MultiComponentModel, fits, VLBIFiles.CleanComponents())
    @test length(components(cc)) == 2
    @test flux(components(cc)[2]) ≈ 0.25u"Jy"
    @test coords(components(cc)[2]) ≈ SVector(2.0, 0.0)u"mas"  rtol=1e-6
    @test VLBIFiles.load(MultiComponentModel, fits) == cc
    @test_throws Exception VLBIFiles.load(MultiComponentModel, fits, VLBIFiles.DifmapModel())
end

@testitem "img don't read data" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    img = VLBIFiles.load(testdata("pkg-data/map.fits"), read_data=false)
    @test_throws "not loaded" KeyedArray(img)

    @test VLBIFiles.pixel_size(img) ≈ 0.2u"mas"  rtol=1e-5
    @test VLBIFiles.pixel_steps(img) ≈ [-0.2u"mas", 0.2u"mas"]  rtol=1e-5
    @test VLBIFiles.pixel_area(img) ≈ 0.04u"mas^2"  rtol=1e-5
    @test frequency(img) ≈ 4.344u"GHz"

    bm = beam(img)
    @test VLBIFiles.load(Beam, testdata("pkg-data/map.fits")) === bm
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

    img = VLBIFiles.load(testdata("pkg-data/map.fits"), read_data=true)
    @test img.data == VLBIFiles.load(VLBIFiles.FitsImage, testdata("pkg-data/map.fits")).data
    KA = KeyedArray(img)
    @test KA == VLBIFiles.load(KeyedArray, testdata("pkg-data/map.fits"))
    @test size(KA) == (512, 512)
    @test mean(KA) ≈ 2.4069064f-5
    @test maximum(KA) ≈ 0.021357307f0
    @test KA[123, 456] ≈ -7.372097f-5
    @test axiskeys(KA, :ra)  .|> ustrip ≈ 51:-0.2:-51.2  atol=1e-3
    @test axiskeys(KA, :dec) .|> ustrip ≈ -51.2:0.2:51   atol=1e-3
    @test axiskeys(KA, :ra) isa AbstractRange
    @test axiskeys(KA, :dec) isa AbstractRange
    
    obs_coords = ICRSCoords(0.0775 |> deg2rad, 2.80333333333 |> deg2rad)
    crval_coords = ICRSCoords(0.0803432 |> deg2rad, 2.804080358333 |> deg2rad)
    @test ICRSCoords(img; kind=:obs) ≈ obs_coords
    @test ICRSCoords(img; kind=:crval) ≈ crval_coords
    @test ICRSCoords(img; kind=:crval) ≉ ICRSCoords(img; kind=:obs)
    @test_throws UndefKeywordError ICRSCoords(img)
    @test_throws "expected :crval or :obs" ICRSCoords(img; kind=:invalid)
end

@testitem "img save" begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using AxisKeys

    tmpf = tempname()
    
    img = KeyedArray(rand(512, 256), ra=range(-10, 10, length=512)u"mas", dec=range(-20, 20, length=256)u"mas")
    @test_throws Exception VLBIFiles.save(tmpf, img)

    img = KeyedArray(rand(512, 256), ra=range(-10, 10, length=512)u"mas", dec=range(-20, 20, length=256)u"mas")*u"Jy"
    VLBIFiles.save(tmpf, img; freq=123)

    img_r = VLBIFiles.load(tmpf).data
    @test axiskeys(img_r, 1) ≈ axiskeys(img, 1)
    @test axiskeys(img_r, 2) ≈ axiskeys(img, 2)
    @test AxisKeys.keyless_unname(img_r) ≈ AxisKeys.keyless_unname(ustrip.(u"Jy", img))
    @test_broken frequency(VLBIFiles.load(tmpf)) == 123

    original = read(tmpf)
    invalid = KeyedArray(rand(4, 3), ra=range(-1, 1, length=4)u"mas", dec=range(-1, 1, length=3)u"mas")
    @test_throws "Only images with Jy units" VLBIFiles.save(tmpf, invalid)
    @test read(tmpf) == original

    img = KeyedArray(rand(512, 256), ra=range(-5, 10, length=512)u"mas", dec=range(-7, 1, length=256)u"mas")*u"Jy"
    VLBIFiles.save(tmpf, img)

    img_r = VLBIFiles.load(tmpf).data
    @test axiskeys(img_r, 1) ≈ axiskeys(img, 1)
    @test axiskeys(img_r, 2) ≈ axiskeys(img, 2)
    @test AxisKeys.keyless_unname(img_r) ≈ AxisKeys.keyless_unname(ustrip.(u"Jy", img))
end

@testitem "img read clean" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    mod = VLBIFiles.load(MultiComponentModel, testdata("pkg-data/map.fits"))
    @test length(components(mod)) == 361
    @test sum(flux, components(mod)) ≈ 0.038659f0u"Jy"
    # positions are the file's Float32, averaged in Float32
    @test mean(first ∘ coords, components(mod)) ≈ -0.913573508654587u"mas"  rtol=1e-6
    @test mean(last ∘ coords, components(mod)) ≈ 8.145706523588233u"mas"  rtol=1e-6

    @test VLBIFiles.load(MultiComponentModel, VLBIFiles.load(testdata("pkg-data/map.fits"))) == mod
end

@testitem "img read two CC tables" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    img = VLBIFiles.load(KeyedArray, testdata("pkg-data/J0743-5619_S_2011_08_13_dew_map.fits"))
    @test size(img) == (512, 512)
    @test axiskeys(img, 1) ≈ (255.0:-1.0:-256.0)u"mas"  rtol=1e-5

    mod = VLBIFiles.load(MultiComponentModel, testdata("pkg-data/J0743-5619_S_2011_08_13_dew_map.fits"))
    # the first table (EXTVER 1) restores the image; its flux is the header FLUX_INT
    @test length(components(mod)) == 507
    @test sum(flux, components(mod)) ≈ 0.468283u"Jy"  rtol=1e-6
end

@testitem "img beam from AIPS CG table" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles

    p = testdata("pkg-data/J0743-5619_S_2011_08_13_dew_map.fits")  # no BMAJ cards, two identical CG rows
    img = VLBIFiles.load(p)
    bm = beam(img)
    @test fwhm_max(bm.comp) ≈ 20.6243586u"mas"  rtol=1e-6
    @test fwhm_min(bm.comp) ≈ 8.4438936u"mas"  rtol=1e-6
    @test position_angle(bm.comp) ≈ deg2rad(-58.825294)  rtol=1e-6
    @test VLBIFiles.load(Beam, p) == bm
    @test_throws "key \"BMAJ\" not found" Beam(img.header)
end

@testitem "img stacked" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    img = VLBIFiles.load(testdata("pkg-data/map_stacked.fits"), read_data=true)
    KA = KeyedArray(img)
    @test size(KA) == (512, 512)
    @test maximum(KA) ≈ 0.5073718945185344
    @test KA[123, 456] ≈ -1.0848011697817128e-5
    @test axiskeys(KA, :ra)  .|> ustrip ≈ 25.5:-0.1:-25.6  atol=1e-3
    bm = beam(img)
    @test fwhm_min(bm) == fwhm_max(bm)

    @test_broken mod = VLBIFiles.load(MultiComponentModel, testdata("pkg-data/map_stacked.fits"))
end

@testitem "img clean/residual/combined" tags=[:external_data] setup=[TestData] begin
    using RectiGrids, AxisKeysExtra, Interpolations
    using Unitful, UnitfulAngles, UnitfulAstro
    using StaticArrays

    img = VLBIFiles.load(testdata("pkg-data/map.fits"))
    nativebeam = Beam(img)
    newbeam = Beam(CircularGaussian, σ = 5u"mas")
    @test with_axiskeys(grid)(img) |> size == (512, 512)
    
    @test VLBIFiles.image_stored(KeyedArray, img)(0, 0) ≈ 0.021357307f0

    @test VLBIFiles.image_clean(img; beam=nativebeam)(SVector(0,0)) ≈ 0.021302195437816945
    @test VLBIFiles.image_clean(img; beam=nativebeam)(SVector(3,0)u"mas") ≈ 0.0003380008663429093  rtol=1e-6  # Float32 component positions
    @test VLBIFiles.image_clean(img; beam=newbeam)(SVector(3,0)u"mas") ≈ 0.02823164807298988
    xy = rand(SVector{2,Float64})u"mas"
    @test VLBIFiles.image_clean(img)(xy) == VLBIFiles.image_clean(img; beam=nativebeam)(xy)

    @test VLBIFiles.image_clean_with_residual(img)(xy) == VLBIFiles.image_clean_with_residual(img; beam=nativebeam)(xy)
    @test VLBIFiles.image_clean_with_residual(KeyedArray, img) == VLBIFiles.image_clean(KeyedArray, img) + VLBIFiles.image_residual(KeyedArray, img)
    @test VLBIFiles.image_clean_with_residual(KeyedArray, img; beam=newbeam) == VLBIFiles.image_clean(KeyedArray, img; beam=newbeam) + VLBIFiles.image_residual(KeyedArray, img)

    xy = with_axiskeys(grid)(SVector, img) |> rand
    @testset "lazy-mat" for (lazy, materialized) in Any[
        (VLBIFiles.image_stored(img), VLBIFiles.image_stored(KeyedArray, img)),
        (VLBIFiles.image_clean(img), VLBIFiles.image_clean(KeyedArray, img)),
        (VLBIFiles.image_clean(img; beam=newbeam), VLBIFiles.image_clean(KeyedArray, img; beam=newbeam)),
        (VLBIFiles.image_residual(img), VLBIFiles.image_residual(KeyedArray, img)),
        (VLBIFiles.image_clean_with_residual(img), VLBIFiles.image_clean_with_residual(KeyedArray, img)),
        (VLBIFiles.image_clean_with_residual(img; beam=newbeam), VLBIFiles.image_clean_with_residual(KeyedArray, img; beam=newbeam)),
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

    img = VLBIFiles.load(testdata("pkg-data/sampling_mean.fits"), read_data=true)
    KA = KeyedArray(img)
    @test size(KA) == (256, 256)
    @test maximum(KA) ≈ 0.0022970616631588308
    @test KA[123, 222] ≈ 1.0227093348779382e-6
    @test axiskeys(KA, :ra)  .|> ustrip ≈ -0.3984375:0.003125:0.3984375  atol=1e-3
    @test_throws "no restoring beam" beam(img)
end

@testitem "img strange units" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using StaticArrays
    using Statistics
    using AxisKeys

    p = testdata("pkg-data/M87_EHT_2018_3644_b3.fits")
    img = VLBIFiles.load(p)
    KA = KeyedArray(img)
    @test size(KA) == (128, 128)
    @test maximum(KA) ≈ 7.676266878722255
    @test KA[23, 22] ≈ 0.01466615223632145
    @test axiskeys(KA, :ra)  .|> ustrip ≈ 0.07441406249999923:-0.001171874999999988:-0.07441406249999925
    @test_throws "no restoring beam" beam(img)
end

@testitem "uvf simple" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using DataManipulation

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits"))
    @test uv.header.object == "J1033+6051"
    @test Date(uv.header) === Date(2010, 12, 24)
    @test uv.header.stokes == [:RR, :LL, :RL, :LR]
    @test frequency(uv.header) ≈ 15.33u"GHz" rtol=1e-2
    @test length(uv.freq_windows) == 8
    @test length(uv.ant_arrays) == 1
    antarr = only(uv.ant_arrays)
    @test antarr.name == "VLBA"
    @test map(a -> a.name, antarr.antennas) |> collect == [:BR, :FD, :HN, :KP, :LA, :MK, :NL, :OV, :PT, :SC]

    @test frequency(uv.freq_windows[1]) == 1.532952125e10u"Hz"
    @test frequency(uv.freq_windows[1], VLBIFiles.Interval) ==
          VLBIFiles.Interval(1.532552125e10u"Hz", 1.533352125e10u"Hz")
    @test VLBIFiles.frequencies(uv.freq_windows[1]) == (1.532952125e10:8.0e6:1.532952125e10)u"Hz"

    tbl_raw = uvtable(uv)
    @test length(tbl_raw) == 160560
    @test issetequal(sort(tbl_raw; by=r -> r.freq_spec), tbl_raw)
    tbl = filter(r -> r.stokes ∈ (:RR, :LL), tbl_raw)
    @test length(tbl) == 80280
    @test isconcretetype(eltype(tbl))
    @test tbl[12345] == (
        datetime = DateTime("2010-12-24T08:06:25"),
        stokes = :RR,
        freq_spec = VLBIFiles.FrequencyWindow(1, 6, 1.536945875e10u"Hz", 8.0e6u"Hz", 1, 1, 1.0),
        spec = VisSpec(Baseline((:FD, :PT)),
                            UV([4.281549955028108e6, -2.8311576937669847e7])),
        value = (0.48758677f0 - 0.09014242f0im) ±ᵤ 0.040410895f0
    )
    @test antenna_names(tbl[12345]) == (:FD, :PT)
    @test Baseline(tbl[12345]) == Baseline((:FD, :PT))
    @test UV(tbl[12345]) == UV(4.281549955028108e6, -2.8311576937669847e7)
    @test visibility(tbl[12345]) == (0.48758677f0 - 0.09014242f0im) ±ᵤ 0.040410895f0
end

@testitem "uvf antenna polarization" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using DataManipulation

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits"))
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

    # linear labels relabel too: FD's (R, L) against the others' (X, Y)
    uv_lin = @set uv.header.stokes = [:XX, :YY, :XY, :YX]
    uv_lin = @modify(a -> (@set a.poltypes = (:X, :Y)), only(uv_lin.ant_arrays).antennas[∗])
    uv_lin = @set only(uv_lin.ant_arrays)[2].poltypes = (:R, :L)
    tbl = uvtable(uv_lin)
    @test antenna_names(tbl[1]) == (:FD, :HN)
    @test tbl[1].stokes == :RX
    @test unique(tbl.stokes) == [:RX, :LY, :RY, :LX, :XX, :YY, :XY, :YX]

    # AIPS Memo 117 §4.1: POLAA/POLAB stored in degrees, exposed as Antenna.feed_offsets in radians.
    # vis.fits has all-zero POLAA/POLAB, so feed_offsets are all (0.0, 0.0) — finite, not NaN.
    @test antarr[2].feed_offsets == (0.0, 0.0)
    @test all(a -> a.feed_offsets == (0.0, 0.0), values(antarr.antennas))
end

@testitem "FITS-IDI ANTENNA HDU per-antenna polarization" tags=[:external_data] setup=[TestData] begin
    # UVFITS keeps the feeds in its AN table, FITS-IDI in a separate ANTENNA HDU that `AntArray`
    # merges into ARRAY_GEOMETRY row by row (src/uvdata.jl). A VLBA file: POLTYA="R"/POLTYB="L"
    # with POLAA=POLAB=0 for every one of the 10 antennas, per AIPS Memo 114 §3.1.
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/BL146_1.fits"))
    ants = only(uv.ant_arrays).antennas
    @test length(ants) == 10
    @test all(a -> a.poltypes == (:R, :L), ants)
    @test all(a -> a.feed_offsets == (0.0, 0.0), ants)

    # the same HDU with linear feeds: all 14 WSRT dishes are X/Y, again with zero feed offsets
    uvw = VLBIFiles.load(VLBIFiles.UVData, testdata("jive/ep075f_WSRT.IDI1"))
    antsw = only(uvw.ant_arrays).antennas
    @test length(antsw) == 14
    @test all(a -> a.poltypes == (:X, :Y), antsw)
    @test all(a -> a.feed_offsets == (0.0, 0.0), antsw)
end

@testitem "uvf antenna optional columns" begin
    # An absent column leaves Antenna's own default, spelled nowhere else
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
    @test a.poltypes === (:R, :L)
    @test isequal(a.feed_offsets, (NaN, NaN))

    # No POLTYA / POLTYB: the polarizations are unknown
    row_nopol = (
        ANNAME = "X3",
        STABXYZ = SVector(1.0, 2.0, 3.0),
        MNTSTA = 0,
        POLAA = 45.0, POLAB = 135.0,
    )
    a3 = Antenna(row_nopol)
    @test a3.poltypes === (:U, :U)
    @test a3.feed_offsets == (deg2rad(45.0), deg2rad(135.0))

    # Neither pair present: both defaults
    a4 = Antenna((ANNAME = "X4", STABXYZ = SVector(1.0, 2.0, 3.0), MNTSTA = 0))
    @test a4.poltypes === (:U, :U)
    @test isequal(a4.feed_offsets, (NaN, NaN))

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
    using DataManipulation
    using VLBIFiles.Uncertain

    file = testdata("pkg-data/vis.fits")
    uvtbl_raw = VLBIFiles.load(file) |> uvtable
    uvtbl = filter(r -> r.stokes ∈ (:RR, :LL), uvtbl_raw)

    # compute closures from data:
    gr = @p uvtbl group_vg((;_.freq_spec, _.stokes, _.datetime)) first
    @test length(gr) == 10

    cla_gr = VLBIData.closures_scan(ClosureAmpSpec, gr)
    @test length(cla_gr) == 15
    @test cla_gr[7][[:stokes, :value,]] == (
        stokes = :RR,
        value = (0.7357933f0 + 0.08911123f0im) ±ᵤ 0.15352207f0,
    )

    clp_gr = VLBIData.closures_scan(ClosurePhaseSpec, gr)
    @test length(clp_gr) == 10
    @test clp_gr[7][[:stokes, :value,]] == (
        stokes = :RR,
        value = (0.1127984f0 - 0.023669038f0im) ±ᵤ 0.021634521f0,
    )

    cla_all = VLBIData.closures_all(ClosureAmpSpec, uvtbl)
    @test length(cla_all) == 507852
    @test isconcretetype(eltype(cla_all))
    nt = NamedTuple{fieldnames(eltype(cla_gr))}
    @test (@p cla_all group_vg((;_.freq_spec, _.stokes, _.datetime)) first map(nt)) == collect(cla_gr)

    clp_all = VLBIData.closures_all(ClosurePhaseSpec, uvtbl)
    @test length(clp_all) == 146772
    @test isconcretetype(eltype(clp_all))
    nt = NamedTuple{fieldnames(eltype(clp_gr))}
    @test (@p clp_all group_vg((;_.freq_spec, _.stokes, _.datetime)) first map(nt)) == collect(clp_gr)
end

@testitem "UVFITS 0113-118 model phase convention" tags=[:external_data] setup=[TestData] begin
    using AxisKeys

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("mojave/0113-118.u.2026_01_09.uvf"))
    table = VLBIFiles.uvtable_wide(uv)
    model = VLBIFiles.load(
        MultiComponentModel,
        testdata("mojave/0113-118.u.2026_01_09.aips-cc.fits"),
        VLBIFiles.CleanComponents(),
    )

    # The compact AIPS-CC table is losslessly extracted from the contemporaneous map, so its
    # prediction is independent of the visibility sign conversion.
    @test length(components(model)) == 876
    @test length(table) == 4544
    @test length(axiskeys(table.visibility[1], :freq)) == 4
    receptors = map((:RR, :LL)) do receptor
        only(findall(==(receptor), uv.header.stokes))
    end

    direct_ss, mirrored_ss, eligible, nonpositive_weight = let
        direct_ss = 0.0
        mirrored_ss = 0.0
        eligible = 0
        nonpositive_weight = 0
        for (i, row) in enumerate(table), receptor in receptors, channel in axes(row.visibility, 2)
            frequency = axiskeys(row.visibility, :freq)[channel]
            uvw = UV(row.uvw[1], row.uvw[2])
            weight = row.weight[receptor, channel]
            observed = row.visibility[receptor, channel]
            predicted = visibility(model, uvw_wavelengths.(uvw, frequency))
            isfinite(weight) || error("nonfinite UVFITS weight at row $i")
            isfinite(observed) || error("nonfinite UVFITS visibility at row $i")
            isfinite(predicted) || error("nonfinite model prediction at row $i")
            if weight <= 0
                @test iszero(observed)
                nonpositive_weight += 1
                continue
            end
            direct_ss += abs2(rem(angle(observed) - angle(predicted), 2π, RoundNearest))
            mirrored_ss += abs2(rem(angle(observed) + angle(predicted), 2π, RoundNearest))
            eligible += 1
        end
        (direct_ss, mirrored_ss, eligible, nonpositive_weight)
    end
    @test nonpositive_weight == 8
    @test eligible == 36_344
    @test direct_ss < mirrored_ss
end

@testitem "FITS-IDI 3C84 model closure convention" tags=[:external_data] setup=[TestData] begin
    using AxisKeys
    using DataManipulation: filterview, group_vg

    uv = VLBIFiles.load(
        VLBIFiles.UVData,
        testdata("vlba-difx/VLBA_BL178AC_bl178ac_BIN0_SRC0_0_111228T171125.excerpt.idifits"),
    )
    table = VLBIFiles.uvtable_wide(uv)
    model = VLBIFiles.load(
        MultiComponentModel,
        testdata("mojave/0316+413.u.2011_12_12.aips-cc.fits"),
        VLBIFiles.CleanComponents(),
    )

    @test length(components(model)) == 984
    source_rows = filterview(row -> row.source == Symbol("0316+413"), table)
    @test length(axiskeys(source_rows.visibility[1], :freq)) == 128
    receptors = map((:RR, :LL)) do receptor
        only(findall(==(receptor), uv.header.stokes))
    end

    function directed_visibility(row, receptor, channel, a, b)
        p, q = row.baseline.antennas
        (p, q) == (a, b) && return row.visibility[receptor, channel]
        (p, q) == (b, a) && return conj(row.visibility[receptor, channel])
        error("baseline $((p, q)) is not requested pair $((a, b))")
    end
    function directed_model(model, row, channel, a, b)
        p, q = row.baseline.antennas
        direction = (p, q) == (a, b) ? 1 : (p, q) == (b, a) ? -1 :
            error("baseline $((p, q)) is not requested pair $((a, b))")
        frequency = axiskeys(row.visibility, :freq)[channel]
        uvw = direction .* uvw_wavelengths.(UV(row.uvw[1], row.uvw[2]), frequency)
        return visibility(model, uvw)
    end
    ordered_baseline(row, a, b) = row.baseline.antennas == (a, b) || row.baseline.antennas == (b, a)
    row_for(rows, a, b) = only(filterview(row -> ordered_baseline(row, a, b), rows))
    function canonical_baseline(row)
        p, q = row.baseline.antennas
        return isless(p, q) ? (p, q) : (q, p)
    end

    a, b, c = (:FD, :KP, :PT)
    direct_ss, mirrored_ss, eligible, integrations, duplicates, nonpositive_weight = let
        direct_ss = 0.0
        mirrored_ss = 0.0
        eligible = 0
        integrations = 0
        duplicates = 0
        nonpositive_weight = 0
        for group in group_vg(row -> (; datetime = row.datetime), source_rows)
            rows = group
            pairs = canonical_baseline.(rows)
            duplicates += length(pairs) - length(unique(pairs))
            all(pair -> any(row -> ordered_baseline(row, pair...), rows), ((a, b), (b, c), (a, c))) || continue
            integrations += 1
            ab, bc, ac = row_for(rows, a, b), row_for(rows, b, c), row_for(rows, a, c)
            for receptor in receptors, channel in axes(ab.visibility, 2)
                observed = (
                    directed_visibility(ab, receptor, channel, a, b),
                    directed_visibility(bc, receptor, channel, b, c),
                    directed_visibility(ac, receptor, channel, a, c),
                )
                predicted = (
                    directed_model(model, ab, channel, a, b),
                    directed_model(model, bc, channel, b, c),
                    directed_model(model, ac, channel, a, c),
                )
                weights = (ab.weight[receptor, channel], bc.weight[receptor, channel], ac.weight[receptor, channel])
                all(isfinite, weights) || error("nonfinite FITS-IDI weight")
                all(isfinite, observed) || error("nonfinite FITS-IDI visibility")
                all(isfinite, predicted) || error("nonfinite model prediction")
                if any(<=(0), weights)
                    nonpositive_weight += 1
                    continue
                end
                observed_phase = angle(observed[1] * observed[2] * conj(observed[3]))
                predicted_phase = angle(predicted[1] * predicted[2] * conj(predicted[3]))
                direct_ss += abs2(rem(observed_phase - predicted_phase, 2π, RoundNearest))
                mirrored_ss += abs2(rem(observed_phase + predicted_phase, 2π, RoundNearest))
                eligible += 1
            end
        end
        (direct_ss, mirrored_ss, eligible, integrations, duplicates, nonpositive_weight)
    end
    @test integrations == 294
    @test duplicates == 0
    @test nonpositive_weight == 0
    @test eligible == 75_264
    @test direct_ss < mirrored_ss
end


@testitem "uvf average by frequency" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using VLBIFiles.Uncertain
    using Statistics
    using DataManipulation

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits"))
    tbl = filter(r -> r.stokes ∈ (:RR, :LL), uvtable(uv))

    avg = VLBIData.average_data(VLBIData.ByFrequency(), tbl)
    @test length(avg) < length(tbl)
    @test isconcretetype(eltype(avg))

    # all rows get the same merged freq_spec
    @test allequal(avg.freq_spec)
    fs = avg.freq_spec[1]
    @test fs isa VLBIFiles.FrequencyWindow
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

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis_multichan.vis"))
    @test length(uv.freq_windows) == 8
    @test VLBIFiles.frequencies(uv.freq_windows[1]) == (4.60099e9:500000.0:4.60849e9)u"Hz"
    df = uvtable(uv)
    target = (
        datetime = DateTime("1996-06-05T19:16:45.001"),
        stokes = :LL,
        freq_spec = VLBIFiles.FrequencyWindow(1, 3, 4.84099e9u"Hz", 8.0e6u"Hz", 16, 1, 1.0),
        spec = VisSpec(Baseline((:HN, :LA)),
                            UV([3.623792255862888e7, 1.2842682668475436e7])),
        value = (-0.21484283f0 - 0.35979474f0im) ±ᵤ (1/√3.0233376f0)
    )
    res = filter(r -> Baseline(r) == Baseline((:HN, :LA)) && r.datetime == target.datetime && r.freq_spec == target.freq_spec && r.stokes == target.stokes, df)[1]
    @test res == target
    @test map(typeof, res) == map(typeof, target)
end

@testitem "uvf EHT 1" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using SkyCoords

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/hops_3600_OJ287_LO+HI.medcal_dcal_full.uvfits"))
    @test length(uv.freq_windows) == 2
    df = uvtable(uv)
    target = (
        datetime = Dates.DateTime("2017-04-10T00:58:45.005"), 
        stokes = :RR, 
        freq_spec = VLBIFiles.FrequencyWindow(1, 1, 2.27070703125e11u"Hz", 1.856e9u"Hz", 1, 1, 1.0),
        spec = VisSpec(Baseline((:AP, :AZ)),
                            UV([2.9648206076100574e9, -4.493946032813421e9])),
        value = (0.5662228f0 + 0.014944182f0im) ±ᵤ (1/√117.818825f0)
    )
    res = filter(r -> Baseline(r) == Baseline((:AP, :AZ)) && r.datetime == target.datetime && r.freq_spec == target.freq_spec && r.stokes == target.stokes, df)[1]
    @test res == target
    @test map(typeof, res) == map(typeof, target)

    # this writer sets OBSRA/OBSDEC equal to the phase centre
    @test ICRSCoords(uv; kind=:crval) ≈ ICRSCoords(133.703645547231|>deg2rad, 20.10851132763757|>deg2rad)
    @test ICRSCoords(uv; kind=:obs) ≈ ICRSCoords(133.703645547231|>deg2rad, 20.10851132763757|>deg2rad)
end

@testitem "uvf EHT 2" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using VLBIFiles.Uncertain
    using Statistics
    using StaticArrays
    using SkyCoords

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/SR1_3C279_2017_101_hi_hops_netcal_StokesI.uvfits"))
    @test length(uv.freq_windows) == 1
    df = uvtable(uv)
    target = (
        datetime = Dates.DateTime("2017-04-11T02:14:55"), 
        stokes = :RR, 
        freq_spec = VLBIFiles.FrequencyWindow(1, 1, 2.29070703125e11u"Hz", 1.856e9u"Hz", 1, 1, 1.0),
        spec = VisSpec(Baseline((:AA, :AP)),
                            UV([684342.8773188724, -1.861738210988747e6])),
        value = (-1.1796279f0 - 7.8919725f0im) ±ᵤ (1/√40441.19f0)
    )
    res = filter(r -> Baseline(r) == Baseline((:AA, :AP)) && r.datetime == target.datetime && r.freq_spec == target.freq_spec && r.stokes == target.stokes, df)[1]
    @test res == target
    @test map(typeof, res) == map(typeof, target)

    @test ICRSCoords(uv; kind=:crval) ≈ ICRSCoords(194.0465273618698|>deg2rad, -5.789312447441949|>deg2rad)
    @test ICRSCoords(uv; kind=:obs) ≈ ICRSCoords(194.0465273618698|>deg2rad, -5.789312447441949|>deg2rad)
end

@testitem "uvf EHT 3" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using Statistics
    using StaticArrays
    using SkyCoords

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/datafile_01-01_230GHz.uvfits"))
    @test length(uv.freq_windows) == 1
    df = uvtable(uv)
    @test visibility(df[1]) ≈ -0.0061733737f0 + 0.052109245f0im

    @test ICRSCoords(uv; kind=:crval) ≈ ICRSCoords(187.70595|>deg2rad, 12.39112|>deg2rad)
    @test ICRSCoords(uv; kind=:obs) ≈ ICRSCoords(187.70595|>deg2rad, 12.39112|>deg2rad)
end

@testitem "uvtable fitsidi" tags=[:external_data] setup=[TestData] begin
    using AxisKeys, Logging
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/BL146_1.fits"))
    t = uvtable(uv)
    @test length(t) == 128000               # 1000 records × 32 channels × 4 stokes, all weights > 0
    @test isconcretetype(eltype(t))
    @test propertynames(t) ⊇ (:datetime, :stokes, :freq_spec, :spec, :value)
    wt = VLBIFiles.uvtable_wide(uv)
    @test wt.visibility[2](stokes=:RR, freq=axiskeys(wt.visibility[2],:freq)[1]) ≈ ComplexF32(-0.00033012778, 0.0009707548)

    # a catalogue of 6 sources but a single one in the data: the narrow table must stay silent
    @test length(VLBIFiles.sources(uv)) == 6
    @test allequal(wt.source)
    @test_logs min_level=Logging.Warn uvtable(uv)
    uvj = VLBIFiles.load(VLBIFiles.UVData, testdata("jive/n09q2_1_1-shortened.IDI1"))   # 3 catalogue entries, 1 in the data
    @test length(VLBIFiles.sources(uvj)) == 3
    @test allequal(VLBIFiles.uvtable_wide(uvj).source)
    @test_logs min_level=Logging.Warn uvtable(uvj)
end

@testitem "sources" tags=[:external_data] setup=[TestData] begin
    using SkyCoords, Dictionaries
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits"))        # single-source UVFITS
    s = VLBIFiles.sources(uv)
    @test s isa Dictionary{Int}
    @test s[1].name === Symbol("J1033+6051")     # the OBJECT card, this file's only source
    @test s[1].coords ≈ ICRSCoords(158.4642874|>deg2rad, 60.852037547222|>deg2rad) atol=1e-12   # CRVAL6/7, not OBSRA
    uvi = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/BL146_1.fits"))   # FITS-IDI, SOURCE HDU id column is `ID_NO.`
    si = VLBIFiles.sources(uvi)
    @test si isa Dictionary{Int}
    # the catalogue is the whole SOURCE table keyed by `ID_NO.`, not only the observed sources
    @test collect(keys(si)) == 1:6
    @test [r.name for r in si] == Symbol.(["J0356+2903", "J0403+2600", "V773TAU",
                                           "J0408+3032", "J0429+2724", "DA193"])
    @test si[1].coords ≈ ICRSCoords(59.035258075|>deg2rad, 29.061755727777776|>deg2rad)   # RAEPO/DECEPO
end

@testitem "uvf header coordinates" tags=[:external_data] setup=[TestData] begin
    using SkyCoords
    # header degrees: (RA/DEC axis CRVAL, OBSRA/OBSDEC); < 1″ apart, below the default ≈ tolerance
    for (file, crval, obs) in [
            ("pkg-data/vis.fits",             (158.4642874, 60.852037547222), (158.464287488, 60.8520373333)),
            ("pkg-data/mwa_1061316296.uvfits", (359.8494, -26.78364),          (359.849433819094, -26.7836439187428)),
        ]
        uv = VLBIFiles.load(VLBIFiles.UVData, testdata(file))
        @test ICRSCoords(uv; kind=:crval) ≈ ICRSCoords(deg2rad.(crval)...) atol=1e-12
        @test ICRSCoords(uv; kind=:obs) ≈ ICRSCoords(deg2rad.(obs)...) atol=1e-12
        @test !isapprox(ICRSCoords(uv; kind=:crval), ICRSCoords(uv; kind=:obs); atol=1e-12)
    end

    # AIPS 1996 UVFITS without OBSRA/OBSDEC: legal (Memo 117), the visibilities read in full
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/J0433+0521_U_1996_07_10_moj_vis.fits"))
    crval = ICRSCoords(68.296231520833|>deg2rad, 5.354338761111|>deg2rad)
    @test ICRSCoords(uv; kind=:crval) ≈ crval atol=1e-12
    @test_throws KeyError ICRSCoords(uv; kind=:obs)
    @test only(VLBIFiles.sources(uv)).name === Symbol("J0433+0521")
    @test only(VLBIFiles.sources(uv)).coords ≈ crval atol=1e-12
    @test length(VLBIFiles.uvtable_wide(uv)) == 1406   # GCOUNT
    @test length(uvtable(uv)) == 1202                  # records with weight > 0 (204 flagged)

    fi = VLBIFiles.load(VLBIFiles.FitsImage, testdata("pkg-data/J0433+0521_U_1996_07_10_moj_map.fits"))
    @test ICRSCoords(fi; kind=:crval) ≈ crval atol=1e-12
    @test_throws KeyError ICRSCoords(fi; kind=:obs)

    @test_throws UndefKeywordError ICRSCoords(uv)
    @test_throws "expected :crval or :obs" ICRSCoords(uv; kind=:invalid)
    @test_throws "random-groups UVFITS only" ICRSCoords(VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/BL146_1.fits")); kind=:crval)
    @test_throws "multi-source UVFITS" ICRSCoords(VLBIFiles.load(VLBIFiles.UVData, testdata("misc/mirsplit.excerpt.UVFITS")); kind=:crval)
end

@testitem "uvf misnamed RA/DEC CRVAL" tags=[:external_data] setup=[TestData] begin
    using SkyCoords, AxisKeys, Dates, Unitful
    # RA/DEC axis values written as CRVAL1/CRVAL2, no CRVAL6/CRVAL7: the phase centre is not recorded
    p = testdata("pkg-data/J0922-3959_S_2003_03_12_pus_vis.fits")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    @test_throws KeyError ICRSCoords(uv; kind=:crval)
    @test_throws KeyError VLBIFiles.sources(uv)
    @test ICRSCoords(uv; kind=:obs) ≈ ICRSCoords(deg2rad(140.693409442), deg2rad(-39.9930743083)) atol=1e-12

    # the visibilities do not depend on the position; expected values read from the raw first group
    wt = VLBIFiles.uvtable_wide(uv)
    @test length(wt) == 244                            # GCOUNT
    @test wt.source[1] === Symbol("J0922-3959")
    @test wt.visibility[1][1, 1] == 0.37760129570961f0 - 0.092164047062397f0im
    @test wt.weight[1][1, 1] == -3.474739287412376f-6
    @test wt.datetime[1] == DateTime(2003, 3, 13, 3, 23, 43, 117)   # JD 2452711.6414712667
    @test ustrip(u"m", wt.uvw[1][1]) ≈ -3.4663318e6 rtol=1e-7   # UU = -0.011562438681721687 light-seconds
    @test length(uvtable(uv)) == 240                   # records with weight > 0

    # RA/DEC data dims are labelled by position
    nd = VLBIFiles.lazycolumntable(VLBIFiles.GroupedHDU(VLBIFiles.FITS(p).fitsfile, 1)).DATA[1]
    @test (axiskeys(nd, :RA), axiskeys(nd, :DEC)) == (Base.OneTo(1), Base.OneTo(1))
end

@testitem "FITS IDI small" tags=[:external_data] setup=[TestData] begin
    using VLBIFiles: FITSIO
    using Dates

    # The lazy columns of this file, and its UV_DATA axis order, are the subject of `mmap column read`
    # and `UV_DATA axis order`; what is left here is the frequency/date header and the axis helpers.
    p = testdata("pkg-data/BL146_1.fits")

    uvf = VLBIFiles.load(VLBIFiles.UVData, p)

    @test length(uvf.freq_windows) == 4

    fits = FITSIO.FITS(uvf)
    hdu = fits["UV_DATA"]
    @test VLBIFiles.axis_dict(FITSIO.read_header(hdu), "COMPLEX") == Dict(
        "CDELT" => 1.0,
        "MAXIS" => 2,
        "CTYPE" => "COMPLEX",
        "CRVAL" => 1.0,
        "CRPIX" => 1.0)
    @test VLBIFiles.axis_vals(FITSIO.read_header(hdu), "STOKES") == -1.0:-1.0:-4.0

    @test uvf.header.date_obs == Date(2007, 8, 23)
end

@testitem "FITS IDI single-Stokes 16 bands (leotest)" tags=[:external_data] setup=[TestData] begin
    using AxisKeys
    using VLBIFiles: FITSIO
    using Dates

    # a single Stokes and 16 bands: a length-1 STOKES axis and the multi-band FLUX/WEIGHT shapes
    p = testdata("astrogeo/leotest+1.5us.fits")

    uvf = VLBIFiles.load(VLBIFiles.UVData, p)

    @test length(uvf.freq_windows) == 16

    raw = VLBIFiles.lazycolumntable(FITSIO.FITS(uvf.path)["UV_DATA"])
    @test length(raw.SOURCE) == 243
    @test raw.SOURCE[100] == 1
    @test raw.SOURCE isa VLBIFiles.MmapColumn
    @test named_axiskeys(raw.FLUX[100]) == (COMPLEX = [:re, :im], STOKES = [:RR], FREQ = 2.22599e9:250000.0:2.23374e9, BAND = 1.0:1.0:16.0, RA = Base.OneTo(1), DEC = Base.OneTo(1))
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

# The fixture is not in the published test-data repository, so this item is skipped — loudly, and
# reported as skipped — wherever it is missing. A `skip` expression runs before the setups are
# imported, so it cannot call `testdata` and resolves the repository root itself.
@testitem "fitsidi Obit MeerKAT (non-standard axes/antennas)" tags=[:external_data] setup=[TestData] skip=(
        let p = joinpath(abspath(get(ENV, "VLBIFILES_TESTDATA",
                                     normpath(joinpath(@__DIR__, "..", "..", "VLBIFiles.jl-testdata")))),
                         "pkg-data", "GOALS_GroupS2_Ref59_Cals_Avg.excerpt.idi")
            if isfile(p)
                false
            else
                @warn "Skipping the Obit/MeerKAT FITS-IDI testitem: its fixture is absent" path=p
                true
            end
        end) begin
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

    p = testdata("pkg-data/GOALS_GroupS2_Ref59_Cals_Avg.excerpt.idi")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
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

    # Obit leaves every UV_DATA.SOURCE at zero, outside the SOURCE catalogue: the raw ids stay
    # available, the names are nothing, and the narrow table still reads.
    wt = @test_logs (:warn, r"source ids absent from the source catalogue") match_mode=:any VLBIFiles.uvtable_wide(uv)
    @test all(isnothing, wt.source)
    @test unique(wt.source_id) == [0]
    tbl = @test_logs (:warn, r"source ids absent from the source catalogue") match_mode=:any uvtable(uv)
    @test length(tbl) == 160

    # full pipeline: wide table -> per-baseline 2x2 coherency, 8 channels
    @test size(wt.visibility[1]) == (4, 8)               # (stokes, freq)
    V = VLBIFiles.coherencymatrices(wt.visibility)
    @test eltype(V) <: AbstractVector{<:StaticArrays.SMatrix{2,2}}
    @test length(V[1]) == 8                              # 8 channels of 2x2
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
    @test named_axiskeys(flux_val) == (COMPLEX = [:re, :im], STOKES = [:RR, :LL, :RL, :LR], FREQ = 8.40595875e9:1.0e6:8.41295875e9, BAND = 1.0:1.0:4.0, RA = Base.OneTo(1), DEC = Base.OneTo(1))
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

    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    @test uv.header.date_obs == Date(1984, 1, 29)
    @test uv.header.stokes == [:RR, :LL, :RL, :LR]
    @test frequency(uv.header) ≈ 1.420014u"GHz" rtol=1e-4
    @test length(uv.freq_windows) == 1
    @test length(uv.ant_arrays) == 1
    @test length(only(uv.ant_arrays).antennas) == 28

    @test length(VLBIFiles.uvtable_wide(uv)) == 7956

    # one row per (group, stokes, channel) with weight > 0: 7956 x 4 x 1, nothing flagged
    @test length(uvtable(uv)) == 31824
end

@testitem "uvf NAXIS=6 no IF axis (ATCA)" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates
    using AxisKeys

    p = testdata("pkg-data/0332-391.uvfits")

    uv = VLBIFiles.load(VLBIFiles.UVData, p)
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

    # 22675 x 4 x 13 = 1179100 cells, of which 983544 have weight > 0
    @test length(uvtable(uv)) == 983544
end

@testitem "uvf linear polarization (MWA)" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates

    p = testdata("pkg-data/mwa_1061316296.uvfits")

    uv = VLBIFiles.load(VLBIFiles.UVData, p)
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

    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    @test uv.header.stokes == [:XY]
    @test uv.header.date_obs == Date(2014, 7, 27)
    @test frequency(uv.header) ≈ 100.0u"MHz" rtol=1e-3
    @test length(uv.freq_windows) == 1
    @test uv.freq_windows[1].nchan == 11
    @test length(uv.ant_arrays) == 1

    @test length(VLBIFiles.uvtable_wide(uv)) == 285

    # one row per (group, stokes, channel) with weight > 0: 285 x 1 x 11, nothing flagged
    @test length(uvtable(uv)) == 3135
end

@testitem "difmap model" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles

    mod = VLBIFiles.load(testdata("pkg-data/difmap_model.mod"))
    @test length(components(mod)) == 4
    @test map(flux, components(mod)) |> collect ≈ [0.522, 0.0217, 0.0176, 0.2145]u"Jy"  rtol=0.01
    @test map(fwhm_max, components(mod)) |> collect ≈ [0.135, 0.463, 1.99, 0]u"mas"  rtol=0.01
    @test coords(components(mod)[1]) ≈ [-0.000662, -0.00123]u"mas" rtol=0.01

    mod_empty = VLBIFiles.load(testdata("pkg-data/difmap_model_empty.mod"))
    @test isempty(components(mod_empty))

    mod_clean = VLBIFiles.load(testdata("pkg-data/difmap_model_clean.mod"))
    @test length(components(mod_clean)) == 631
    @test isconcretetype(eltype(components(mod_clean)))
    @test eltype(components(mod_clean)) <: Point

    mod_map = VLBIFiles.load(MultiComponentModel, testdata("pkg-data/map.fits"))

    tmpf = tempname()
    VLBIFiles.save(tmpf, mod)
    @test VLBIFiles.load(tmpf) == mod
    VLBIFiles.save(tmpf, mod_empty)
    @test VLBIFiles.load(tmpf) == mod_empty
    VLBIFiles.save(tmpf, mod_clean)
    @test VLBIFiles.load(tmpf) == mod_clean
    VLBIFiles.save(tmpf, mod_map)
    @test VLBIFiles.load(tmpf) ≈ mod_map  rtol=1e-4  # approx because saving to *.mod involves rounding; also Float32 vs 64
end

@testitem "frequency correctness CRPIX=1" tags=[:external_data] setup=[TestData] begin
    using Unitful

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits"))
    fw = uv.freq_windows[1]  # nchan=1, width=8MHz
    # With nchan=1 and CRPIX=1, the single channel center is the FREQ axis CRVAL (IF FREQ 0)
    @test VLBIFiles.frequencies(fw) ≈ [1.532952125e10]u"Hz"  rtol=1e-6
    # Average of a single channel = that channel's center.
    @test frequency(fw, :average) ≈ 1.532952125e10u"Hz"  rtol=1e-6
end

@testitem "frequency correctness CRPIX=1 multichan" tags=[:external_data] setup=[TestData] begin
    using Unitful

    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis_multichan.vis"))
    fw = uv.freq_windows[1]  # nchan=16, ch_width=500kHz
    freqs = VLBIFiles.frequencies(fw)
    # CRVAL 4.60099 GHz, IF FREQ 0, CRPIX 1, CH WIDTH 500 kHz: channel 1 at CRVAL (not half a channel off),
    # channel 16 at CRVAL + 15 × 500 kHz
    @test freqs[1] ≈ 4.60099e9u"Hz"  rtol=1e-6
    @test freqs[end] ≈ 4.60849e9u"Hz"  rtol=1e-6
end

@testitem "frequency correctness CRPIX≠1" tags=[:external_data] setup=[TestData] begin
    using Unitful

    p = testdata("pkg-data/BL146_1.fits")

    uvf = VLBIFiles.load(VLBIFiles.UVData, p)
    fw = uvf.freq_windows[1]  # nchan=8, CRPIX=0.53125

    # Correct channel 1 freq: CRVAL + BANDFREQ + CDELT*(1 - CRPIX)
    # = 8.40549e9 + 0 + 1e6*(1 - 0.53125) = 8405958750.0
    freqs = VLBIFiles.frequencies(fw)
    @test freqs[1] ≈ 8.40595875e9u"Hz"  rtol=1e-6
    @test freqs[end] ≈ 8.41295875e9u"Hz"  rtol=1e-6
end

@testitem "FrequencyWindow reference, channel mean, and occupied interval are distinct" begin
    using Unitful, Statistics, StaticArrays
    FW = VLBIFiles.FrequencyWindow
    fw = FW(1, 1, 8.000f9u"Hz", 8f6u"Hz", 4, 1, 2f0)

    νreference = @inferred frequency(fw)
    νreference_explicit = @inferred frequency(fw, :reference)
    νaverage = @inferred frequency(fw, :average)
    νchannels = @inferred VLBIFiles.frequencies(fw)
    νinterval = @inferred frequency(fw, VLBIFiles.Interval)
    νendpoints = SVector(VLBIFiles.endpoints(νinterval))

    @test νreference === 8.0e9u"Hz"
    @test νreference_explicit === νreference
    @test νchannels == (7.998e9:2e6:8.004e9)u"Hz"
    @test νaverage === 8.001e9u"Hz" === mean(νchannels)
    @test νendpoints == @SVector [7.997e9u"Hz", 8.005e9u"Hz"]

    Frequency64 = typeof(1.0u"Hz")
    @test νreference isa Frequency64
    @test νreference_explicit isa Frequency64
    @test νaverage isa Frequency64
    @test eltype(νchannels) === Frequency64
    @test eltype(νendpoints) === Frequency64
    @test_throws ArgumentError frequency(fw, :unsupported)
end

@testitem "single frequency setup (unit)" begin
    using Unitful
    fw(id) = VLBIFiles.FrequencyWindow(id, 1, 8f9u"Hz", 8f6u"Hz", 4, 1, 1f0)
    uv(ids...) = (; path = "x.fits", freq_windows = map(fw, ids))
    ok(file, rows) = VLBIFiles._assert_single_setup(file, rows) === nothing

    @test ok(uv(1, 1), nothing)          # no per-row setup column
    @test ok(uv(2, 2), Int32[2, 2])      # FITS-IDI FREQID
    @test ok(uv(1), Float32[1, 1])       # UVFITS FREQSEL is a float random parameter
    @test_throws "got 2 distinct values" VLBIFiles._assert_single_setup(uv(1, 2), nothing)
    @test_throws "rows use frequency setups" VLBIFiles._assert_single_setup(uv(1), Float32[1, 2])
    @test_throws "rows use frequency setups" VLBIFiles._assert_single_setup(uv(2), Int32[2, 1])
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

    df = VLBIFiles.load(testdata("pkg-data/alist_v6.fsumm"))
    @test df == VLBIFiles.load(VLBIFiles.Alist, testdata("pkg-data/alist_v6.fsumm"))
    @test length(df) == 318
    @test isconcretetype(eltype(df))

    # correct sources and baselines parsed
    @test sort(unique(getfield.(df, :source))) == [Symbol("3C273"), Symbol("3C279"), Symbol("J1337-1257"), Symbol("J1512-0905"), Symbol("J1751+0939")]
    @test sort(unique(getfield.(df, :stokes))) == [:LL, :RR, :XL, :XX, :YR, :YY]

    # first row: auto-correlation
    r1 = df[1]
    @test r1.source == Symbol("J1512-0905")
    @test r1.datetime == DateTime(2016, 4, 8, 9, 8, 0)
    @test antenna_names(r1) == (:L, :L)
    @test UV(r1) == UV(0.0, 0.0)
    @test r1.snr ≈ 377927.47

    # cross-correlation entry
    r33 = df[33]
    @test r33.source == Symbol("3C279")
    @test antenna_names(r33) == (:A, :S)
    @test r33.stokes == :XL
    @test r33.snr ≈ 96.028893
    @test UV(r33) == UV(6208e6, -3597e6)
    @test abs(visibility(r33)) ≈ 2.5406718e-4  rtol=1e-4

    # freq_spec synthesized from ref_freq
    @test r1.freq_spec ≈ 228.166197u"GHz"  rtol=1e-4
end

@testitem "uvf multi-array baselines" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAstro, UnitfulAngles
    using Dates

    p = testdata("pkg-data/J1256-0547_X_2020_10_18_pet_vis.fits")

    uv = VLBIFiles.load(VLBIFiles.UVData, p)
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
    @test VLBIFiles.Baseline_from_fits(258.0, uv.ant_arrays) === Baseline((:BR, :FD))    # array 1
    @test VLBIFiles.Baseline_from_fits(Float32(265.01), uv.ant_arrays) === Baseline((:BR, :SC))  # array 2, ant 9
    @test VLBIFiles.Baseline_from_fits(Float32(266.02), uv.ant_arrays) === Baseline((:BR, :SC))  # array 3, ant 10
end

@testitem "BASELINE decoding" begin
    using Unitful, Dictionaries
    arr(prefix, nums) = VLBIFiles.AntArray(; name="A", freq=1e9u"Hz",
                                            antennas=dictionary(n => VLBIData.Antenna(Symbol(prefix, n)) for n in nums))
    arrays = [arr("A", [3, 7, 300, 1000]), arr("B", [3, 7])]
    # 256 × ant1 + ant2, and above 65536 the AIPS convention for antenna numbers beyond 255: 65536 + 2048 × ant1 + ant2
    @test VLBIFiles.Baseline_from_fits(3 * 256 + 7) == Baseline((3, 7))
    @test VLBIFiles.Baseline_from_fits(Float32(65536 + 2048 * 300 + 1000)) == Baseline((300, 1000))
    @test VLBIFiles.Baseline_from_fits(65536.0) == Baseline((256, 0))
    @test VLBIFiles.Baseline_from_fits(65537.0) == Baseline((0, 1))
    # the fraction is 0.01 × (subarray − 1)
    @test VLBIFiles.Baseline_from_fits(3 * 256 + 7.0, arrays) == Baseline((:A3, :A7))
    @test VLBIFiles.Baseline_from_fits(3 * 256 + 7.01, arrays) == Baseline((:B3, :B7))
    @test VLBIFiles.Baseline_from_fits(65536 + 2048 * 300 + 7.0, arrays) == Baseline((:A300, :A7))
    @test VLBIFiles.Baseline_from_fits(65536 + 2048 * 1000 + 300.0, arrays) == Baseline((:A1000, :A300))
end

@testitem "time_range" tags=[:external_data] setup=[TestData] begin
    using Dates
    using VLBIFiles.IntervalSets
    for f in ["vlba-difx/VLBA_BL178AC_bl178ac_BIN0_SRC0_0_111228T171125.excerpt.idifits",
              "vlba-difx/VLBA_BK255AQ_bk255aq_BIN0_SRC0_0_260127T224017.excerpt.idifits",
              "jive/ep075f_WSRT.IDI1"]
        uv = VLBIFiles.load(VLBIFiles.UVData, testdata(f))
        ts = uvtable_wide(uv).datetime
        @test issorted(ts)
        @test VLBIFiles.time_range(uv) == first(ts)..last(ts)
    end
    @test VLBIFiles.time_range(VLBIFiles.load(VLBIFiles.UVData, testdata("vlba-difx/VLBA_BL178AC_bl178ac_BIN0_SRC0_0_111228T171125.excerpt.idifits"))) ==
          DateTime(2011, 12, 12, 1, 50, 48)..DateTime(2011, 12, 13, 1, 50, 11)
    @test_throws "0 HDUs named UV_DATA" VLBIFiles.time_range(VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits")))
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
    # The lazy path does not scale the data array, so it must refuse this file rather than hand back
    # raw values: it is the only reader of BSCALE/BZERO (the eager path lets CFITSIO's ffgpve scale).
    @test_throws AssertionError VLBIFiles.lazycolumntable(GroupedHDU(f_mod2.fitsfile, 1))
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
    @test result.DATA == result_orig.DATA

    # The lazy path is the one that actually reads BSCALE (the eager path leaves scaling to CFITSIO),
    # so it is where the default matters: an absent keyword must read as 1.0, not refuse the file.
    lazy = VLBIFiles.lazycolumntable(GroupedHDU(f2.fitsfile, 1))
    @test vec(lazy.DATA[1]) == vec(selectdim(result_orig.DATA, ndims(result_orig.DATA), 1))
    @test vec(lazy.DATA[end]) == vec(selectdim(result_orig.DATA, ndims(result_orig.DATA), lastindex(lazy.DATA)))
    close(f2)
    rm(tmpfile)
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

    # PSCALn/PZEROn scale the GROUP PARAMETER columns only, never .DATA, so the defaulting this item
    # is about shows up in BASELINE (PSCAL4) and the second DATE column (PZERO6, read as `_DATE`) —
    # compare every column, not just .DATA.
    @test keys(result) === keys(result_orig)
    @test result == result_orig
end

@testitem "antenna catalog" tags=[:external_data] setup=[TestData] begin
    using LinearAlgebra

    cat = VLBIFiles.ngehtsim_antenna_catalog()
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
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/SR1_3C279_2017_101_hi_hops_netcal_StokesI.uvfits"))
    fits_smt = only(filter(a -> a.name == :AZ, values(only(uv.ant_arrays).antennas)))
    cat_smt = only(filter(a -> a.name == :SMT, cat))
    @test norm(fits_smt.xyz - cat_smt.xyz) < 100  # meters

    fits_jcmt = only(filter(a -> a.name == :JC, values(only(uv.ant_arrays).antennas)))
    cat_jcmt = only(filter(a -> a.name == :JCMT, cat))
    @test norm(fits_jcmt.xyz - cat_jcmt.xyz) < 100  # meters
end

@testitem "ngEHTsim unknown antenna metadata" begin
    @test VLBIFiles._parse_mount_type("future mount") ===
          VLBIFiles.VLBIData.AntennaMountType.Unknown
    @test VLBIFiles._parse_poltypes("future basis") === (:U, :U)
end

# `allocs` measures inside its own compiled loop: a bare top-level `@allocated m[i,j]` boxes the
# non-const local result and reports a spurious allocation.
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
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits"))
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
        uv = VLBIFiles.load(VLBIFiles.UVData, path)
        wt = VLBIFiles.uvtable_wide(uv)
        @test propertynames(wt) ⊇ (:baseline, :datetime, :uvw, :source, :source_id, :visibility, :weight)
        @test wt.baseline isa AbstractVector{<:Baseline{Symbol}}
        @test wt.datetime isa AbstractVector{DateTime}
        @test eltype(wt.uvw) <: SVector{3,<:Quantity}
        @test eltype(wt.int_time) == typeof(1f0u"s")
        row = wt[1]
        @test axiskeys(row.visibility, :stokes) == uv.header.stokes
        @test length(axiskeys(row.visibility, :freq)) == sum(fw -> fw.nchan, uv.freq_windows)
        @test row.visibility isa KeyedArray && row.weight isa KeyedArray
    end
end

@testitem "multi-source FITS-IDI" tags=[:external_data] setup=[TestData] begin
    # SOURCE lists the whole experiment's catalogue (4 entries, the `PT` ones never observed here) while
    # the data carry ids 2 and 4 only -- the ids a wide table maps through are not 1:n.
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("astrogeo/VLBA_BD152IE_gatedie_BIN0_SRC0_0_121231T205433.excerpt.idifits"))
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

@testitem "multi-source UVFITS" tags=[:external_data] setup=[TestData] begin
    # The per-row SOURCE parameter indexes the AIPS SU catalogue; OBJECT is only a file label.
    using SkyCoords: ICRSCoords
    using Unitful, UnitfulAngles
    refused = "multi-source UVFITS has per-source phase centres"

    # casacore writes RA in (-180°, 180°]
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("misc/mirsplit.excerpt.UVFITS"))
    @test uv.header.object == "MULTI"
    srcs = VLBIFiles.sources(uv)
    @test collect(keys(srcs)) == [1]
    @test srcs[1].name == Symbol("3C454.3")
    @test srcs[1].coords ≈ ICRSCoords(343.4906166666665u"°", 16.148211388888914u"°") atol=1e-12
    wt = VLBIFiles.uvtable_wide(uv)
    @test length(wt) == 3983
    @test unique(zip(wt.source_id, wt.source)) == [(1, Symbol("3C454.3"))]
    @test_throws refused ICRSCoords(uv; kind=:crval)

    # the catalogue lists 4 sources; these excerpts' rows observe source 1 only
    for rel in ("misc/05BBA01_VENUS22.LTA_LL.1FITS.excerpt.fits", "misc/05BBA01_VENUS22.LTB_LL.1FITS.excerpt.fits")
        uv = VLBIFiles.load(VLBIFiles.UVData, testdata(rel))
        @test uv.header.object == "MULTI"
        srcs = VLBIFiles.sources(uv)
        @test collect(keys(srcs)) == 1:4
        @test [s.name for s in srcs] == Symbol.(["3C48", "0318+164", "VENUS-22", "3C147"])
        @test srcs[3].coords ≈ ICRSCoords(44.673778440733024u"°", 19.70048014302835u"°") atol=1e-12
        wt = VLBIFiles.uvtable_wide(uv)
        @test length(wt) == 19112
        @test unique(zip(wt.source_id, wt.source)) == [(1, Symbol("3C48"))]
        @test_throws refused ICRSCoords(uv; kind=:crval)
    end

    # names come from the catalogue even when OBJECT names the source differently
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("misc/sma_masses/Per35.SWARM.1.3mm.s1.lsb.1.151006.uvfits"))
    @test uv.header.object == "Per35"
    src = only(VLBIFiles.sources(uv))
    @test src.name == :PER35
    @test src.coords ≈ ICRSCoords(52.154542207717896u"°", 31.225194931030273u"°") atol=1e-12
    @test_throws refused ICRSCoords(uv; kind=:crval)
end

@testitem "source catalogue helpers (unit)" begin
    using Unitful
    uv = (; path = "x.fits", freq_windows = [VLBIFiles.FrequencyWindow(1, 1, 8f9u"Hz", 8f6u"Hz", 4, 1, 1f0)])   # 2 MHz channels
    ok(rows) = VLBIFiles._assert_negligible_freqoff(rows, uv) === nothing
    @test ok((; FREQOFF = [[0.0, 0.0], [0.0, 0.0]]))
    @test ok((; FREQOFF = [[-1.0609978955e-314, 0.0]]))   # subnormal writer residue
    @test ok((; FREQOFF = [0.0, 0.0]))                     # one band: a scalar per source
    @test ok((; SOURCE = ["A"]))                           # no FREQOFF column
    @test_throws "per-source frequency offsets are not supported" ok((; FREQOFF = [[0.0, 2e3]]))

    srcs = VLBIFiles.Dictionaries.dictionary([1 => (; name = :A), 3 => (; name = :B)])
    @test (@test_logs VLBIFiles._row_sources(srcs, [3, 1, 3], uv)) == [:B, :A, :B]
    @test (@test_logs (:warn, r"source ids absent from the source catalogue") VLBIFiles._row_sources(srcs, [1, 2, 2], uv)) == [:A, nothing, nothing]
end

@testitem "FITS-IDI subnormal FREQOFF" tags=[:external_data] setup=[TestData] begin
    # FREQOFF = -1.06e-314 Hz here: physically zero, so the catalogue reads
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("vsop/v050c.fits.1-8"))
    @test only(VLBIFiles.sources(uv)).name == Symbol("1011+496")
end

@testitem "coherencymatrices" tags=[:external_data] setup=[TestData] begin
    using AxisKeys, StaticArrays
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits"))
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
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/paper_zen.uvfits"))
    logger = Test.TestLogger()
    Logging.with_logger(logger) do
        VLBIFiles.uvtable_wide(uv)
    end
    n = count(r -> occursin("not time-sorted", r.message), logger.logs)
    @test n == 1
end

@testmodule PageCache begin
    using VLBIFiles: Mmap
    export evict!, resident

    "Whether each page of the mapping `data` is in memory."
    function resident(data::Vector{UInt8})
        v = zeros(UInt8, cld(length(data), Mmap.PAGESIZE))
        GC.@preserve data systemerror("mincore",
            ccall(:mincore, Cint, (Ptr{Cvoid}, Csize_t, Ptr{UInt8}), pointer(data), length(data), v) != 0)
        isodd.(v)
    end

    "Drop the file `path`, mapped as `data`, from this process's mapping and from the page cache (Linux)."
    function evict!(data::Vector{UInt8}, path)
        GC.@preserve data systemerror("madvise",
            ccall(:madvise, Cint, (Ptr{Cvoid}, Csize_t, Cint), pointer(data), length(data), Mmap.MADV_DONTNEED) != 0)
        open(path) do io
            systemerror("fsync", ccall(:fsync, Cint, (Cint,), fd(io)) != 0)
            err = ccall(:posix_fadvise, Cint, (Cint, Int64, Int64, Cint), fd(io), 0, 0, 4)  # POSIX_FADV_DONTNEED
            err == 0 || systemerror("posix_fadvise", err)
        end
        # tmpfs keeps its files in memory
        any(resident(data)) && error("$path stays in memory after eviction: is the temporary directory on tmpfs? " *
                                     "Set TMPDIR to a disk-backed directory")
        nothing
    end
end

@testitem "prefetch!" setup=[PageCache] skip=!Sys.islinux() begin
    using VLBIFiles: Mmap
    using StructArrays
    using DataManipulation: mapview, flatmap
    @testset for leaf in (:table, :groups)
        path, io = mktemp()
        write(io, rand(UInt8, 24 * 2^20)); close(io)
        data = Mmap.mmap(path, Vector{UInt8})
        evict!(data, path)
        start, rowbytes, nrows = 2880, 3 * Mmap.PAGESIZE + 100, 1000      # a FITS-like unaligned data start
        col = leaf === :table ?
            VLBIFiles.MmapColumn{Int32, Int32}(VLBIFiles.MmapTableContext(path, data, start, rowbytes, nrows), 0, 1) :
            VLBIFiles.MmapGroupColumn{Float32}(VLBIFiles.MmapGroupContext(data, start, rowbytes, 1, 4, 1, nrows),
                                               0, 1, 1.0, 0.0)
        pages(r) = (start + (r - 1) * rowbytes) ÷ Mmap.PAGESIZE + 1 : cld(start + r * rowbytes, Mmap.PAGESIZE)
        # through a SubArray, a MappedArray and a StructArray with an in-memory component; rows 1, 9, 10 and a run
        # longer than one readahead window
        wanted = [9, 10, 1, 101:600...]
        x = StructArray((a = view(mapview(identity, col), wanted), b = 1:length(wanted)))
        @test VLBIFiles.prefetch!(x, eachindex(wanted)) === nothing
        want = flatmap(pages, wanted)
        @test timedwait(() -> all(resident(data)[want]), 10) === :ok
        @test !any(resident(data)[pages(5)])
        @test_throws BoundsError VLBIFiles.prefetch!(col, [nrows + 1])
        finalize(data); rm(path)
    end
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

@testitem "FITS-IDI seconds TUNIT (unit)" begin
    using VLBIFiles.FITSIO: FITSHeader

    # one UVW column with the given TUNIT card; `nothing` writes no card at all
    hdr(unit) = FITSHeader(["TFIELDS", "TTYPE1", (unit === nothing ? () : ("TUNIT1",))...],
                           Any[1, "UU", (unit === nothing ? () : (unit,))...],
                           fill("", unit === nothing ? 2 : 3))
    ok(unit) = VLBIFiles._assert_seconds(hdr(unit), (:UU,)) === nothing

    # 'SECONDS' is what every real-observation file writes, and the case it is written in is not a
    # unit: Obit's ASDM→FITS-IDI converter writes 'seconds' for the very same light-travel seconds
    @test ok("SECONDS")
    @test ok("seconds")
    @test ok("Seconds")
    @test ok("SECOND") && ok("second") && ok("SEC") && ok("sec") && ok("s") && ok("S")
    @test ok("SECONDS ") && ok("  seconds")     # TUNIT is a padded FITS string
    # an all-blank card carries no unit, exactly like the absent card older files have
    @test ok("        ")
    @test ok("")
    @test ok(nothing)

    # a genuinely different unit is still a hard error: UVW are decoded as seconds downstream
    @test_throws "TUNIT=METERS" VLBIFiles._assert_seconds(hdr("METERS"), (:UU,))
    @test_throws "SECONDS, SECOND, S, SEC" VLBIFiles._assert_seconds(hdr("METERS"), (:UU,))
    @test_throws "TUNIT=M" VLBIFiles._assert_seconds(hdr("M"), (:UU,))
    @test_throws "TUNIT=lambda" VLBIFiles._assert_seconds(hdr("lambda"), (:UU,))

    # every UVW column is checked, not just the first
    h3 = FITSHeader(["TFIELDS", "TTYPE1", "TUNIT1", "TTYPE2", "TUNIT2", "TTYPE3", "TUNIT3"],
                    Any[3, "UU", "seconds", "VV", "SECONDS", "WW", "        "], fill("", 7))
    @test VLBIFiles._assert_seconds(h3, (:UU, :VV, :WW)) === nothing
    h3m = FITSHeader(["TFIELDS", "TTYPE1", "TUNIT1", "TTYPE2", "TUNIT2", "TTYPE3", "TUNIT3"],
                     Any[3, "UU", "seconds", "VV", "METERS", "WW", "seconds"], fill("", 7))
    @test_throws "column VV has TUNIT=METERS" VLBIFiles._assert_seconds(h3m, (:UU, :VV, :WW))

    # INTTIM is optional; when present it follows the same absent/blank/seconds rule as UVW.
    @test VLBIFiles._assert_seconds(hdr("SECONDS"), (:UU,)) === nothing
    for unit in (nothing, "", " ", "SECONDS", "SECOND", "SEC", "S")
        h = FITSHeader(["TFIELDS", "TTYPE1", "TUNIT1", "TTYPE2",
                        (unit === nothing ? () : ("TUNIT2",))...],
                       Any[2, "UU", "SECONDS", "INTTIM",
                           (unit === nothing ? () : (unit,))...],
                       fill("", unit === nothing ? 4 : 5))
        @test VLBIFiles._assert_seconds(h, (:UU, :INTTIM)) === nothing
    end
    hday = FITSHeader(["TFIELDS", "TTYPE1", "TUNIT1", "TTYPE2", "TUNIT2"],
                      Any[2, "UU", "SECONDS", "INTTIM", "DAYS"], fill("", 5))
    @test_throws "column INTTIM has TUNIT=DAYS" VLBIFiles._assert_seconds(hday, (:UU, :INTTIM))
end

@testitem "FITS-IDI INTTIM TUNIT reader" tags=[:external_data] setup=[TestData] begin
    using Unitful
    using VLBIFiles: FITSIO
    using VLBIFiles.FITSIO: FITS, read_header, write_key, fits_movabs_hdu, fits_assert_ok

    path = testdata("vlba-difx",
        "VLBA_BK255AQ_bk255aq_BIN0_SRC0_0_260127T224017.excerpt.idifits")
    function tunit_key(path)
        FITS(path) do fits
            header = read_header(fits["UV_DATA"])
            j = only(i for i in 1:header["TFIELDS"] if strip(header["TTYPE$i"]) == "INTTIM")
            "TUNIT$j"
        end
    end
    function with_tunit(f, path, value)
        mktempdir() do dir
            copy = joinpath(dir, basename(path))
            cp(path, copy)
            key = tunit_key(copy)
            FITS(copy, "r+") do fits
                hdu = fits["UV_DATA"]
                if value === nothing
                    fits_movabs_hdu(hdu.fitsfile, hdu.ext)
                    status = Ref{Cint}(0)
                    @ccall FITSIO.libcfitsio.ffdkey(hdu.fitsfile.ptr::Ptr{Cvoid},
                        key::Cstring, status::Ref{Cint})::Cint
                    fits_assert_ok(status[])
                else
                    write_key(hdu, key, value)
                end
            end
            f(copy)
        end
    end

    @test first(uvtable_wide(VLBIFiles.load(VLBIFiles.UVData, path)).int_time) == 2u"s"
    for unit in ("", nothing)
        with_tunit(path, unit) do copy
            @test first(uvtable_wide(VLBIFiles.load(VLBIFiles.UVData, copy)).int_time) == 2u"s"
        end
    end
    with_tunit(path, "DAYS") do copy
        @test_throws "column INTTIM has TUNIT=DAYS" uvtable_wide(VLBIFiles.load(VLBIFiles.UVData, copy))
    end
    mktempdir() do dir
        copy = joinpath(dir, basename(path))
        cp(path, copy)
        FITS(copy, "r+") do fits
            hdu = fits["UV_DATA"]
            fits_movabs_hdu(hdu.fitsfile, hdu.ext)
            colnum = FITSIO.Libcfitsio.fits_get_colnum(hdu.fitsfile, "INTTIM")
            status = Ref{Cint}(0)
            @ccall FITSIO.libcfitsio.ffdcol(hdu.fitsfile.ptr::Ptr{Cvoid},
                colnum::Cint, status::Ref{Cint})::Cint
            fits_assert_ok(status[])
        end
        @test !hasproperty(uvtable_wide(VLBIFiles.load(VLBIFiles.UVData, copy)), :int_time)
    end
end

@testitem "FITS axis helpers" begin
    using VLBIFiles.FITSIO: FITSHeader

    hdr = FITSHeader(["NAXIS", "CTYPE1", "CTYPE10"], Any[10, "FIRST", "TARGET"], fill("", 3))
    @test VLBIFiles.axis_ind(hdr, "TARGET") == 10
end

@testitem "UVData without an antenna table" begin
    using VLBIFiles.FITSIO: FITS, FITSHeader
    mktempdir() do dir
        path = joinpath(dir, "no_antennas.fits")
        hdr = FITSHeader(
            ["CTYPE1", "CRVAL1", "CDELT1", "CRPIX1",
             "CTYPE2", "CRVAL2", "CDELT2", "CRPIX2",
             "CTYPE3", "CRVAL3", "CDELT3", "CRPIX3",
             "CTYPE4", "CRVAL4", "CTYPE5", "CRVAL5", "DATE-OBS", "OBJECT"],
            Any["COMPLEX", 1.0, 1.0, 1.0,
                "STOKES", -1.0, 1.0, 1.0,
                "FREQ", 1e9, 1e6, 1.0,
                "RA", 0.0, "DEC", 0.0, "2026-01-09", "TEST"],
            fill("", 18),
        )
        FITS(path, "w") do fits
            VLBIFiles.FITSIO.write(fits, zeros(Float32, 3, 1, 1, 1, 1); header=hdr)
        end

        uv = VLBIFiles.load(VLBIFiles.UVData, path)
        @test isempty(uv.ant_arrays)
        @test eltype(uv.ant_arrays) === VLBIFiles.AntArray
    end
end

@testitem "parse_fits_date" begin
    using Dates
    @test @inferred(VLBIFiles.parse_fits_date("2026-01-09")) == Date(2026, 1, 9)
    @test VLBIFiles.parse_fits_date("2026-01-09T22:40:17") == Date(2026, 1, 9)
    @test VLBIFiles.parse_fits_date("24/12/10") == Date(1910, 12, 24)   # old DD/MM/YY form
end

@testitem "FITS-IDI auxiliary tables" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, UnitfulAstro, UnitfulAngles, StaticArrays
    using VLBIFiles.FITSIO: FITS
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/BL146_1.fits"))

    ν = frequency.(uv.freq_windows)
    @test ν ≈ [8.40549, 8.41349, 8.42149, 8.42949]u"GHz"

    # Validate band count even on the all-USB fast path.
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
    @test pc.cable_cal[1] ≈ -2.0622005462646485e-11u"s"  rtol=1e-6
    @test eltype(pc.pcal_1) == SMatrix{2,4,ComplexF32,8}
    # All-USB tones bypass writer classification.
    @test VLBIFiles._corrvers(uv) === nothing
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 4), pc.freq_1, nothing, "PC_FREQ_1") === nothing
    FITS(testdata("pkg-data/BL146_1.fits")) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2, 100, 241)) do k
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 4) &&
                pc.pcal_1[k] == conj.(complex.(reshape(re[:, k], 2, 4), reshape(im[:, k], 2, 4)))
        end
    end

    ts = system_temperature(uv)
    @test length(ts) == 398
    @test ts.tsys_1[1] ≈ [39.29757, 38.861565, 39.64064, 38.759552]u"K"  rtol=1e-6

    gc = gain_curve(uv)
    @test length(gc) == 10
    @test gc.dpfu_1[1] ≈ fill(0.118, 4)u"K/Jy"  rtol=1e-6
    @test gc.dpfu_2[1] ≈ fill(0.116, 4)u"K/Jy"  rtol=1e-6
    @test gc.gain_1[1][1].coeffs == [1, 0, 0, 0, 0, 0] && gc.gain_1[1][1].zenith_angle

    w = weather(uv)
    @test length(w) == 70
    @test w.time[1] == DateTime("2007-08-23T11:44:00")   # TIME = 0.48888889 days from RDATE
    @test w[1].antenna_no == 1
    @test w[1].temperature == 15.1f0u"°C" && w[1].pressure == 983.774f0u"mbar" && w[1].dewpoint == 10.4f0u"°C"
    @test w[1].wind_velocity ≈ 0.32742736f0u"m/s" && w[1].wind_direction == 318.0f0u"°"
    @test !hasproperty(w, :wind_gust)   # not a Memo 114 column, absent from this file

    # Narrow per-band flag rows are widened with a warning: this is the suite's only witness of that path.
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
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    imod = interferometer_model(uv)
    mc = model_comps(uv)
    @test length(imod) == 11196 && length(mc) == 11196
    @test (imod.time, imod.antenna_no, imod.source_rawid) == (mc.time, mc.antenna_no, mc.source_rawid)

    # Auxiliary TIME continues past midnight from RDATE.
    @test length(unique(imod.time)) == 725
    @test extrema(imod.time) == (DateTime("2026-01-09T06:12:00"), DateTime("2026-01-10T06:22:00"))
    @test all(x -> isapprox(x, 120u"s"; rtol=1e-6), imod.interval)   # TIME_INTERVAL is Float32 days

    # the polynomials decompose exactly: total = geometry + atmosphere − clock
    @test maximum(i -> abs(imod.gdelay_1[i][1]*u"s" - (mc.gdelay[i] + mc.atmos[i] - mc.clock_1[i])), eachindex(imod)) ≤ 1e-17u"s"
    @test maximum(i -> abs(imod.grate_1[i][1] - (mc.grate[i] + mc.datmos[i] - mc.dclock_1[i])), eachindex(imod)) ≤ 1e-20
    # no polarization dependence in this correlator model
    @test imod.gdelay_1 == imod.gdelay_2 && imod.pdelay_1 == imod.pdelay_2 && mc.clock_1 == mc.clock_2

    ν = ustrip.(u"Hz", frequency.(uv.freq_windows))
    @test ν == [15112.25, 15240.25, 15368.25, 15496.25] .* 1e6   # band edges (channel 1), not centres
    pderr = maximum(eachindex(imod)) do i
        maximum(b -> abs(imod.pdelay_1[i][1, b] / ν[b] - imod.gdelay_1[i][1]), eachindex(ν))
    end
    @test pderr ≤ 1e-17

    # Consecutive polynomials join at the 120 s interval boundary.
    rowix = Dict((imod.time[i], imod.antenna_no[i], imod.source_rawid[i]) => i for i in eachindex(imod))
    succ = map(eachindex(imod)) do i
        get(rowix, (imod.time[i] + Second(120), imod.antenna_no[i], imod.source_rawid[i]), nothing)
    end
    joined = findall(!isnothing, succ)
    @test length(joined) == 7883
    @test maximum(i -> abs(evalpoly(120.0, Tuple(imod.gdelay_1[i])) - imod.gdelay_1[succ[i]][1]), joined) ≤ 2e-17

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
    uv = VLBIFiles.load(VLBIFiles.UVData, p)

    pc = phase_cal(uv)
    @test length(pc) == 18159
    @test pc.time[1] == DateTime("2026-01-09T06:14:14")
    @test pc.interval[1] ≈ 30u"s"  rtol=1e-6
    # two tones per band, 95 MHz apart, the same all session and for both polarizations
    @test allequal(pc.freq_1) && pc.freq_1 == pc.freq_2
    @test pc.freq_1[1] ≈ [15129 15257 15385 15513; 15224 15352 15480 15608]u"MHz"
    @test pc.freq_1[1][:, 1] .+ (0:3)' .* 128u"MHz" ≈ pc.freq_1[1]
    @test pc.pcal_1[1][1, 1] === -0.0025232236f0 + 0.00016750582f0im
    # All-USB tones bypass writer classification.
    @test all(fw -> fw.sideband == 1, uv.freq_windows)
    @test VLBIFiles._corrvers(uv) == "DIFX-2.9.0" && VLBIFiles._difx_version("DIFX-2.9.0") ≥ v"2.1"
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 4), pc.freq_1, "DIFX-2.9.0", "PC_FREQ_1") === nothing
    FITS(p) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2, 5000, length(pc))) do k
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 4) &&
                pc.pcal_1[k] == conj.(complex.(reshape(re[:, k], 2, 4), reshape(im[:, k], 2, 4)))
        end
    end
    # CABLE_CAL is sampled once per scan; difx2fits NaNs the last record of each scan
    @test pc.cable_cal[1] ≈ -1.3554585e-9u"s"  rtol=1e-6
    @test eltype(pc.cable_cal) === typeof(1.0u"s")
    @test count(isnan, pc.cable_cal) == 3298
    @test !any(isinf, pc.cable_cal)

    ts = system_temperature(uv)
    @test length(ts) == 15909
    @test ts.time[1] == DateTime("2026-01-09T06:14:18")
    @test ts.tsys_1[1] ≈ [58.85, 54.29, 59.77, 75.33]u"K"  rtol=1e-6
    @test ts.tsys_2[1] ≈ [58.39, 53.90, 57.63, 69.68]u"K"  rtol=1e-6

    gc = gain_curve(uv)
    @test length(gc) == 10
    @test gc.dpfu_1[1][1] ≈ 0.112u"K/Jy"  rtol=1e-6
    @test gc.dpfu_2[1][1] ≈ 0.108u"K/Jy"  rtol=1e-6
    @test gc.gain_1[1][1].coeffs ≈ [1.0, -0.0005401, 0, 0, 0, 0]  rtol=1e-6
    @test gc.gain_1[9][1].coeffs ≈ [1.0, -0.0001604, 0, 0, 0, 0]  rtol=1e-6
    # Y_TYP = 2: the polynomial is in zenith angle, so the curve is 1 at the zenith and falls toward the horizon
    @test gc.gain_1[1][1](π / 2) == 1
    @test gc.gain_1[1][1](deg2rad(30)) ≈ 1 - 0.0005401 * 60  rtol=1e-6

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
    # `nothing` means absent; `Float32[]` represents a zero-repeat column.
    tbl(t1, t2) = StructArray((; TSYS_1 = [t1], (t2 === nothing ? (;) : (; TSYS_2 = [t2]))...))
    npol(t, h) = VLBIFiles._npol(t, h, "SYSTEM_TEMPERATURE", (:TSYS_2,))
    band = Float32[1, 2]

    @test npol(tbl(band, nothing), hdr(1)) == 1
    @test npol(tbl(band, band), hdr(2)) == 2
    @test npol(tbl(band, Float32[]), hdr(1)) == 1

    # Column shape must agree with NO_POL.
    @test_throws "NO_POL=2" npol(tbl(band, nothing), hdr(2))          # nothing to read from
    @test_throws "NO_POL=2" npol(tbl(band, Float32[]), hdr(2))        # ...nor from a zero-repeat column
    @test_throws "NO_POL=1" npol(tbl(band, band), hdr(1))             # a populated column it disowns

    @test_throws "no NO_POL" npol(tbl(band, nothing), hdr(nothing))
    @test_throws "NO_POL=0" npol(tbl(band, nothing), hdr(0))
    @test_throws "NO_POL=4" npol(tbl(band, band), hdr(4))

    # Empty tables rely on NO_POL alone.
    empt(t2) = StructArray((; TSYS_1 = Vector{Float32}[], (t2 ? (; TSYS_2 = Vector{Float32}[]) : (;))...))
    @test npol(empt(false), hdr(1)) == 1
    @test npol(empt(true), hdr(1)) == 1
    @test npol(empt(true), hdr(2)) == 2
    @test_throws "NO_POL=2" npol(empt(false), hdr(2))
end

@testitem "FITS-IDI single-polarization aux tables (NO_POL=1)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, UnitfulAstro, StaticArrays
    using VLBIFiles.FITSIO: FITS

    # The dual-polarization contrast is the `FITS-IDI auxiliary tables` item on BL146_1, whose exact
    # `propertynames` tuples already pin every `*_2` column this item asserts the absence of.
    pl, pk, pv =testdata("astrogeo/leotest+1.5us.fits"), testdata("misc/K08161.0.FITS"),
                 testdata("vsop/v050c.fits.1-8")

    uv = VLBIFiles.load(VLBIFiles.UVData, pl)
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
    ν = ustrip.(u"Hz", frequency.(uv.freq_windows))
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

    uvk = VLBIFiles.load(VLBIFiles.UVData, pk)
    @test length(interferometer_model(uvk)) == 4 && !hasproperty(interferometer_model(uvk), :gdelay_2)
    mck = model_comps(uvk)
    @test length(mck) == 4 && !hasproperty(mck, :clock_2)
    @test mck.time[1] == DateTime("2008-06-09T07:00:00")
    @test mck.atmos[1] ≈ 1.2618856429456137e-8u"s" && mck.clock_1[1] ≈ 2.6321200000001123e-5u"s"
    gck = gain_curve(uvk)
    @test isempty(gck) && !hasproperty(gck, :dpfu_2)

    uvv = VLBIFiles.load(VLBIFiles.UVData, pv)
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
    @test pc.cable_cal[1] ≈ -7.42640869140625e-10u"s"
    FITS(pv) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2)) do k
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 3, 2) &&
                pc.pcal_1[k] == conj.(complex.(reshape(re[:, k], 3, 2), reshape(im[:, k], 3, 2)))
        end
    end

    tsv = system_temperature(uvv)
    @test length(tsv) == 6 && !hasproperty(tsv, :tsys_2)
    @test propertynames(tsv) == (:time, :interval, :source_rawid, :antenna_no, :tsys_1)
    @test tsv.tsys_1[1] ≈ [56.566113, 58.806274]u"K"  rtol=1e-6

    gcv = gain_curve(uvv)
    @test length(gcv) == 4 && !hasproperty(gcv, :dpfu_2) && !hasproperty(gcv, :gain_2)
    @test gcv.antenna_no == [1, 2, 3, 6]   # BR, HN, NL and SC: the stations with a curve
    @test gcv.dpfu_1[1] ≈ fill(0.128, 2)u"K/Jy"  rtol=1e-6
    @test gcv.gain_1[1][1].coeffs == [1, 0, 0, 0, 0, 0]
end

@testitem "GainCurve: the variable is Y_TYP's, coefficients past NTERM are dropped, X_TYP must be 0" begin
    using VLBIFiles: GainCurve
    using StaticArrays
    c = SVector{4,Float32}(0.5, 0.01, 7, 9)
    za = GainCurve(c, 2, 0, 2)
    el = GainCurve(c, 2, 0, 1)
    @test za.coeffs == [0.5f0, 0.01f0, 0, 0] && za.zenith_angle && !el.zenith_angle
    @test za(deg2rad(30)) ≈ 0.5 + 0.01 * 60 && el(deg2rad(30)) ≈ 0.5 + 0.01 * 30
    @test_throws "X_TYP 4" GainCurve(c, 2, 4, 2)
    @test_throws "Y_TYP 3" GainCurve(c, 2, 0, 3)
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
    # the cutoff itself: the DiFX 2.1 release fixed both PHASE-CAL bugs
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
    @test @inferred(VLBIFiles._tone_order(asc[1][:, 2])) === VLBIFiles.tone_ascending
    @test @inferred(VLBIFiles._tone_order(desc[1][:, 2])) === VLBIFiles.tone_descending

    # all-USB files: the fast path, whatever the writer
    @test ops(nothing, asc, "DIFX-2.0.1") === nothing
    @test ops(nothing, asc, nothing) === nothing
    @test ops([false, false], asc, nothing) == fill(VLBIFiles.tone_unchanged, 2)
    @test ops([false, true], SMatrix{2,2,Float64}[], nothing) === nothing   # no rows to classify

    # descending PC_FREQ: the classic (AIPS PCCOR) convention — values conjugated, and freq reversed
    # along with them. Independent of the writer version, which such files need not carry.
    @test ops([false, true], desc, nothing) == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_and_freqs]
    @test ops([false, true], desc, "DIFX-2.0.1") == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_and_freqs]
    @test ops([false, true], desc, "DIFX-2.8.1") == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_and_freqs]

    # ascending PC_FREQ: the difx2fits classes, separated by the DiFX 2.1 fixes and nothing else
    @test ops([false, true], asc, "DIFX-2.0.1") == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only]
    @test ops([false, true], asc, "DiFX-1.5.4") == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only]
    @test ops([false, true], asc, "DIFX-2.1") == fill(VLBIFiles.tone_unchanged, 2)
    @test ops([false, true], asc, "DIFX-2.1.1") == fill(VLBIFiles.tone_unchanged, 2)
    @test ops([false, true], asc, "DIFX-2.8.1") == fill(VLBIFiles.tone_unchanged, 2)

    # the RadioAstron branch names no release but is a known writer, of the pre-2.1 class
    @test ops([false, true], asc, "DiFX-ra") == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only]
    @test ops([false, true], asc, "DIFX-RA") == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only]
    @test ops([false, true], desc, "DiFX-ra") == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_and_freqs]

    # a band with a single tone has no ordering to read at all: the classic convention's descending
    # PC_FREQ can never show up in it, so no file of that shape can pin the phase sense — such a band
    # is returned untransformed, loudly, rather than refused for a version it could never be told by
    one = [SMatrix{1,2,Float64}(1.0e9, 2.0e9)]
    @test (@test_warn "single tone" ops([false, true], one, nothing)) == fill(VLBIFiles.tone_unchanged, 2)
    @test (@test_warn "single tone" ops([false, true], one, "DIFX-trunk")) == fill(VLBIFiles.tone_unchanged, 2)
    @test ops([false, true], one, "DIFX-2.0.1") == [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only]
    @test ops([false, true], one, "DIFX-2.8.1") == fill(VLBIFiles.tone_unchanged, 2)

    # ...and an ascending band whose writer is unknown is a hard error, not a coin flip
    @test_throws "ascending tone frequencies of an unknown writer" ops([false, true], asc, nothing)
    @test_throws "no CORRVERS HISTORY card" ops([false, true], asc, nothing)
    @test_throws "CORRVERS = DIFX-trunk names no release" ops([false, true], asc, "DIFX-trunk")

    # a band that is neither strictly ascending nor strictly descending belongs to no class
    @test_throws "neither strictly ascending nor strictly descending" ops([false, true], [row(2.0e9, 2.0e9)], "DIFX-2.0.1")
    @test_throws "neither strictly ascending nor strictly descending" ops([false, true],
        [SMatrix{3,2,Float64}(1e9, 1.1e9, 1.2e9, 2.0e9, 2.2e9, 2.1e9)], "DIFX-2.0.1")
    # ...nor does one whose order flips from row to row
    @test_throws "not consistently monotonic" ops([false, true], [asc[1], desc[1]], "DIFX-2.0.1")

    # NaN-padded tone axis: an error exactly when the band gets reversed, since the padding sits at
    # the start of the axis and reversing would pair the tones with the wrong frequencies
    nanasc = [SMatrix{2,2,Float64}(1.0e9, 1.1e9, NaN, 2.1e9)]
    nandesc = [SMatrix{3,2,Float64}(1e9, 1.1e9, 1.2e9, NaN, 2.1e9, 2.0e9)]
    @test_throws "NaN-padded" ops([false, true], nanasc, "DIFX-2.0.1")
    @test_throws "NaN-padded" ops([false, true], nandesc, nothing)
    @test ops([false, true], nanasc, "DIFX-2.8.1") == fill(VLBIFiles.tone_unchanged, 2)
end

@testitem "PHASE-CAL sideband transforms (unit)" begin
    using StaticArrays

    # [tone, band] phasors of a 2-band file, band 2 lower-sideband: whichever class it belongs to, the
    # values end up conjugated and reversed in tone order. The tone-pair delay is therefore untouched
    # and the band-centre phase is negated.
    m = SMatrix{2,2,ComplexF32}(cis(0.3f0), cis(1.1f0), cis(-0.4f0), cis(0.9f0))
    @test VLBIFiles._tones_to_sky(m, nothing) === m
    @test VLBIFiles._tones_to_sky(m, fill(VLBIFiles.tone_unchanged, 2)) === m
    f = VLBIFiles._tones_to_sky(m, [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only])
    @test VLBIFiles._tones_to_sky(m, [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_and_freqs]) === f
    @test f[:, 1] == m[:, 1]                                  # USB band untouched
    @test f[:, 2] == conj.(reverse(m[:, 2]))                  # LSB band conjugated and reversed
    pairdelay(x) = rem(angle(x[2]) - angle(x[1]), 2π, RoundNearest)
    midphase(x) = rem(angle(x[1]) + pairdelay(x) / 2, 2π, RoundNearest)
    @test pairdelay(f[:, 2]) ≈ pairdelay(m[:, 2])  rtol=1e-6  # the tone-pair delay is unchanged...
    @test midphase(f[:, 2]) ≈ -midphase(m[:, 2])   rtol=1e-6  # ...and the band-centre phase negated

    # PC_FREQ moves only for the classic transform, which writes the band descending.
    fr = SMatrix{2,2,Float64}(1.0e9, 1.1e9, 2.1e9, 2.0e9)
    @test VLBIFiles._tonefreqs_to_sky(fr, nothing) === fr
    @test VLBIFiles._tonefreqs_to_sky(fr, [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only]) === fr
    fs = VLBIFiles._tonefreqs_to_sky(fr, [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_and_freqs])
    @test fs[:, 1] == fr[:, 1] && fs[:, 2] == reverse(fr[:, 2]) && issorted(fs[:, 2])

    # the returned-table invariant of the classic class: `freq[:, b]` ascends and `pcal[t, b]` is
    # still the (conjugated) phasor of `freq[t, b]` it was paired with on disk
    vs = VLBIFiles._tones_to_sky(m, [VLBIFiles.tone_unchanged, VLBIFiles.tone_values_and_freqs])
    @test all(t -> fs[t, 2] == fr[3 - t, 2] && vs[t, 2] == conj(m[3 - t, 2]), 1:2)
end

@testitem "FITS-IDI lower-sideband acceptance (BL178AC)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, Statistics, AxisKeys
    using VLBIFiles.FITSIO: FITS

    # the published excerpt keeps this scan and every auxiliary table verbatim, so every assertion
    # below holds on it exactly as on the original it was cut from
    p = testdata("vlba-difx/VLBA_BL178AC_bl178ac_BIN0_SRC0_0_111228T171125.excerpt.idifits")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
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
    @test delays ≈ [-90.411451, -82.163855, -89.645493, -99.047372,
                    -107.896441, -105.698923, -106.339585, -93.010869] rtol=1e-6

    # the tone phasors are on the same convention: a station's instrumental phase wander is common
    # to its whole comb, so the per-IF tone phases of one station correlate positively across sidebands
    pc = phase_cal(uv)
    # DIFX-2.0.1: ascending PC_FREQ, but values conjugated and in reversed tone order (the two
    # difx2fits bugs DiFX 2.1 fixed) — `tone_values_only`, which leaves PC_FREQ alone
    @test VLBIFiles._corrvers(uv) == "DIFX-2.0.1"
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 8), pc.freq_1, "DIFX-2.0.1", "PC_FREQ_1") ==
          [VLBIFiles.tone_values_only, VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only,
           VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only, VLBIFiles.tone_unchanged,
           VLBIFiles.tone_values_only, VLBIFiles.tone_unchanged]
    @test all(m -> issorted(m[:, 1]) && issorted(m[:, 2]), pc.freq_1)   # ascending in every band
    @test pc.freq_1 == pc.freq_2
    FITS(p) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2, 9000, length(pc))) do k
            raw = complex.(reshape(re[:, k], 2, 8), reshape(im[:, k], 2, 8))
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 8) &&            # PC_FREQ verbatim
                pc.pcal_1[k][:, 2:2:8] == conj.(raw[:, 2:2:8]) &&                  # USB bands conjugated
                pc.pcal_1[k][:, 1:2:7] == raw[[2, 1], 1:2:7]                      # LSB reversed
        end
    end
    ks = findall(==(1), pc.antenna_no)
    wrapπ(x) = rem(x, 2π, RoundNearest)
    φ = [(z1 = pc.pcal_1[k][1, b]; z2 = pc.pcal_1[k][2, b];
          wrapπ(angle(z1) + wrapπ(angle(z2) - angle(z1)) / 2)) for k in ks, b in 1:8]
    δ = reduce(hcat, [wrapπ.(φ[:, b] .- angle(sum(cis, φ[:, b]))) for b in 1:8])
    @test [cor(δ[:, b], δ[:, b + 1]) for b in 1:2:7] ≈
          [0.98122573, 0.95807511, 0.95223058, 0.99196342] rtol=1e-6
end

@testitem "FITS-IDI DIFX-2.0.1 PHASE-CAL sidebands (RDV87)" tags=[:external_data] setup=[TestData] begin
    using Unitful
    using VLBIFiles.FITSIO: FITS

    # A second, independent DIFX-2.0.1 witness of the tone convention BL178AC pins, on a different
    # array and band plan: 16 bands alternating USB/LSB (USB first here), NO_POL = 1, and the same
    # two difx2fits bugs DiFX 2.1 fixed — PC_FREQ written as-is, tone values conjugated, and within
    # an LSB band the two tones in reversed order.
    p = testdata("astrogeo/2011_06_28_rdv87_alt_01.excerpt.fits")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    @test uv.header.stokes == [:RR]
    @test map(fw -> fw.sideband, uv.freq_windows) == repeat(Int8[1, -1], 8)

    pc = phase_cal(uv)
    @test length(pc) == 12494
    @test !hasproperty(pc, :freq_2)                        # NO_POL = 1
    @test size(pc.freq_1[1]) == (2, 16)                    # NO_TONES = 2, 16 bands
    @test VLBIFiles._corrvers(uv) == "DIFX-2.0.1"
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 16), pc.freq_1, "DIFX-2.0.1", "PC_FREQ_1") ==
          repeat([VLBIFiles.tone_unchanged, VLBIFiles.tone_values_only], 8)
    @test all(m -> all(issorted, eachcol(m)), pc.freq_1)   # ascending in every band
    FITS(p) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2, 9000, length(pc))) do k
            raw = complex.(reshape(re[:, k], 2, 16), reshape(im[:, k], 2, 16))
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 16) &&    # PC_FREQ verbatim
                pc.pcal_1[k][:, 1:2:15] == conj.(raw[:, 1:2:15]) &&        # USB bands conjugated
                pc.pcal_1[k][:, 2:2:16] == raw[[2, 1], 2:2:16]             # LSB reversed
        end
    end
end

@testitem "FITS-IDI lower-sideband acceptance, DiFX 2.1 (BL178AL)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, Statistics, AxisKeys
    using VLBIFiles.FITSIO: FITS

    # DiFX 2.1 writes ascending, sky-convention PHASE-CAL values.
    p = testdata("vlba-difx/VLBA_BL178AL_bl178al_BIN0_SRC0_0_120712T141309.excerpt.idifits")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    @test map(fw -> fw.sideband, uv.freq_windows) == Int8[-1, 1, -1, 1, -1, 1, -1, 1]
    @test VLBIFiles._corrvers(uv) == "DIFX-2.1"
    nchan = 16

    pc = phase_cal(uv)
    @test length(pc) == 16751
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 8), pc.freq_1, "DIFX-2.1", "PC_FREQ_1") ==
          fill(VLBIFiles.tone_unchanged, 8)
    @test all(m -> issorted(m[:, 1]) && issorted(m[:, 2]), pc.freq_1)   # ascending as written
    @test pc.freq_1 == pc.freq_2
    FITS(p) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2, 9000, length(pc))) do k
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 8) &&
                pc.pcal_1[k] == conj.(complex.(reshape(re[:, k], 2, 8), reshape(im[:, k], 2, 8)))
        end
    end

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
    @test median(cross) ≈ 0.9935995074 rtol=1e-6
    @test count(>(0), cross) == 140
    @test median(same) ≈ 0.9940055182 rtol=1e-6
    @test count(>(0), same) == 105

    @test VLBIFiles._sideband_imsign(uv.freq_windows) ==
          repeat(Int8[1, -1], inner=nchan, outer=4)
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
    @test delays ≈ [79.619572, 78.866719, 51.149076, 37.913325,
                    51.221363, 53.588028, 57.373987, 55.877773] rtol=1e-6
end

@testitem "PHASE-CAL single-tone lower-sideband bands (bw089)" tags=[:external_data] setup=[TestData] begin
    using Unitful, StaticArrays
    using VLBIFiles.FITSIO: FITS

    # VLBA hardware correlator (FXCORVER 4.22, no CORRVERS card) with lower-sideband bands and a
    # PHASE-CAL table of one tone per band. With one tone there is no tone order to read, so AIPS
    # PCCOR's descending-PC_FREQ detector can physically never fire and nothing in the file — nor in
    # any file of this shape — can pin its sideband transform. It stays unchanged with a warning,
    # before the reader's global phase convention is applied.
    p = testdata("astrogeo/2008_05_04_bw089_03.fits")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    @test map(fw -> fw.sideband, uv.freq_windows) == Int8[-1, 1, -1, 1]
    @test VLBIFiles._corrvers(uv) === nothing
    pc = @test_warn "single tone" phase_cal(uv)
    @test length(pc) == 9                       # 9 antennas x 1 record
    @test eltype(pc.pcal_1) == SMatrix{1,4,ComplexF32,4}
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 4), pc.freq_1, nothing, "PC_FREQ_1") ==
          fill(VLBIFiles.tone_unchanged, 4)
    FITS(p) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        fq2, re2, im2 = read(hdu, "PC_FREQ_2"), read(hdu, "PC_REAL_2"), read(hdu, "PC_IMAG_2")
        @test all(1:length(pc)) do k         # every value verbatim, LSB bands included
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 1, 4) &&
                ustrip.(u"Hz", pc.freq_2[k]) == reshape(fq2[:, k], 1, 4) &&
                pc.pcal_1[k] == conj.(complex.(reshape(re[:, k], 1, 4), reshape(im[:, k], 1, 4))) &&
                pc.pcal_2[k] == conj.(complex.(reshape(re2[:, k], 1, 4), reshape(im2[:, k], 1, 4)))
        end
    end
end

@testitem "PHASE-CAL DiFX-ra writer (raes03v)" tags=[:external_data] setup=[TestData] begin
    using Unitful, Statistics, StaticArrays
    using VLBIFiles.FITSIO: FITS

    # The RadioAstron branch uses the pre-2.1 transform.
    p = testdata("astrogeo/2012_04_17_raes03v_C_01.excerpt.fits")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    @test map(fw -> fw.sideband, uv.freq_windows) == Int8[-1, 1]
    @test VLBIFiles._corrvers(uv) == "DiFX-ra"
    @test VLBIFiles._difx_version("DiFX-ra") === nothing      # it names no release, and never will
    pc = phase_cal(uv)
    @test length(pc) == 371
    @test eltype(pc.pcal_1) == SMatrix{2,2,ComplexF32,4}
    @test VLBIFiles._tone_sideband_ops(VLBIFiles._lsb_bands(uv, 2), pc.freq_1, "DiFX-ra", "PC_FREQ_1") ==
          [VLBIFiles.tone_values_only, VLBIFiles.tone_unchanged]
    @test all(m -> issorted(m[:, 1]) && issorted(m[:, 2]), pc.freq_1)   # ascending in every band
    @test pc.freq_1 == pc.freq_2
    FITS(p) do f
        hdu = f["PHASE-CAL"]
        fq, re, im = read(hdu, "PC_FREQ_1"), read(hdu, "PC_REAL_1"), read(hdu, "PC_IMAG_1")
        @test all((1, 2, 200, length(pc))) do k
            raw = complex.(reshape(re[:, k], 2, 2), reshape(im[:, k], 2, 2))
            ustrip.(u"Hz", pc.freq_1[k]) == reshape(fq[:, k], 2, 2) &&   # PC_FREQ verbatim
                pc.pcal_1[k][:, 2] == conj.(raw[:, 2]) &&                 # USB band conjugated
                pc.pcal_1[k][:, 1] == raw[[2, 1], 1]                      # LSB reversed
        end
    end

    wrapπ(x) = rem(x, 2π, RoundNearest)
    midphase(z1, z2) = wrapπ(angle(z1) + wrapπ(angle(z2) - angle(z1)) / 2)
    cors = map(Iterators.product(unique(pc.antenna_no), (pc.pcal_1, pc.pcal_2))) do (a, vals)
        ks = findall(==(a), pc.antenna_no)
        φ = [midphase(vals[k][1, b], vals[k][2, b]) for k in ks, b in 1:2]
        δ = reduce(hcat, [wrapπ.(φ[:, b] .- angle(sum(cis, φ[:, b]))) for b in 1:2])
        cor(δ[:, 1], δ[:, 2])
    end
    @test cors ≈ [0.99992791 0.99993333; 0.99984928 0.99985273;
                  0.40800517 0.90940694; 0.63240854 0.39450529] rtol=1e-6
end

@testitem "PHASE-CAL all-upper-sideband fast path (BD152IE)" tags=[:external_data] setup=[TestData] begin
    using Dates, Unitful, StaticArrays
    using VLBIFiles.FITSIO: FITS

    # Every band of this file is upper-sideband — a property of the observation setup, not of the
    # writer: no sideband transform is classified before the global reader convention is applied.
    p = testdata("astrogeo/VLBA_BD152IE_gatedie_BIN0_SRC0_0_121231T205433.excerpt.idifits")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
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
                pc.pcal_1[k] == conj.(complex.(reshape(re[:, k], 2, 4), reshape(im[:, k], 2, 4))) &&
                pc.pcal_2[k] == conj.(complex.(reshape(re2[:, k], 2, 4), reshape(im2[:, k], 2, 4)))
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
    # reading it is the missing-table error. Its UV_DATA LSB band is all zeros, so only
    # the metadata is worth asserting here.
    p = testdata("misc/V389B.0.excerpt.FITS")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    @test map(fw -> fw.sideband, uv.freq_windows) == Int8[1, -1]
    @test map(fw -> fw.freq, uv.freq_windows) == Float32[1.368e9, 1.432e9]u"Hz"
    # difx2fits of that era spelled the version 'DiFX-1.5.4' — the parser must still place it
    # below the DiFX 2.1 fixes, which is what makes a PHASE-CAL band of such a file `tone_values_only`
    @test VLBIFiles._corrvers(uv) == "DiFX-1.5.4"
    @test VLBIFiles._difx_version(VLBIFiles._corrvers(uv)) == v"1.5.4" < v"2.1"
    @test_throws "No PHASE-CAL table" phase_cal(uv)
    @test length(interferometer_model(uv)) == 1948    # the tables it does have still read
end

@testitem "FITS-IDI DiFX-ra structural corners (RadioAstron RK01AK)" tags=[:external_data] setup=[TestData] begin
    using Unitful
    using VLBIFiles.FITSIO: FITS, read_header

    # A space-VLBI correlator output whose UV_DATA is off the usual grid in three ways: the FREQ axis
    # reference pixel is fractional (CRPIX3 = 0.75, a quarter-channel offset), there is a
    # SPACECRAFT_ORBIT extension nothing maps to, and SYSTEM_TEMPERATURE has no rows at all.
    p = testdata("astrogeo/2013_08_27_rk01ak_L_01.fits")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)

    # REF_FREQ = 1.668 GHz, BANDFREQ = 0 for both bands, CH_WIDTH = 250 kHz, NO_CHAN = 64, and
    # SIDEBAND = [-1, +1]: channel centres are REF_FREQ + (i - 0.75)·CDELT, so the first channel of
    # the ascending band sits a quarter channel (62.5 kHz) above the reference, not on it.
    fws = uv.freq_windows
    @test map(fw -> fw.sideband, fws) == Int8[-1, 1]
    @test all(fw -> fw.nchan == 64 && fw.crpix == 0.75f0, fws)
    @test VLBIFiles.frequencies(fws[2])[[1, end]] ≈ [1.6680625e9, 1.6838125e9]u"Hz"
    @test VLBIFiles.frequencies(fws[1])[[1, end]] ≈ [1.6679375e9, 1.6521875e9]u"Hz"

    # An 820-row extension with no reader: ignored, not an error.
    FITS(p) do f
        @test haskey(f, "SPACECRAFT_ORBIT")
        @test read_header(f["SPACECRAFT_ORBIT"])["NAXIS2"] == 820
    end

    # A dual-polarization file, so the empty table still carries both polarization columns.
    ts = system_temperature(uv)
    @test isempty(ts) && hasproperty(ts, :tsys_1) && hasproperty(ts, :tsys_2)
end

@testitem "UVFITS FQ sign conventions (real files)" tags=[:external_data] setup=[TestData] begin
    using Unitful

    # AIPS TABFQ: an IF descends iff CH WIDTH < 0 or SIDEBAND < 0 -- AIPS itself always writes
    # SIDEBAND = +1 and keeps the direction in the sign of CH WIDTH. These real files cover the
    # combinations. Three of them were too large to publish whole, so the test-data repository
    # carries `.excerpt` copies: fewer visibility groups, every table (`AIPS FQ` included) verbatim,
    # which is all these assertions read.
    withfile(f, rel) = f(testdata(rel))

    # GMRT GVFITS, lower sideband: CH WIDTH = -125000, TOTAL BANDWIDTH = +1.6e7, SIDEBAND = +1.
    # Reference axis from AIPS TABFQ (casacore and pyuvdata agree): step -125000 Hz.
    withfile("misc/05BBA01_VENUS22.LTA_LL.1FITS.excerpt.fits") do p
        fw = only(VLBIFiles.load(VLBIFiles.UVData, p).freq_windows)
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
        fw = only(VLBIFiles.load(VLBIFiles.UVData, p).freq_windows)
        @test fw.sideband == 1
        @test fw.nchan == 128
        frq = VLBIFiles.frequencies(fw)
        @test frq[1] == 244062500u"Hz"
        @test frq[end] == 259937500u"Hz"
        @test issorted(frq)
    end

    # SMA MIR: CH WIDTH < 0 and TOTAL BANDWIDTH < 0 and SIDEBAND = -1; nchan comes from the magnitudes.
    withfile("misc/sma_masses/Per35.SWARM.1.3mm.s1.lsb.1.151006.uvfits") do p
        fw = only(VLBIFiles.load(VLBIFiles.UVData, p).freq_windows)
        @test fw.sideband == -1
        @test fw.nchan == 1024
        @test fw.width == 1.664f9u"Hz"
        frq = VLBIFiles.frequencies(fw)
        @test issorted(frq, rev=true)
        @test frq[1] - frq[end] == 1.662375e9u"Hz"
    end

    # ...and its all-positive upper-sideband twin from the same observation, the control.
    withfile("misc/sma_masses/Per35.SWARM.1.3mm.s1.usb.1.151006.uvfits") do p
        fw = only(VLBIFiles.load(VLBIFiles.UVData, p).freq_windows)
        @test fw.sideband == 1 && fw.nchan == 1024 && fw.width == 1.664f9u"Hz"
        frq = VLBIFiles.frequencies(fw)
        @test issorted(frq)
        @test frq[end] - frq[1] == 1.662375e9u"Hz"
    end

    withfile("misc/sma_masses/SVS13C.sub.SWARM.lsb.s3.170127.excerpt.uvfits") do p
        fw = only(VLBIFiles.load(VLBIFiles.UVData, p).freq_windows)
        @test fw.sideband == -1
        @test fw.nchan == 16384
        @test issorted(VLBIFiles.frequencies(fw), rev=true)
    end

    # CARMA via casacore: CH WIDTH < 0, SIDEBAND = -1, TOTAL BANDWIDTH > 0: descending, since the rule
    # is OR, not XOR.
    withfile("misc/mirsplit.excerpt.UVFITS") do p
        fws = VLBIFiles.load(VLBIFiles.UVData, p).freq_windows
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
    # fixes the element order of that axis (real, imaginary, weight), not its coordinate numbering, so
    # the components are identified by position; AIPS FITLD reads both spellings the same way. Both
    # files below are real observations from the EVN archive and cover the two JIVE correlators.
    pn, pe = testdata("jive/n09q2_1_1-shortened.IDI1"), testdata("jive/ep075f_WSRT.IDI1")
    # SFXC data.
    uv = VLBIFiles.load(VLBIFiles.UVData, pn)
    @test uv.header.stokes == [:LL]
    @test map(fw -> fw.sideband, uv.freq_windows) == fill(Int8(1), 8)
    wt = VLBIFiles.uvtable_wide(uv)
    @test length(wt) == 1062
    vis = [wt.visibility[i][1, k] for i in eachindex(wt), k in 1:8*16]
    @test count(!iszero, vis) == 134400
    @test median(abs.(vis)) ≈ 0.007982046f0 rtol=1e-6
    FITS(pn) do f
        fh = read_header(f["UV_DATA"])
        @test (fh["MAXIS1"], fh["CRVAL1"], fh["CDELT1"], fh["CRPIX1"]) == (3, 0.0, 1.0, 1.0)  # the trigger
        fq = f["FREQUENCY"]
        bandfreq, ch_width = vec(read(fq, "BANDFREQ")), vec(read(fq, "CH_WIDTH"))
        frq = [fh["REF_FREQ"] + bandfreq[b] + (k - 1) * ch_width[b] for b in 1:8 for k in 1:16]
        @test ustrip.(u"Hz", axiskeys(wt.visibility[1], :freq)) == frq
    end

    # WSRT/DZB data.
    uv = VLBIFiles.load(VLBIFiles.UVData, pe)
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
    # within an LSB band) and its per-sideband `_sideband_imsign` (conjugating USB channels). Without
    # the relative sign between sidebands, LSB and USB delays disagree in sign, i.e. the agreement
    # below becomes its own complement.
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
    @test length(strong) == 251
    @test count(i -> sign(tl[i]) == sign(tu[i]), strong) == 234
    @test median(abs(tl[i] - tu[i]) for i in strong) ≈ 0.6299924631 rtol=1e-6
    @test median(abs(tu[i]) for i in strong) ≈ 3.0867044176 rtol=1e-6
end

@testitem "blank FLAG placeholder rows (DZB)" tags=[:external_data] setup=[TestData] begin
    # The DZB FLAG table of every JIVE file holds exactly one row, and that row is the file's blank
    # fill showing through: every integer field is 0x20202020 = 538976288 (four ASCII blanks),
    # TIMERANG is the same bit pattern read as Float32 (1.36e-19), REASON is blank. It is an
    # uninitialised placeholder, not a flag, and it is skipped with a warning.
    p = testdata("jive/ep075f_WSRT.IDI1")
    uv = VLBIFiles.load(VLBIFiles.UVData, p)
    fl = @test_warn "blank" flags(uv)
    @test isempty(fl)
    @test propertynames(fl) == (:antenna_no, :source_rawid, :timerange, :reason)

    # a real flag table of the same era is untouched, and reads without any warning at all
    pb = testdata("astrogeo/2008_05_04_bw089_03.fits")
    fl = @test_logs flags(VLBIFiles.load(VLBIFiles.UVData, pb))
    @test length(fl) == 29
    @test sort(unique(fl.reason)) == ["Antenna off source", "Source change in progress", "Subreflector error"]
end

@testitem "RDATE fallback to ARRAY_GEOMETRY" tags=[:external_data] setup=[TestData] begin
    using Dates
    using VLBIFiles.FITSIO: FITS, FITSHeader, read_header, get_comment

    # RDATE is the epoch the auxiliary tables' TIME columns count from. Memo 114 has every such table
    # carry it; WSRT/DZB (JIVE) writes it in ARRAY_GEOMETRY alone, where §3.2 makes it mandatory.
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/BL146_1.fits"))
    hdr = FITS(testdata("pkg-data/BL146_1.fits")) do f
        rdates = unique(read_header(f[i])["RDATE"] for i in 1:length(f) if haskey(read_header(f[i]), "RDATE"))
        @test rdates == ["2007-08-23"]
        read_header(f["SYSTEM_TEMPERATURE"])
    end
    @test VLBIFiles._reference_date(uv, hdr) == Date(2007, 8, 23)
    ks = filter(!=("RDATE"), keys(hdr))
    nordate = FITSHeader(ks, Any[hdr[k] for k in ks], [get_comment(hdr, k) for k in ks])
    @test !haskey(nordate, "RDATE")
    @test VLBIFiles._reference_date(uv, nordate) == Date(2007, 8, 23)

    # Fall back to ARRAY_GEOMETRY when the table omits RDATE.
    p = testdata("jive/ep075f_WSRT.IDI1")
    uvd = VLBIFiles.load(VLBIFiles.UVData, p)
    FITS(p) do f
        @test !haskey(read_header(f["FLAG"]), "RDATE")
        @test read_header(f["ARRAY_GEOMETRY"])["RDATE"] == "2013-05-26"
        @test VLBIFiles._reference_date(uvd, read_header(f["FLAG"])) == Date(2013, 5, 26)
    end
end

@testitem "duplicated table names (e-MERLIN)" tags=[:external_data] setup=[TestData] begin
    # Named access must not silently select the first repeated table.
    p = testdata("misc/emerlin_multiuv.IDI1")
    @test_throws "UV_DATA" VLBIFiles.load(VLBIFiles.UVData, p)
    @test_throws "2 HDUs" VLBIFiles.load(VLBIFiles.UVData, p)
end

@testitem "visibility error rescaling" tags=[:external_data] setup=[TestData] begin
    using Unitful

    uvtbl = VLBIFiles.load(testdata("pkg-data/SR1_3C279_2017_101_hi_hops_netcal_StokesI.uvfits")) |> uvtable
    filter!(r -> r.stokes ∈ (:RR, :LL), uvtbl)

    @test issetequal(sort(uvtbl; by=Baseline), uvtbl)

    @test VLBIData.find_errmul(VLBIData.ConsecutiveDifferencesStandard(), uvtbl) ≈ 0.6789 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.ConsecutiveDifferencesStandard(2u"minute"), uvtbl) ≈ 0.6789 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.ConsecutiveDifferencesStandard(2u"minute", q=0.2), uvtbl) ≈ 0.605 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.CoherentAverageScatter(), uvtbl) ≈ 0.7293 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.CoherentAverageScatter(2u"minute"), uvtbl) ≈ 0.7260 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.CoherentAverageScatter(2u"minute", min_cnt_avg=5), uvtbl) ≈ 0.7275 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.CoherentAverageScatter(0.7u"minute", min_cnt_avg=5), uvtbl) ≈ 0.6855 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.ClosurePhaseConsecutive(), uvtbl) ≈ 0.6856 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.ErrMulSame(VLBIData.ConsecutiveDifferencesStandard(), VLBIData.ConsecutiveDifferencesStandard(2u"minute"), rtol=0.2), uvtbl) ≈ 0.6789 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.ErrMulSame(VLBIData.ConsecutiveDifferencesStandard(), VLBIData.CoherentAverageScatter(), rtol=0.2), uvtbl) ≈ 0.7042 rtol=1e-3
    @test_throws "don't agree" VLBIData.find_errmul(VLBIData.ErrMulSame(VLBIData.ConsecutiveDifferencesStandard(), VLBIData.CoherentAverageScatter(), rtol=0.05), uvtbl)
    @test length(VLBIData.rescale_visibility_errors(VLBIData.ConsecutiveDifferencesStandard(), uvtbl)) == length(uvtbl)

    uvtbl = VLBIFiles.load(testdata("pkg-data/vis_multichan.vis")) |> uvtable
    filter!(r -> r.stokes ∈ (:RR, :LL), uvtbl)
    @test VLBIData.find_errmul(VLBIData.ConsecutiveDifferencesStandard(), uvtbl) ≈ 0.4298 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.CoherentAverageScatter(), uvtbl) ≈ 0.4306 rtol=1e-3
    @test VLBIData.find_errmul(VLBIData.CrossFrequencyScatter(), uvtbl) ≈ 0.4804 rtol=1e-3

    uvtbl = VLBIFiles.load(testdata("pkg-data/datafile_01-01_230GHz.uvfits")) |> uvtable
    filter!(r -> r.stokes ∈ (:RR, :LL), uvtbl)
    @test VLBIData.find_errmul(VLBIData.ConsecutiveDifferencesStandard(), uvtbl) |> isnothing
    @test VLBIData.find_errmul(VLBIData.ConsecutiveDifferencesStandard(2u"minute"), uvtbl) |> isnothing
    @test VLBIData.find_errmul(VLBIData.CoherentAverageScatter(), uvtbl) |> isnothing
    @test VLBIData.find_errmul(VLBIData.CrossFrequencyScatter(), uvtbl) |> isnothing
    @test VLBIData.find_errmul(VLBIData.ClosurePhaseConsecutive(), uvtbl) ≈ 1.104 rtol=1e-2
    @test_throws "couldn't be estimated" VLBIData.find_errmul(VLBIData.ErrMulSame(VLBIData.ConsecutiveDifferencesStandard(), VLBIData.ConsecutiveDifferencesStandard(2u"minute"), rtol=0.2), uvtbl)
    @test VLBIData.find_errmul(VLBIData.ErrMulFallback(VLBIData.ConsecutiveDifferencesStandard(), VLBIData.ClosurePhaseConsecutive()), uvtbl) ≈ 1.104 rtol=1e-2
    @test VLBIData.find_errmul(VLBIData.ErrMulFallback(VLBIData.ConsecutiveDifferencesStandard(), VLBIData.CoherentAverageScatter()), uvtbl) |> isnothing
    @test VLBIData.find_errmul(1, uvtbl) == 1
end

@testitem "synthesize_uvtable" tags=[:external_data] setup=[TestData] begin
    using SkyCoords, Dates, Unitful, UnitfulAngles, StaticArrays

    # Real VLBA observation
    uv = VLBIFiles.load(VLBIFiles.UVData, testdata("pkg-data/vis.fits"))
    antarr = only(uv.ant_arrays)
    uvtbl = uvtable(uv)
    freq = frequency(uvtbl[1].freq_spec)

    # Single stokes+freq gives one row per (baseline, time)
    rr_f1 = filter(r -> r.stokes == :RR && r.freq_spec == uvtbl[1].freq_spec, collect(uvtbl))
    unique_times = sort(unique(map(r -> r.datetime, rr_f1)))
    antennas = [Antenna(name=a.name, xyz=a.xyz .+ antarr.array_xyz) for a in values(antarr.antennas)]
    source = ICRSCoords(uv; kind=:crval)   # uvw are relative to the phase centre

    sim = synthesize_uvtable(antennas, unique_times, source; frequency=freq)

    # Every real data row must have a matching simulated row (simulation is superset of flagged data)
    sim_lookup = Dict((antenna_names(r), r.datetime) => UV(r) for r in sim)
    @test all(r -> haskey(sim_lookup, (antenna_names(r), r.datetime)), rr_f1)

    # UV coordinates match within ~0.3% (Float32 data precision + ERA≈GMST approximation)
    relerrs = map(rr_f1) do r
        uv_data = UV(r)
        uv_sim = sim_lookup[(antenna_names(r), r.datetime)]
        hypot((uv_data - uv_sim)...) / hypot(uv_data...)
    end
    @test maximum(relerrs) < 0.003

    # Elevation filtering: exact expected count for this file + threshold
    sim_elev = synthesize_uvtable(antennas, unique_times, source; frequency=freq, min_elevation=20u"°")
    @test length(sim_elev) == 8640

    # Model variant: on-axis point source → all visibilities equal to flux
    model = Point(flux=2.5, coords=SVector(0., 0.))
    sim_model = synthesize_uvtable(model, antennas, unique_times, source; frequency=freq)
    @test hasproperty(sim_model, :value)
    @test all(v -> v ≈ 2.5, sim_model.value)
end

@testitem "GapBasedScans on a real session" tags=[:external_data, :local_bigdata] skip=(
        if haskey(ENV, "VLBIFILES_DATA")
            false
        else
            @warn "Skipping a tier-2 testitem: VLBIFILES_DATA is unset, so the raw BK255AQ track (too large to publish) at \$VLBIFILES_DATA/tracks/BK255AQ/VLBA_BK255AQ_bk255aq_BIN0_SRC0_0_260127T224017.idifits is unavailable"
            true
        end) begin
    using Dates, Accessors, StructArrays
    using VLBIData: GapBasedScans, add_scan_ids, scan_intervals

    p = joinpath(ENV["VLBIFILES_DATA"], "tracks", "BK255AQ",
                 "VLBA_BK255AQ_bk255aq_BIN0_SRC0_0_260127T224017.idifits")
    isfile(p) || error("VLBIFILES_DATA=$(ENV["VLBIFILES_DATA"]) does not hold the BK255AQ raw track at $p")
    wt = uvtable_wide(VLBIFiles.load(VLBIFiles.UVData, p))
    @test length(wt) == 1425762
    @test length(unique(wt.source)) == 40
    @test eltype(wt.source) == Symbol

    w = add_scan_ids(GapBasedScans(), wt)
    # 347 = the session's contiguous source-aware scan count used by the astrometry application
    @test length(unique(w.scan_id)) == 347
    # exactly one source per scan
    @test length(unique(collect(zip(w.scan_id, w.source)))) == 347

    ivs = scan_intervals(GapBasedScans(), wt)
    @test length(ivs) == 347
    @test extrema(iv -> maximum(iv) - minimum(iv), ivs) == (Second(116), Second(284))

    # drop only the source column, carrying the lazy visibility/weight columns by reference: gaps alone
    # merge the source changes that fall within the 1-minute threshold
    wt_nosource = StructArray(@delete StructArrays.components(wt).source)
    @test length(unique(add_scan_ids(GapBasedScans(), wt_nosource).scan_id)) == 190
end

@testmodule DifxFiles begin
    using VLBIFiles
    export load_written, setkey, swin_record, difx_input, difx_calc, difx_job, FREQS, DATASTREAMS, TELESCOPES

    "`load(T, path, args...)` of `content` written to a file `name` in a new directory."
    load_written(T, name, content, args...) =
        VLBIFiles.load(T, (p = joinpath(mktempdir(), name); write(p, content); p), args...)

    "Pattern and replacement that set the value of the lines of `key` in a DiFX text file."
    setkey(key, value) = Regex("^\\Q$key\\E:.*\$", "m") => "$key: $value"

    "One SWIN record laid out as mpifxcorr `Visibility::writeDiFXHeader` writes it: packed, in the byte order `order`."
    function swin_record(; baseline, mjd, seconds, config, source, freq, pol, bin, weight, uvw, vis, sync=0xff00ff00,
                         version=1, order=htol)
        io = IOBuffer()
        foreach(x -> write(io, order(x)), (UInt32(sync), Int32(version), Int32(baseline), Int32(mjd), Float64(seconds),
                                           Int32(config), Int32(source), Int32(freq)))
        write(io, codeunits(pol))
        foreach(x -> write(io, order(x)), (Int32(bin), Float64(weight), Float64.(uvw)...))
        foreach(z -> write(io, order(z)), vis)
        take!(io)
    end

    kv(pairs...) = join("$k: $v\n" for (k, v) in pairs)
    # `f(i, x)` for the 0-based index `i` of each `x`
    each(f, xs) = join(f(i - 1, x) for (i, x) in enumerate(xs))

    # entries 0 and 1, and entry 2 below them; 4 output channels each
    const FREQS = [(; mhz=230000, bw=64, sideband='U', nchan=8, avg=2),
                   (; mhz=230064, bw=64, sideband='U', nchan=8, avg=2),
                   (; mhz=229936, bw=64, sideband='U', nchan=16, avg=4)]
    const DATASTREAMS = [(; telescope=0, pols="XY", recorded=[0, 1], zoom=Int[]),
                         (; telescope=1, pols="RL", recorded=[0, 1], zoom=Int[])]
    const TELESCOPES = [(; name="AA", mount="AZEL", offset=0.0, xyz=(1000000.25, -2000000.5, 3000000.75)),
                        (; name="BB", mount="EQUA", offset=1.5, xyz=(-4.0e6, 5.0e6, -6.0e6))]

    """
    `.input` of a DiFX 2.6 job, or 2.7 with `target`, with one baseline of datastreams 0 and 1: its frequency `f`
    correlates bands `a .+ (0, 0, 1, 1)` and `b .+ (0, 1, 0, 1)`, `(a, b) = bands[f]`.
    """
    function difx_input(; freqs=FREQS, datastreams=DATASTREAMS, bands=[(0, 0), (2, 2)], target=nothing, nconfig=1,
                        pulsar=false)
        config(c) = kv("CONFIG NAME" => "cfg$c", "INT TIME (SEC)" => 0.5, "SUBINT NANOSECONDS" => 3200000,
            "GUARD NANOSECONDS" => 2000, "FRINGE ROTN ORDER" => 1, "ARRAY STRIDE LENGTH" => 0,
            "XMAC STRIDE LENGTH" => 0, "NUM BUFFERED FFTS" => 20, "WRITE AUTOCORRS" => "TRUE",
            "PULSAR BINNING" => pulsar ? "TRUE" : "FALSE",
            (pulsar ? ("PULSAR CONFIG FILE" => "job.binconfig",) : ())..., "PHASED ARRAY" => "FALSE",
            ("DATASTREAM $d INDEX" => d for d in eachindex(datastreams) .- 1)..., "BASELINE 0 INDEX" => 0)
        freq(i, f) = kv("FREQ (MHZ) $i" => f.mhz, "BW (MHZ) $i" => f.bw, "SIDEBAND $i" => f.sideband,
            "NUM CHANNELS $i" => f.nchan, "CHANS TO AVG $i" => f.avg, "OVERSAMPLE FAC. $i" => 1,
            "DECIMATION FAC. $i" => 1, "PHASE CALS $i OUT" => 0)
        telescope(i, t) = kv("TELESCOPE NAME $i" => t.name, "CLOCK REF MJD $i" => 59000.0, "CLOCK POLY ORDER $i" => 0,
            "CLOCK COEFF $i/0" => 0.0)
        gain(j) = isnothing(target) ? () : ("GAIN OFFSET $j" => 1.0,)
        function datastream(_, d)
            polbands(kind, fs) = each((k, (j, p)) -> kv("$kind BAND $k POL" => p, "$kind BAND $k INDEX" => j),
                                      [(j, p) for j in eachindex(fs) .- 1 for p in d.pols])
            kv("TELESCOPE INDEX" => d.telescope, "TSYS" => 0.0, "DATA FORMAT" => "VDIF", "QUANTISATION BITS" => 2,
               "DATA FRAME SIZE" => 8032, "DATA SAMPLING" => "REAL", "DATA SOURCE" => "FILE",
               "FILTERBANK USED" => "FALSE", "PHASE CAL INT (MHZ)" => 0, "NUM RECORDED FREQS" => length(d.recorded)) *
            each((j, f) -> kv("REC FREQ INDEX $j" => f, "CLK OFFSET $j (us)" => 0.0, "FREQ OFFSET $j (Hz)" => 0.0,
                              gain(j)..., "NUM REC POLS $j" => length(d.pols)), d.recorded) *
            polbands("REC", d.recorded) * kv("NUM ZOOM FREQS" => length(d.zoom)) *
            each((j, f) -> kv("ZOOM FREQ INDEX $j" => f, "NUM ZOOM POLS $j" => length(d.pols)), d.zoom) *
            polbands("ZOOM", d.zoom)
        end
        baseline_freq(f, (a, b)) = kv((isnothing(target) ? () : ("TARGET FREQ 0/$f" => target[f+1],))...,
            "POL PRODUCTS 0/$f" => 4,
            (p for k in 0:3 for p in ("D/STREAM A BAND $k" => a + k ÷ 2, "D/STREAM B BAND $k" => b + k % 2))...)
        join([
            "# COMMON SETTINGS ##!\n" * kv("CALC FILENAME" => "/correlator/job.calc",
                "CORE CONF FILENAME" => "/correlator/job.threads", "EXECUTE TIME (SEC)" => 60, "START MJD" => 59000,
                "START SECONDS" => 3600, "ACTIVE DATASTREAMS" => length(datastreams), "ACTIVE BASELINES" => 1,
                "VIS BUFFER LENGTH" => 40, "OUTPUT FORMAT" => "SWIN", "OUTPUT FILENAME" => "/correlator/job.difx"),
            "# CONFIGURATIONS ###!\n" * kv("NUM CONFIGURATIONS" => nconfig) * join(config.(1:nconfig)),
            "# RULES ############!\n" * kv("NUM RULES" => 1, "RULE 0 CONFIG NAME" => "cfg1"),
            "# FREQ TABLE #######!\n" * kv("FREQ ENTRIES" => length(freqs)) * each(freq, freqs),
            "# TELESCOPE TABLE ##!\n" * kv("TELESCOPE ENTRIES" => length(TELESCOPES)) * each(telescope, TELESCOPES),
            "# DATASTREAM TABLE #!\n" * kv("DATASTREAM ENTRIES" => length(datastreams), "DATA BUFFER FACTOR" => 32,
                "NUM DATA SEGMENTS" => 8) * each(datastream, datastreams),
            "# BASELINE TABLE ###!\n" * kv("BASELINE ENTRIES" => 1, "D/STREAM A INDEX 0" => 0,
                "D/STREAM B INDEX 0" => 1, "NUM FREQS 0" => length(bands)) * each(baseline_freq, bands),
            "# DATA TABLE #######!\n" * each((d, _) -> kv("D/STREAM $d FILES" => 0), datastreams),
        ], "\n")
    end

    "The `.calc` of the job of [`difx_input`](@ref): sources SRC1 and SRC2, one scan of SRC2."
    difx_calc(; telescopes=TELESCOPES) =
        kv("JOB ID" => 1, "JOB START TIME" => 59000.0416667, "JOB STOP TIME" => 59000.0423611, "OBSCODE" => "TEST",
           "DIFX VERSION" => "DiFX-2.6.2", "SUBJOB ID" => 0, "SUBARRAY ID" => 0, "START MJD" => 59000.0416667,
           "START YEAR" => 2020, "START MONTH" => 5, "START DAY" => 31, "START HOUR" => 1, "START MINUTE" => 0,
           "START SECOND" => 0, "SPECTRAL AVG" => 1, "TAPER FUNCTION" => "UNIFORM",
           "NUM TELESCOPES" => length(telescopes)) *
        each((i, t) -> kv("TELESCOPE $i NAME" => t.name, "TELESCOPE $i MOUNT" => t.mount,
                          "TELESCOPE $i OFFSET (m)" => t.offset, "TELESCOPE $i X (m)" => t.xyz[1],
                          "TELESCOPE $i Y (m)" => t.xyz[2], "TELESCOPE $i Z (m)" => t.xyz[3],
                          "TELESCOPE $i SHELF" => "NONE"), telescopes) *
        kv("NUM SOURCES" => 2, "SOURCE 0 NAME" => "SRC1", "SOURCE 0 RA" => 1.0, "SOURCE 0 DEC" => -0.5,
           "SOURCE 0 CALCODE" => "V", "SOURCE 0 QUAL" => 0, "SOURCE 1 NAME" => "SRC2", "SOURCE 1 RA" => 1.25,
           "SOURCE 1 DEC" => 0.25, "SOURCE 1 CALCODE" => "", "SOURCE 1 QUAL" => 0, "NUM SCANS" => 1,
           "SCAN 0 IDENTIFIER" => "No0001", "SCAN 0 START (S)" => 0, "SCAN 0 DUR (S)" => 60,
           "SCAN 0 OBS MODE NAME" => "mode", "SCAN 0 UVSHIFT INTERVAL (NS)" => 2000000000,
           "SCAN 0 AC AVG INTERVAL (NS)" => 2000000, "SCAN 0 POINTING SRC" => 1, "SCAN 0 NUM PHS CTRS" => 1,
           "SCAN 0 PHS CTR 0" => 1, "NUM EOPS" => 0, "NUM SPACECRAFT" => 0, "IM FILENAME" => "/correlator/job.im",
           "FLAG FILENAME" => "/correlator/job.flag")

    "A job directory as DiFX lays it out, its SWIN files of `records`; the paths written in the `.input` are not used."
    function difx_job(records; input=difx_input(), calc=difx_calc(), difx_files=["DIFX_59000_003600.s0000.b0000"])
        dir = mktempdir()
        write(joinpath(dir, "job.input"), input)
        isnothing(calc) || write(joinpath(dir, "job.calc"), calc)
        if !isnothing(difx_files)
            d = mkdir(joinpath(dir, "job.difx"))
            foreach(f -> write(joinpath(d, f), reduce(vcat, records)), difx_files)
        end
        joinpath(dir, "job.input")
    end
end

@testitem "DiFX .input, DiFX 2.6.2 (e21f19-1-b4_1014)" tags=[:external_data] setup=[TestData] begin
    using Unitful, StructArrays
    D = @inferred VLBIFiles.load(VLBIFiles.DifxInput, testdata("difx/e21f19-1-b4_1014.input"))

    @test D.common == (;
        calc_filename = "/data-sc05/difxoper/e21f19/v1b/b4/e21f19-1-b4_1014.calc",
        core_conf_filename = "/data-sc05/difxoper/e21f19/v1b/b4/e21f19-1-b4_1014.threads",
        execute_time = 240u"s", start_mjd = 59323, start_seconds = 12480u"s",
        active_datastreams = 4, active_baselines = 12, vis_buffer_length = 40,
        output_format = "SWIN", output_filename = "/data-sc05/difxoper/e21f19/v1b/b4/e21f19-1-b4_1014.difx")

    @test length(D.configs) == 1
    c = only(D.configs)
    @test (c.name, c.int_time, c.subint, c.guard) == ("1mmlcp_zoomSetup", 0.4u"s", 3200000u"ns", 2000u"ns")
    @test (c.fringe_rotation_order, c.array_stride_length, c.xmac_stride_length, c.num_buffered_ffts) == (1, 0, 0, 20)
    @test !c.write_autocorrs && isnothing(c.pulsar_config_file) && isnothing(c.phased_array_config_file)
    @test c.datastream_indices == 0:3 && c.baseline_indices == 0:11

    @test only(D.rules) == VLBIFiles.DifxRule(; source=nothing, scan_id=nothing, calcode=nothing, qual=nothing,
        mjd_start=nothing, mjd_stop=nothing, config_name="1mmlcp_zoomSetup")

    @test length(D.freqs) == 67
    @test D.freqs[1] == VLBIFiles.DifxFreq(; freq=348660.546875u"MHz", bw=62.5u"MHz", sideband='U', rx_name=nothing,
        nchan=4000, chans_to_avg=32, oversample=1, decimation=1, phase_cal_tones=Int[])
    @test (D.freqs[35].freq, D.freqs[35].bw, D.freqs[35].sideband, D.freqs[35].nchan) ==
          (350600.0u"MHz", 2048.0u"MHz", 'L', 131072)
    @test D.freqs[67] == VLBIFiles.DifxFreq(; freq=350479.203125u"MHz", bw=58.0u"MHz", sideband='U', rx_name=nothing,
        nchan=3712, chans_to_avg=32, oversample=1, decimation=1, phase_cal_tones=Int[])
    @test count(==('L'), D.freqs.sideband) == 1
    @test all(isempty, D.freqs.phase_cal_tones) && all(isnothing, D.freqs.rx_name)

    @test D.telescopes.name == ["AA", "PV"]
    @test D.telescopes.clock_ref_mjd == [59312.9944444444, 59312.9944444444]
    @test D.telescopes.clock_coeffs == [[-2.107166999999999e+03, -7.0e-09], [7.5e-02, -5.104199999999999e-07]]

    @test (D.data_buffer_factor, D.num_data_segments) == (24, 8)
    ds = D.datastreams
    @test ds.telescope_index == [0, 0, 1, 1]
    @test ds.data_format == fill("VDIF", 4) && ds.data_sampling == fill("REAL", 4) && ds.data_source == fill("FILE", 4)
    @test ds.data_frame_size == [8032, 8032, 8224, 8224] && ds.quantisation_bits == fill(2, 4)
    @test ds.tsys == zeros(4) && !any(ds.filterbank_used) && ds.phase_cal_interval == fill(0u"MHz", 4)
    @test all(isnothing, ds.tcal_frequency) && all(isnothing, ds.phase_cal_base)
    @test length.(ds.recorded_freqs) == [32, 32, 1, 1]
    @test length.(ds.zoom_freqs) == [32, 32, 31, 31]
    @test length.(ds.recorded_bands) == [32, 32, 1, 1] && length.(ds.zoom_bands) == [32, 32, 31, 31]
    @test map(d -> d.recorded_bands.pol[1], ds) == ['X', 'Y', 'L', 'R']
    @test ds[1].recorded_freqs[1] == VLBIFiles.DifxRecordedFreq(; freq_index=0, clock_offset=0.0u"μs",
        clock_offset_delta=nothing, phase_offset=nothing, freq_offset=0.094u"Hz", gain_offset=nothing, npol=1)
    @test ds[1].recorded_freqs.freq_index == 0:31
    @test ds[3].recorded_freqs[1] == VLBIFiles.DifxRecordedFreq(; freq_index=33, clock_offset=0.0u"μs",
        clock_offset_delta=nothing, phase_offset=nothing, freq_offset=0.0u"Hz", gain_offset=nothing, npol=1)
    @test ds[3].recorded_bands[1] == VLBIFiles.DifxBand(; pol='L', local_freq_index=0)
    @test ds[3].zoom_freqs[1] == VLBIFiles.DifxZoomFreq(; freq_index=35, npol=1)
    @test ds[3].zoom_bands[end] == VLBIFiles.DifxBand(; pol='L', local_freq_index=30)
    @test all(d -> all(isnothing, d.recorded_freqs.gain_offset), ds)

    bl = D.baselines
    @test length(bl) == 12
    @test tuple.(bl.datastream_a, bl.datastream_b) ==
        [(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 2), (3, 3)]
    @test length.(bl.freqs) == [32, 32, 32, 32, 31, 31, 31, 31, 31, 31, 31, 31]
    @test sum(b -> sum(length, b.freqs.products), bl) == 376
    @test bl[1].freqs[1].products == [VLBIFiles.DifxPolProduct(; band_a=32, band_b=32)]
    @test bl[1].freqs[2].products == [VLBIFiles.DifxPolProduct(; band_a=33, band_b=33)]
    @test all(b -> all(isnothing, b.freqs.target_freq), bl)

    @test D.data_files == [["/data/e21f19/redundant/Aa/b4/12/e21f19_Aa_No0015.vdif"],
                           ["/data/e21f19/redundant/Aa/b4/34/e21f19_Aa_No0015.vdif"],
                           ["/data/e21f19/Pv/rec3hays/12/109-0328.vdif"],
                           ["/data/e21f19/Pv/rec3hays/34/109-0328.vdif"]]
    @test isnothing(D.network)
end

@testitem "DiFX .calc and .im, DiFX 2.6.2 (e21f19-1-b4_1014)" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAngles, StaticArrays, Dates
    C = @inferred VLBIFiles.load(VLBIFiles.DifxCalc, testdata("difx/e21f19-1-b4_1014.calc"))
    @test (C.job_id, C.job_start, C.job_stop) == (1014, 59323.1444444, 59323.1472222)
    @test (C.delay_model, C.duty_cycle, C.difx_label) == (nothing, 1.0, nothing)
    @test (C.obscode, C.difx_version, C.subjob_id, C.subarray_id) == ("E21F19", "DiFX-262", 0, 0)
    @test C.vex_file == "/data-sc05/difxoper/e21f19/v1b/b4/e21f19-1-b4.vex.obs"
    @test C.start == DateTime(2021, 4, 19, 3, 28, 0)
    @test (C.spectral_avg, C.taper_function) == (1, "UNIFORM")
    @test C.telescopes == [
        VLBIFiles.DifxCalcTelescope(; name="AA", mount="AZEL", axis_offset=0.0u"m",
            xyz=SVector(2225061.284600, -5440061.737940, -2481681.150540)u"m", shelf="NONE"),
        VLBIFiles.DifxCalcTelescope(; name="PV", mount="AZEL", axis_offset=0.0u"m",
            xyz=SVector(5088967.745440, -301681.185860, 3825012.205610)u"m", shelf="NONE")]
    @test C.sources == [VLBIFiles.DifxSource(; name="J1512-0905", ra=3.9830255526277658u"rad",
        dec=-0.1588241368270801u"rad", calcode="", qual=0)]
    @test C.scans == [VLBIFiles.DifxScan(; identifier="109-0328", start=0u"s", duration=240u"s", obs_mode_name="1mmlcp",
        uvshift_interval=2000000000u"ns", ac_avg_interval=2000000u"ns", pointing_src=0, phase_centres=[0])]
    @test C.eops.mjd == 59323:59327
    @test C.eops.tai_utc == fill(37u"s", 5)
    @test C.eops.ut1_utc == [-0.177896, -0.177857, -0.177890, -0.178085, -0.178531]u"s"
    @test C.eops.xpole == [0.09576, 0.09709, 0.09809, 0.09885, 0.09942]u"arcsecond"
    @test C.eops.ypole == [0.4262799999999999, 0.42758, 0.42892, 0.43011, 0.43116]u"arcsecond"
    @test isempty(C.spacecraft)
    @test C.im_filename == "/data-sc05/difxoper/e21f19/v1b/b4/e21f19-1-b4_1014.im"
    @test C.flag_filename == "/data-sc05/difxoper/e21f19/v1b/b4/e21f19-1-b4_1014.flag"

    M = @inferred VLBIFiles.load(VLBIFiles.DifxIM, testdata("difx/e21f19-1-b4_1014.im"))
    @test (M.calc_server, M.calc_program, M.calc_version, M.aberration_corr) == ("NONE", "DIFXCALC", 11, "MIXED")
    @test M.start == DateTime(2021, 4, 19, 3, 28, 0)
    @test (M.poly_order, M.interval) == (5, 120u"s")
    @test M.telescopes == ["AA", "PV"]
    s = only(M.scans)
    @test (s.pointing_src, s.phase_centre_srcs, s.delta_lm, s.delta_xyz) ==
          ("J1512-0905", ["J1512-0905"], nothing, nothing)
    @test length(s.polys) == 4
    @test s.polys.mjd == fill(59323, 4) && s.polys.sec == [12480, 12600, 12720, 12840]u"s"
    @test all(p -> size(p.models) == (2, 2), s.polys)   # antennas × (pointing centre + 1 phase centre)
    m = s.polys[1].models[1, 1]
    @test m.delay == [+1.6818725822948389e+04, +8.4536062280864577e-01, -4.1205469365658471e-05,
                      -7.4923102191562850e-10, +1.8380432334810605e-14, +2.0959548647271891e-19]
    @test m.el_geom == [5.217780650792255e+01, 3.707766086390035e-03, -2.618737303360097e-08,
                        -2.881291796587767e-12, -2.603962208859599e-16, -2.495492747416079e-20]
    @test all(isnothing, (m.el_corr, m.par_angle, m.sta, m.lm, m.xyz))
    @test s.polys[4].models[2, 2].w == [-3.788444555077323e+06, 1.783058466579763e+02, 1.169496287772442e-02,
                                        -1.579936787265979e-07, -5.432820459623425e-12, 8.348327424875322e-16]
    @test all(p -> all(x -> length(x.delay) == length(x.u) == 6, p.models), s.polys)
end

@testitem "DiFX .input, .calc and .im, DiFX 2.7.1 (e21f19-1-b2_1014)" tags=[:external_data] setup=[TestData] begin
    using Unitful, UnitfulAngles, StaticArrays
    D = @inferred VLBIFiles.load(VLBIFiles.DifxInput, testdata("difx/e21f19-1-b2_1014.input"))
    @test (D.common.active_datastreams, D.common.active_baselines) == (8, 36)
    @test only(D.configs).name == "1mmlcp_outputbandSetup"
    @test only(D.configs).datastream_indices == 0:7 && only(D.configs).baseline_indices == 0:35

    @test length(D.freqs) == 163
    @test D.freqs[1] == VLBIFiles.DifxFreq(; freq=338480.859375u"MHz", bw=62.5u"MHz", sideband='L', rx_name=nothing,
        nchan=4000, chans_to_avg=32, oversample=1, decimation=1, phase_cal_tones=Int[])
    @test (D.freqs[163].freq, D.freqs[163].bw, D.freqs[163].sideband, D.freqs[163].nchan) ==
          (336660.546875u"MHz", 1.65625u"MHz", 'U', 106)
    @test count(==('L'), D.freqs.sideband) == 34

    @test D.telescopes.name == ["AA", "NN", "PV"]
    @test D.telescopes.clock_ref_mjd == [59312.9944444444, 59318.9944444444, 59318.9944444444]
    @test D.telescopes.clock_coeffs ==
          [[-2.107147e+03, -7.0e-09], [-1.3249e+01, 3.085e-09], [-1.91e-01, -5.104199999999999e-07]]

    ds = D.datastreams
    @test ds.telescope_index == [0, 0, 1, 1, 1, 1, 2, 2]
    @test ds.data_format == ["VDIF", "VDIF", "INTERLACEDVDIF/12:13:14:15", "INTERLACEDVDIF/8:9:10:11",
                             "INTERLACEDVDIF/8:9:10:11", "INTERLACEDVDIF/12:13:14:15", "VDIF", "VDIF"]
    @test length.(ds.recorded_freqs) == [32, 32, 16, 16, 16, 16, 1, 1]
    @test length.(ds.zoom_freqs) == [66, 66, 19, 34, 34, 19, 66, 66]
    @test map(d -> d.recorded_bands.pol[1], ds) == ['X', 'Y', 'L', 'L', 'R', 'R', 'L', 'R']
    # DiFX 2.7 writes a GAIN OFFSET for every recorded frequency
    @test ds[1].recorded_freqs[1] == VLBIFiles.DifxRecordedFreq(; freq_index=0, clock_offset=0.0u"μs",
        clock_offset_delta=nothing, phase_offset=nothing, freq_offset=-0.106u"Hz", gain_offset=0.0, npol=1)
    @test ds[3].recorded_freqs[1] == VLBIFiles.DifxRecordedFreq(; freq_index=33, clock_offset=0.0u"μs",
        clock_offset_delta=nothing, phase_offset=nothing, freq_offset=0.0u"Hz", gain_offset=0.0, npol=1)
    @test ds[7].recorded_freqs[1].freq_index == 65
    @test ds[7].zoom_freqs[1] == VLBIFiles.DifxZoomFreq(; freq_index=99, npol=1)
    @test sum(d -> length(d.recorded_freqs), ds) == 130
    @test all(d -> all(==(0.0), d.recorded_freqs.gain_offset), ds)

    bl = D.baselines
    @test tuple.(bl.datastream_a, bl.datastream_b) ==
        [(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4), (1, 5),
         (0, 6), (0, 7), (1, 6), (1, 7), (2, 2), (2, 5), (3, 3), (3, 4), (4, 3), (4, 4), (5, 2), (5, 5),
         (2, 6), (2, 7), (3, 6), (3, 7), (4, 6), (4, 7), (5, 6), (5, 7), (6, 6), (6, 7), (7, 6), (7, 7)]
    @test length.(bl.freqs) == [66, 66, 66, 66, 19, 34, 34, 19, 19, 34, 34, 19, 66, 66, 66, 66,
                                19, 19, 34, 34, 34, 34, 19, 19, 19, 19, 34, 34, 34, 34, 19, 19, 66, 66, 66, 66]
    # DiFX 2.7 writes a TARGET FREQ for every baseline frequency
    @test bl[1].freqs.target_freq[1:3] == [67, 67, 68]
    @test bl[1].freqs[1].products == [VLBIFiles.DifxPolProduct(; band_a=32, band_b=32)]
    @test sum(b -> sum(length, b.freqs.products), bl) == 1428
    @test all(b -> !any(isnothing, b.freqs.target_freq), bl)
    @test D.data_files[3] == ["/4084_home/mike/difx/data/mnt1/sequences/e21f19/Nn/109-0328.vdif"]
    @test isnothing(D.network)

    C = @inferred VLBIFiles.load(VLBIFiles.DifxCalc, testdata("difx/e21f19-1-b2_1014.calc"))
    @test (C.difx_version, C.duty_cycle) == ("DiFX-2.7.1", 1.0)
    @test C.telescopes.name == ["AA", "NN", "PV"]
    @test C.telescopes[2].xyz == SVector(4523993.369700, 467949.122700, 4460328.524800)u"m"
    @test C.eops[5] == VLBIFiles.DifxEOP(; mjd=59327, tai_utc=37u"s", ut1_utc=-0.178531u"s",
        xpole=0.09942u"arcsecond", ypole=0.43116u"arcsecond")
    @test only(C.scans).identifier == "109-0328"

    M = @inferred VLBIFiles.load(VLBIFiles.DifxIM, testdata("difx/e21f19-1-b2_1014.im"))
    @test M.telescopes == ["AA", "NN", "PV"]
    s = only(M.scans)
    @test length(s.polys) == 4 && size(s.polys[1].models) == (3, 2)
    # AA rows rewritten by calcifMixed.py, NN rows as difxcalc wrote them
    @test s.polys[1].models[1, 1].delay[1] == 1.6818725822948389e+04
    @test s.polys[1].models[2, 1].delay == [9.608769835411316e+03, -6.551701050689037e-01, -3.185811465039724e-05,
                                           5.806554680080848e-10, 1.403136471894786e-14, -1.963044496046196e-19]
    @test s.polys[4].models[3, 2].w[1] == -3.788444555077323e+06
end

@testitem "DiFX .input: strict parsing (unit)" setup=[DifxFiles] begin
    using Unitful, StructArrays
    load_input(text) = load_written(VLBIFiles.DifxInput, "job.input", text)

    # DiFX 2.6: every optional key once, a network datastream with zoom bands, comments before a header and at the end
    input = """
    # COMMON SETTINGS ##!
    CALC FILENAME:      job.calc
    CORE CONF FILENAME: job.threads
    EXECUTE TIME (SEC): 60
    START MJD:          59000
    START SECONDS:      3600.500000
    ACTIVE DATASTREAMS: 2
    ACTIVE BASELINES:   1
    VIS BUFFER LENGTH:  40
    OUTPUT FORMAT:      SWIN
    OUTPUT FILENAME:    job.difx

    # CONFIGURATIONS ###!
    NUM CONFIGURATIONS: 1
    CONFIG NAME:        cfg
    INT TIME (SEC):     1.000000
    SUBINT NANOSECONDS: 3200000
    GUARD NANOSECONDS:  2000
    FRINGE ROTN ORDER:  1
    ARRAY STRIDE LENGTH:0
    XMAC STRIDE LENGTH: 0
    NUM BUFFERED FFTS:  20
    WRITE AUTOCORRS:    TRUE
    PULSAR BINNING:     TRUE
    PULSAR CONFIG FILE: job.binconfig
    PHASED ARRAY:       TRUE
    PHASED ARRAY CONNFIG FILE:job.phasedarray
    DATASTREAM 0 INDEX: 0
    DATASTREAM 1 INDEX: 1
    BASELINE 0 INDEX:   0

    # RULES ############!
    NUM RULES:          2
    RULE 0 SOURCE:      SRC1,SRC2
    RULE 0 SCAN ID:     No0001
    RULE 0 CALCODE:     V
    RULE 0 QUAL:        2
    RULE 0 MJD START:   59000.041667
    RULE 0 MJD STOP:    59000.5
    RULE 0 CONFIG NAME: cfg
    RULE 1 CONFIG NAME: cfg

    @ a comment before a section header
    # FREQ TABLE #######!
    FREQ ENTRIES:       2
    FREQ (MHZ) 0:       230000.000000000000000
    BW (MHZ) 0:         64.000000000000000
    SIDEBAND 0:         U
    NUM CHANNELS 0:     128
    CHANS TO AVG 0:     1
    OVERSAMPLE FAC. 0:  1
    DECIMATION FAC. 0:  1
    PHASE CALS 0 OUT:   2
    PHASE CAL 0/0 INDEX:3
    PHASE CAL 0/1 INDEX:7
    FREQ (MHZ) 1:       230064.000000000000000
    BW (MHZ) 1:         32.000000000000000
    SIDEBAND 1:         L
    RX NAME 1:          1mm
    NUM CHANNELS 1:     64
    CHANS TO AVG 1:     2
    OVERSAMPLE FAC. 1:  1
    DECIMATION FAC. 1:  1
    PHASE CALS 1 OUT:   0

    # TELESCOPE TABLE ##!
    TELESCOPE ENTRIES:  1
    TELESCOPE NAME 0:   XX
    CLOCK REF MJD 0:    59000.0000000000
    CLOCK POLY ORDER 0: 1
    @ ***** Clock poly coeff N: has units microsec / sec^N ***** @
    CLOCK COEFF 0/0:    1.500000000000000e+00
    CLOCK COEFF 0/1:    -2.000000000000000e-09

    # DATASTREAM TABLE #!
    DATASTREAM ENTRIES: 2
    DATA BUFFER FACTOR: 32
    NUM DATA SEGMENTS:  8
    TELESCOPE INDEX:    0
    TSYS:               0.000000
    DATA FORMAT:        VDIF
    QUANTISATION BITS:  2
    DATA FRAME SIZE:    8032
    DATA SAMPLING:      REAL
    DATA SOURCE:        FILE
    FILTERBANK USED:    FALSE
    TCAL FREQUENCY:     80
    PHASE CAL INT (MHZ):1
    PHASE CAL BASE(MHZ):0.5
    NUM RECORDED FREQS: 2
    REC FREQ INDEX 0:   0
    CLK OFFSET 0 (us):  0.500000:0.010000:12.50
    FREQ OFFSET 0 (Hz): 0.000000
    NUM REC POLS 0:     1
    REC FREQ INDEX 1:   1
    CLK OFFSET 1 (us):  0.250000
    FREQ OFFSET 1 (Hz): -0.100000
    NUM REC POLS 1:     1
    REC BAND 0 POL:     R
    REC BAND 0 INDEX:   0
    REC BAND 1 POL:     R
    REC BAND 1 INDEX:   1
    NUM ZOOM FREQS:     0
    TELESCOPE INDEX:    0
    TSYS:               0.000000
    DATA FORMAT:        VDIF
    QUANTISATION BITS:  2
    DATA FRAME SIZE:    8032
    DATA SAMPLING:      REAL
    DATA SOURCE:        NETWORK
    FILTERBANK USED:    FALSE
    PHASE CAL INT (MHZ):0
    NUM RECORDED FREQS: 1
    REC FREQ INDEX 0:   0
    CLK OFFSET 0 (us):  0.000000:0.020000
    FREQ OFFSET 0 (Hz): 0.000000
    NUM REC POLS 0:     2
    REC BAND 0 POL:     L
    REC BAND 0 INDEX:   0
    REC BAND 1 POL:     R
    REC BAND 1 INDEX:   0
    NUM ZOOM FREQS:     2
    ZOOM FREQ INDEX 0:  0
    NUM ZOOM POLS 0:    1
    ZOOM FREQ INDEX 1:  1
    NUM ZOOM POLS 1:    1
    ZOOM BAND 0 POL:    L
    ZOOM BAND 0 INDEX:  0
    ZOOM BAND 1 POL:    L
    ZOOM BAND 1 INDEX:  1

    # BASELINE TABLE ###!
    BASELINE ENTRIES:   1
    D/STREAM A INDEX 0: 0
    D/STREAM B INDEX 0: 1
    NUM FREQS 0:        2
    POL PRODUCTS 0/0:   1
    D/STREAM A BAND 0:  0
    D/STREAM B BAND 0:  1
    POL PRODUCTS 0/1:   2
    D/STREAM A BAND 0:  1
    D/STREAM B BAND 0:  2
    D/STREAM A BAND 1:  1
    D/STREAM B BAND 1:  3

    # DATA TABLE #######!
    D/STREAM 0 FILES:   2
    FILE 0/0:           /data/x0.vdif
    FILE 0/1:           /data/x1.vdif
    D/STREAM 1 FILES:   0

    # NETWORK TABLE ####!
    PORT NUM 0:         0
    TCP WINDOW (KB) 0:  0
    PORT NUM 1:         eth0
    TCP WINDOW (KB) 1:  -1500

    @ a comment at the end
    """

    D = @inferred load_input(input)
    @test D.common == (; calc_filename = "job.calc", core_conf_filename = "job.threads", execute_time = 60.0u"s",
        start_mjd = 59000, start_seconds = 3600.5u"s", active_datastreams = 2, active_baselines = 1,
        vis_buffer_length = 40, output_format = "SWIN", output_filename = "job.difx")
    @test only(D.configs) == VLBIFiles.DifxConfig(; name="cfg", int_time=1.0u"s", subint=3200000u"ns", guard=2000u"ns",
        fringe_rotation_order=1, array_stride_length=0, xmac_stride_length=0, num_buffered_ffts=20,
        write_autocorrs=true, pulsar_config_file="job.binconfig", phased_array_config_file="job.phasedarray",
        datastream_indices=[0, 1], baseline_indices=[0])
    @test D.rules == [
        VLBIFiles.DifxRule(; source="SRC1,SRC2", scan_id="No0001", calcode="V", qual=2, mjd_start=59000.041667,
            mjd_stop=59000.5, config_name="cfg"),
        VLBIFiles.DifxRule(; source=nothing, scan_id=nothing, calcode=nothing, qual=nothing, mjd_start=nothing,
            mjd_stop=nothing, config_name="cfg")]
    @test D.freqs == [
        VLBIFiles.DifxFreq(; freq=230000.0u"MHz", bw=64.0u"MHz", sideband='U', rx_name=nothing, nchan=128,
            chans_to_avg=1, oversample=1, decimation=1, phase_cal_tones=[3, 7]),
        VLBIFiles.DifxFreq(; freq=230064.0u"MHz", bw=32.0u"MHz", sideband='L', rx_name="1mm", nchan=64,
            chans_to_avg=2, oversample=1, decimation=1, phase_cal_tones=Int[])]
    @test only(D.telescopes) == VLBIFiles.DifxTelescope(; name="XX", clock_ref_mjd=59000.0, clock_coeffs=[1.5, -2.0e-9])
    @test (D.data_buffer_factor, D.num_data_segments) == (32, 8)
    ds1, ds2 = D.datastreams
    @test (ds1.telescope_index, ds1.tsys, ds1.data_format, ds1.quantisation_bits, ds1.data_frame_size,
           ds1.data_sampling, ds1.data_source, ds1.filterbank_used) == (0, 0.0, "VDIF", 2, 8032, "REAL", "FILE", false)
    @test (ds1.tcal_frequency, ds1.phase_cal_interval, ds1.phase_cal_base) == (80u"Hz", 1.0u"MHz", 0.5u"MHz")
    @test (ds2.data_source, ds2.tcal_frequency, ds2.phase_cal_interval, ds2.phase_cal_base) ==
          ("NETWORK", nothing, 0.0u"MHz", nothing)
    @test ds1.recorded_freqs == [
        VLBIFiles.DifxRecordedFreq(; freq_index=0, clock_offset=0.5u"μs", clock_offset_delta=0.01u"μs",
            phase_offset=12.5u"°", freq_offset=0.0u"Hz", gain_offset=nothing, npol=1),
        VLBIFiles.DifxRecordedFreq(; freq_index=1, clock_offset=0.25u"μs", clock_offset_delta=nothing,
            phase_offset=nothing, freq_offset=-0.1u"Hz", gain_offset=nothing, npol=1)]
    @test only(ds2.recorded_freqs) == VLBIFiles.DifxRecordedFreq(; freq_index=0, clock_offset=0.0u"μs",
        clock_offset_delta=0.02u"μs", phase_offset=nothing, freq_offset=0.0u"Hz", gain_offset=nothing, npol=2)
    band(pol, local_freq_index) = VLBIFiles.DifxBand(; pol, local_freq_index)
    @test ds1.recorded_bands == [band('R', 0), band('R', 1)]
    @test isempty(ds1.zoom_freqs) && isempty(ds1.zoom_bands)
    @test ds2.recorded_bands == [band('L', 0), band('R', 0)]
    @test ds2.zoom_freqs ==
          [VLBIFiles.DifxZoomFreq(; freq_index=0, npol=1), VLBIFiles.DifxZoomFreq(; freq_index=1, npol=1)]
    @test ds2.zoom_bands == [band('L', 0), band('L', 1)]
    product(band_a, band_b) = VLBIFiles.DifxPolProduct(; band_a, band_b)
    @test only(D.baselines) == VLBIFiles.DifxBaseline(; datastream_a=0, datastream_b=1, freqs=StructArray([
        VLBIFiles.DifxBaselineFreq(; target_freq=nothing, products=StructArray([product(0, 1)])),
        VLBIFiles.DifxBaselineFreq(; target_freq=nothing, products=StructArray([product(1, 2), product(1, 3)]))]))
    @test D.data_files == [["/data/x0.vdif", "/data/x1.vdif"], String[]]
    @test D.network == [VLBIFiles.DifxNetworkPort(; port="0", tcp_window=0),
                        VLBIFiles.DifxNetworkPort(; port="eth0", tcp_window=-1500)]
    D2 = load_input(input)
    @test D2 == D && isequal(D2, D)

    # difxio parserow strips every byte up to and including space around keys and values, tabs included
    @test load_input(replace(input, "OUTPUT FORMAT:      SWIN" => "OUTPUT FORMAT\t:\tSWIN\t\x01")) == D
    # the phased-array file key in the spelling the readers expect
    @test load_input(replace(input, "PHASED ARRAY CONNFIG FILE:" => "PHASED ARRAY CONFIG FILE: ")) == D

    # the version-specific keys, at every place they can occur: DiFX 2.7 writes both, trunk since 5ae46b4d TARGET FREQ
    with_gain(text) = replace(text, r"(FREQ OFFSET (\d) \(Hz\):.*\n)" => s"\1GAIN OFFSET \2:      0.500000\n")
    with_target(text) = replace(text, r"(POL PRODUCTS 0/(\d))" => s"TARGET FREQ 0/\2:    1\n\1")
    input27 = with_gain(with_target(input))
    D27 = load_input(input27)
    @test all(ds -> ds.recorded_freqs.gain_offset == fill(0.5, length(ds.recorded_freqs)), D27.datastreams)
    @test only(D27.baselines).freqs.target_freq == [1, 1]
    Dtrunk = load_input(with_target(input))
    @test all(ds -> all(isnothing, ds.recorded_freqs.gain_offset), Dtrunk.datastreams)
    @test only(Dtrunk.baselines).freqs.target_freq == [1, 1]

    # number grammars: C ints, and the decimal/exponent forms of the C writers
    @testset for s in ["-2147483648", "2147483647"]
        @test only(load_input(replace(input, setkey("NUM BUFFERED FFTS", s))).configs).num_buffered_ffts ==
              parse(Int, s)
    end
    @testset for s in ["0x10", "0o17", "0b1", "+20", "2147483648", "-2147483649", "20.0", "2e1", "1_0"]
        @test_throws "job.input:22: cannot parse the value `$s` of key `NUM BUFFERED FFTS`" load_input(
            replace(input, setkey("NUM BUFFERED FFTS", s)))
    end
    @testset for (s, v) in ["230000" => 230000.0, "230000." => 230000.0, ".5" => 0.5, "+2.5e+05" => 2.5e5,
                            "-1E3" => -1000.0, "2.3e5" => 2.3e5]
        @test load_input(replace(input, setkey("FREQ (MHZ) 0", s))).freqs[1].freq == v * u"MHz"
    end
    @testset for s in ["0x1p3", "nan", "-nan", "NaN", "inf", "-Inf", "infinity", "1e400", "1.5f", "1,5", "1.5.0", "e5",
                       "."]
        @test_throws "job.input:46: cannot parse the value `$s` of key `FREQ (MHZ) 0`" load_input(
            replace(input, setkey("FREQ (MHZ) 0", s)))
    end
    # the clock offset: one to three numbers joined by `:` without spaces
    @testset for s in ["0.25:x", "0.25 :0.01", "0.25: 0.01", "0.25::0.01", "0.25:", "1:2:3:4", "nan"]
        @test_throws "job.input:96: cannot parse the value `$s` of key `CLK OFFSET 1 (us)`" load_input(
            replace(input, setkey("CLK OFFSET 1 (us)", s)))
    end

    # value mutations: the full message once per kind, then its location, key and value
    @testset for (key, value, msg) in [
        ("NUM CHANNELS 0", "12x8", "job.input:49: cannot parse the value `12x8` of key `NUM CHANNELS 0`"),
        ("WRITE AUTOCORRS", "T", "job.input:23: cannot parse the value `T` of key `WRITE AUTOCORRS`"),
        ("SIDEBAND 1", "LOWER", "job.input:58: cannot parse the value `LOWER` of key `SIDEBAND 1`"),
        ("START SECONDS", "", "job.input:6: cannot parse the value `` of key `START SECONDS`"),
        ("SIDEBAND 1", "X", "job.input:58: key `SIDEBAND 1` has the value `X`, expected one of `UL`"),
        ("REC BAND 0 POL", "Q", "job.input:99: key `REC BAND 0 POL` has the value `Q`"),
        ("ZOOM BAND 1 POL", "l", "job.input:129: key `ZOOM BAND 1 POL` has the value `l`"),
        # indices outside their tables
        ("REC FREQ INDEX 1", 2, "job.input:95: key `REC FREQ INDEX 1` is 2, outside the 0-based range of 2 entries"),
        ("ZOOM BAND 1 INDEX", 2, "job.input:130: key `ZOOM BAND 1 INDEX` is 2,"),
        ("D/STREAM A BAND 0", 2, "job.input:138: key `D/STREAM A BAND 0` is 2,"),
        ("D/STREAM B BAND 1", 4, "job.input:144: key `D/STREAM B BAND 1` is 4,"),
        ("D/STREAM B INDEX 0", 2, "job.input:135: key `D/STREAM B INDEX 0` is 2,"),
        ("DATASTREAM 1 INDEX", 2, "job.input: a configuration's DATASTREAM INDEX is outside the 2 datastreams"),
        ("BASELINE 0 INDEX", 1, "job.input: a configuration's BASELINE INDEX is outside the 1 baselines"),
        ("RULE 1 CONFIG NAME", "other", "job.input:41: key `RULE 1 CONFIG NAME` names no configuration"),
        # counts that disagree with the entries that follow
        ("NUM RULES", -1, "job.input:33: key `NUM RULES` is a negative count"),
        ("FREQ ENTRIES", 3, "job.input:65: expected key `FREQ (MHZ) 2`, found ``"),
        ("NUM REC POLS 1", 0, "job.input:101: expected key `NUM ZOOM FREQS`, found `REC BAND 1 POL`"),
        ("NUM FREQS 0", 1,
         "job.input:140: expected section header `# DATA TABLE #######!`, found `POL PRODUCTS 0/1:   2`"),
        # the NETWORK TABLE: present exactly when a datastream reads from the network
        ("DATA SOURCE", "FILE", "job.input:152: unexpected line `# NETWORK TABLE ####!` after the end of the content"),
    ]
        @test_throws msg load_input(replace(input, setkey(key, value)))
    end

    # structural mutations: lines removed, added, renamed or truncated, and the encoding
    combination(gain, target) = "job.input: GAIN OFFSET at $gain of 3 recorded frequencies and TARGET FREQ at $target"
    @testset for (text, msg) in [
        replace(input, "START MJD:          59000\n" => "START MJD:          59000\r\n") =>
            "job.input:5: carriage return",
        replace(input, "SRC1,SRC2" => "SRC1,SRCé") => "job.input:34: non-ASCII or invalid UTF-8 byte",
        replace(input, "SRC1,SRC2" => "SRC1,SRC\xff") => "job.input:34: non-ASCII",
        replace(input, "BW (MHZ) 0:" => "BANDWIDTH (MHZ) 0:") =>
            "job.input:47: expected key `BW (MHZ) 0`, found `BANDWIDTH (MHZ) 0`",
        replace(input, "TSYS:" => "TSYSX:"; count=1) => "job.input:80: expected key `TSYS`, found `TSYSX`",
        replace(input, "GUARD NANOSECONDS:  2000\n" => "") =>
            "job.input:18: expected key `GUARD NANOSECONDS`, found `FRINGE ROTN ORDER`",
        replace(input, "START MJD:          59000\n" => "START MJD:          59000\n"^2) =>
            "job.input:6: expected key `START SECONDS`, found `START MJD`",
        replace(input, "PHASED ARRAY CONNFIG FILE:" => "PHASED ARRAY FILE:") =>
            "job.input:27: expected key `(\"PHASED ARRAY CONNFIG FILE\", \"PHASED ARRAY CONFIG FILE\")`, found " *
            "`PHASED ARRAY FILE`",
        replace(input, "FILTERBANK USED:    FALSE" => "FILTERBANK USED"; count=1) =>
            "job.input:86: key `FILTERBANK USED` is not followed by `:`",
        first(input, findfirst("CLK OFFSET 1", input)[1] - 1) =>
            "job.input:96: file ends where key `CLK OFFSET 1 (us)` is expected",
        first(input, findfirst("# DATA TABLE", input)[1] - 1) =>
            "job.input:146: file ends where section header `# DATA TABLE #######!` is expected",
        first(input, findfirst("# NETWORK TABLE", input)[1] - 1) =>
            "job.input:152: file ends where section header `# NETWORK TABLE ####!`",
        input * "EXTRA:              1\n" => "job.input:159: unexpected line `EXTRA:              1`",
        # version-specific keys: at every place or none, in a combination some version writes
        replace(input, r"(FREQ OFFSET 0 \(Hz\): 0.000000\n)" => s"\1GAIN OFFSET 0:      0.500000\n"; count=1) =>
            combination(1, 0) * " of 2 baseline frequencies, a combination no DiFX version writes",
        replace(input, r"(FREQ OFFSET 1 \(Hz\):.*\n)" => s"\1GAIN OFFSET 1:      0.500000\n") => combination(1, 0),
        with_gain(input) => combination(3, 0),
        replace(input, r"(POL PRODUCTS 0/1)" => s"TARGET FREQ 0/1:    1\n\1") => combination(0, 1),
        replace(input27, setkey("TARGET FREQ 0/1", 2)) => "job.input:144: key `TARGET FREQ 0/1` is 2,",
    ]
        @test_throws msg load_input(text)
    end
end

@testitem "DiFX .calc: strict parsing (unit)" setup=[DifxFiles] begin
    using Unitful, UnitfulAngles, StaticArrays, Dates
    load_calc(text) = load_written(VLBIFiles.DifxCalc, "job.calc", text)

    calc = """
    JOB ID:             7
    JOB START TIME:     59000.0416667
    JOB STOP TIME:      59000.0423611
    DUTY CYCLE:         0.500
    OBSCODE:            TEST
    DIFX VERSION:       DiFX-2.7.1
    DIFX LABEL:         label
    SUBJOB ID:          0
    SUBARRAY ID:        0
    VEX FILE:           job.vex
    START MJD:          59000.0416667
    START YEAR:         2020
    START MONTH:        5
    START DAY:          31
    START HOUR:         1
    START MINUTE:       0
    START SECOND:       0
    SPECTRAL AVG:       1
    TAPER FUNCTION:     UNIFORM
    NUM TELESCOPES:     1
    TELESCOPE 0 NAME:   XX
    TELESCOPE 0 MOUNT:  AZEL
    TELESCOPE 0 OFFSET (m):0.500000
    TELESCOPE 0 X (m):  1.000000
    TELESCOPE 0 Y (m):  2.000000
    TELESCOPE 0 Z (m):  3.000000
    TELESCOPE 0 SHELF:  NONE
    NUM SOURCES:        2
    SOURCE 0 NAME:      SRC1
    SOURCE 0 RA:         1.0000000000000000
    SOURCE 0 DEC:       -0.5000000000000000
    SOURCE 0 CALCODE:   V
    SOURCE 0 QUAL:      0
    SOURCE 1 NAME:      SRC2
    SOURCE 1 RA:         1.2500000000000000
    SOURCE 1 DEC:        0.2500000000000000
    SOURCE 1 CALCODE:   
    SOURCE 1 QUAL:      1
    @ a comment between keys
    NUM SCANS:          1
    SCAN 0 IDENTIFIER:  No0001
    SCAN 0 START (S):   0
    SCAN 0 DUR (S):     60
    SCAN 0 OBS MODE NAME:mode
    SCAN 0 UVSHIFT INTERVAL (NS):2000000000
    SCAN 0 AC AVG INTERVAL (NS):2000000
    SCAN 0 POINTING SRC:0
    SCAN 0 NUM PHS CTRS:2
    SCAN 0 PHS CTR 0:   1
    SCAN 0 PHS CTR 1:   0
    NUM EOPS:           1
    EOP 0 TIME (mjd):   59000
    EOP 0 TAI_UTC (sec):37
    EOP 0 UT1_UTC (sec):-0.2000000000000000
    EOP 0 XPOLE (arcsec): 0.1000000000000000
    EOP 0 YPOLE (arcsec): 0.3000000000000000
    NUM SPACECRAFT:     2
    FRAME:              J2000
    SPACECRAFT 0 NAME:  SAT
    SPACECRAFT 0 ROWS:  2
    SPACECRAFT 0 ROW 0: 59000.041666666666666667 1.00000000000000e+07 2.00000000000000e+06 -3.00000000000000e+06 \
        1.00000000000000e+03 -2.00000000000000e+03 5.00000000000000e+00
    SPACECRAFT 0 ROW 1: 59000.042361111111111111 1.00100000000000e+07 1.99000000000000e+06 -3.00500000000000e+06 \
        1.00100000000000e+03 -2.00100000000000e+03 5.10000000000000e+00
    SPACECRAFT 1 NAME:  SAT2
    SPACECRAFT 1 EPHEM: sat2.bsp
    SPACECRAFT 1 ID:    -12345
    SPACECRAFT 1 ROWS:  1
    SPACECRAFT 1 ROW 0: 59000.500000000000000000 4.00000000000000e+07 0.00000000000000e+00 0.00000000000000e+00 \
        0.00000000000000e+00 3.00000000000000e+03 0.00000000000000e+00
    IM FILENAME:        job.im
    FLAG FILENAME:      job.flag
    """

    C = @inferred load_calc(calc)
    @test (C.job_id, C.job_start, C.job_stop, C.delay_model, C.duty_cycle) ==
          (7, 59000.0416667, 59000.0423611, nothing, 0.5)
    @test (C.obscode, C.difx_version, C.difx_label, C.subjob_id, C.subarray_id, C.vex_file) ==
          ("TEST", "DiFX-2.7.1", "label", 0, 0, "job.vex")
    @test C.start == DateTime(2020, 5, 31, 1, 0, 0)
    @test (C.spectral_avg, C.taper_function, C.im_filename, C.flag_filename) == (1, "UNIFORM", "job.im", "job.flag")
    @test only(C.telescopes) == VLBIFiles.DifxCalcTelescope(; name="XX", mount="AZEL", axis_offset=0.5u"m",
        xyz=SVector(1.0, 2.0, 3.0)u"m", shelf="NONE")
    @test C.sources == [VLBIFiles.DifxSource(; name="SRC1", ra=1.0u"rad", dec=-0.5u"rad", calcode="V", qual=0),
                        VLBIFiles.DifxSource(; name="SRC2", ra=1.25u"rad", dec=0.25u"rad", calcode="", qual=1)]
    @test only(C.scans) == VLBIFiles.DifxScan(; identifier="No0001", start=0u"s", duration=60u"s", obs_mode_name="mode",
        uvshift_interval=2000000000u"ns", ac_avg_interval=2000000u"ns", pointing_src=0, phase_centres=[1, 0])
    @test only(C.eops) == VLBIFiles.DifxEOP(; mjd=59000, tai_utc=37u"s", ut1_utc=-0.2u"s", xpole=0.1u"arcsecond",
        ypole=0.3u"arcsecond")
    sc1, sc2 = C.spacecraft
    @test (sc1.frame, sc1.name, sc1.ephem, sc1.id) == ("J2000", "SAT", nothing, nothing)
    @test sc1.rows == [
        VLBIFiles.DifxSpacecraftRow(; mjd=59000, frac_day=0.041666666666666667, xyz=SVector(1.0e7, 2.0e6, -3.0e6)u"m",
            velocity=SVector(1000.0, -2000.0, 5.0)u"m/s"),
        VLBIFiles.DifxSpacecraftRow(; mjd=59000, frac_day=0.042361111111111111,
            xyz=SVector(1.001e7, 1.99e6, -3.005e6)u"m", velocity=SVector(1001.0, -2001.0, 5.1)u"m/s")]
    # no FRAME line: the frame is absent
    @test (sc2.frame, sc2.name, sc2.ephem, sc2.id) == (nothing, "SAT2", "sat2.bsp", "-12345")
    @test only(sc2.rows) == VLBIFiles.DifxSpacecraftRow(; mjd=59000, frac_day=0.5, xyz=SVector(4.0e7, 0.0, 0.0)u"m",
        velocity=SVector(0.0, 3000.0, 0.0)u"m/s")
    @test load_calc(replace(calc, "JOB STOP TIME:      59000.0423611\n" =>
                                  "JOB STOP TIME:      59000.0423611\nDELAY MODEL:        model.txt\n")).delay_model ==
          "model.txt"
    @test load_calc(calc * "@ a comment at the end\n") == C

    # a spacecraft row: `MJD.fraction` and six numbers
    @test load_calc(replace(calc, setkey("SPACECRAFT 0 ROW 1", "59000.5 1 2 3 4 5 6"))).spacecraft[1].rows[2] ==
          VLBIFiles.DifxSpacecraftRow(; mjd=59000, frac_day=0.5, xyz=SVector(1.0, 2.0, 3.0)u"m",
                                      velocity=SVector(4.0, 5.0, 6.0)u"m/s")
    @testset for s in ["59000.5 1 2 3 4 5", "59000.5 1 2 3 4 5 6 7", "59000 1 2 3 4 5 6", "+59000.5 1 2 3 4 5 6",
                       "59000.5 1 2 3 4 5 inf"]
        @test_throws "job.calc:62: cannot parse the value `$s` of key `SPACECRAFT 0 ROW 1`" load_calc(
            replace(calc, setkey("SPACECRAFT 0 ROW 1", s)))
    end

    # value mutations: the full message once per kind, then its location, key and value
    @testset for (key, value, msg) in [
        # START MJD agrees with START YEAR … SECOND to its 7 decimals
        ("START MJD", 59000.0416668,
         "job.calc:11: START MJD 59000.0416668 differs from the START YEAR … SECOND lines, 2020-05-31T01:00:00"),
        ("START MJD", 59000.0416666, "job.calc:11: START MJD 59000.0416666 differs"),
        ("START MINUTE", 1, "job.calc:11: START MJD 59000.0416667 differs from the START YEAR … SECOND lines, " *
                            "2020-05-31T01:01:00"),
        ("NUM SOURCES", 3, "job.calc:40: expected key `SOURCE 2 NAME`, found `NUM SCANS`"),
        ("SOURCE 0 RA", "nan", "job.calc:30: cannot parse the value `nan` of key `SOURCE 0 RA`"),
        ("SCAN 0 POINTING SRC", 2,
         "job.calc:47: key `SCAN 0 POINTING SRC` is 2, outside the 0-based range of 2 entries"),
        ("SCAN 0 PHS CTR 1", -1, "job.calc:50: key `SCAN 0 PHS CTR 1` is -1,"),
    ]
        @test_throws msg load_calc(replace(calc, setkey(key, value)))
    end
    @testset for (text, msg) in [
        replace(calc, "OBSCODE:            TEST\n" => "") => "job.calc:5: expected key `OBSCODE`, found `DIFX VERSION`",
        replace(calc, "@ a comment between keys\n" => "@ a comment between keys\n\n") =>
            "job.calc:40: expected key `NUM SCANS`, found ``",
        replace(calc, "SPACECRAFT 1 EPHEM: sat2.bsp\n" => "",
                "SPACECRAFT 1 NAME:  SAT2\n" => "SPACECRAFT 1 NAME:  SAT2\n" * "SPACECRAFT 1 EPHEM: sat2.bsp\n"^2) =>
            "job.calc:65: expected key `SPACECRAFT 1 ROWS`, found `SPACECRAFT 1 EPHEM`",
        first(calc, findfirst("FLAG FILENAME", calc)[1] - 1) =>
            "job.calc:69: file ends where key `FLAG FILENAME` is expected",
        calc * "EXTRA:              1\n" =>
            "job.calc:70: unexpected line `EXTRA:              1` after the end of the content",
        calc * "\n" => "job.calc:70: unexpected line ``",
    ]
        @test_throws msg load_calc(text)
    end
end

@testitem "DiFX .im: strict parsing (unit)" setup=[DifxFiles] begin
    using Unitful, Dates
    load_im(text) = load_written(VLBIFiles.DifxIM, "job.im", text)

    # two-term polynomials: row k of a model holds `k.0 -k.5`, shifted by `offset`
    rows(prefix, keys; offset=0) =
        join(["$prefix $key: $(k + offset).0 -$(k + offset).5" for (k, key) in enumerate(keys)], "\n")
    base_rows = ["DELAY (us)", "DRY (us)", "WET (us)", "AZ"]
    el_rows = ["EL CORR", "EL GEOM", "PAR ANGLE"]
    sta_rows = ["STA X (m)", "STA Y (m)", "STA Z (m)"]
    uvw_rows = ["U (m)", "V (m)", "W (m)"]
    lm_rows = ["dDELAYdL", "dDELAYdM", "d2DELAYdLdL", "d2DELAYdLdM", "d2DELAYdMdM"]
    xyz_rows = ["dDELAYdX", "dDELAYdY", "dDELAYdZ", "d2DELAYdXdX", "d2DELAYdXdY", "d2DELAYdXdZ", "d2DELAYdYdY",
                "d2DELAYdYdZ", "d2DELAYdZdZ"]
    # scan 0: LM derivatives and two sources; scan 1: XYZ derivatives and station positions; scan 2: two polynomials
    im = """
    CALC SERVER:        NONE
    CALC PROGRAM:       CALCIF2
    CALC VERSION:       9
    START YEAR:         2020
    START MONTH:        5
    START DAY:          31
    START HOUR:         1
    START MINUTE:       0
    START SECOND:       0
    POLYNOMIAL ORDER:   1
    INTERVAL (SECS):    120
    ABERRATION CORR:    EXACT
    NUM TELESCOPES:     1
    TELESCOPE 0 NAME:   XX
    NUM SCANS:          3
    SCAN 0 POINTING SRC:SRC1
    SCAN 0 NUM PHS CTRS:1
    SCAN 0 PHS CTR 0 SRC:SRC1
    SCAN 0 NUM POLY:    1
    SCAN 0 DELTA LM (rad):0.00000100
    SCAN 0 POLY 0 MJD:  59000
    SCAN 0 POLY 0 SEC:  3600
    $(rows("SRC 0 ANT 0", [base_rows; el_rows; uvw_rows; lm_rows]))
    $(rows("SRC 1 ANT 0", [base_rows; uvw_rows; lm_rows]; offset=20))
    SCAN 1 POINTING SRC:SRC2
    SCAN 1 NUM PHS CTRS:0
    SCAN 1 NUM POLY:    1
    SCAN 1 DELTA XYZ (m):10.000
    SCAN 1 POLY 0 MJD:  59000
    SCAN 1 POLY 0 SEC:  3720
    $(rows("SRC 0 ANT 0", [base_rows; sta_rows; uvw_rows; xyz_rows]))
    SCAN 2 POINTING SRC:SRC1
    SCAN 2 NUM PHS CTRS:0
    SCAN 2 NUM POLY:    2
    SCAN 2 POLY 0 MJD:  59000
    SCAN 2 POLY 0 SEC:  3840
    $(rows("SRC 0 ANT 0", [base_rows; uvw_rows]))
    SCAN 2 POLY 1 MJD:  59000
    SCAN 2 POLY 1 SEC:  3960
    $(rows("SRC 0 ANT 0", [base_rows; uvw_rows]; offset=40))
    """

    M = @inferred load_im(im)
    @test (M.calc_server, M.calc_program, M.calc_version, M.aberration_corr) == ("NONE", "CALCIF2", 9, "EXACT")
    @test M.start == DateTime(2020, 5, 31, 1, 0, 0)
    @test (M.poly_order, M.interval, M.telescopes) == (1, 120u"s", ["XX"])
    s0, s1, s2 = M.scans
    @test (s0.pointing_src, s0.phase_centre_srcs, s0.delta_lm, s0.delta_xyz) ==
          ("SRC1", ["SRC1"], 1.0e-6u"rad", nothing)
    @test (s1.pointing_src, s1.phase_centre_srcs, s1.delta_lm, s1.delta_xyz) == ("SRC2", String[], nothing, 10.0u"m")
    @test (s2.pointing_src, s2.phase_centre_srcs, s2.delta_lm, s2.delta_xyz) == ("SRC1", String[], nothing, nothing)
    @test (s0.polys.mjd, s0.polys.sec, s1.polys.sec, s2.polys.mjd, s2.polys.sec) ==
          ([59000], [3600u"s"], [3720u"s"], [59000, 59000], [3840, 3960]u"s")
    @test size(only(s0.polys).models) == (1, 2) && size(only(s1.polys).models) == (1, 1)
    @test all(p -> size(p.models) == (1, 1), s2.polys)
    poly(k) = [k, -k - 0.5]
    m00, m01 = only(s0.polys).models[1, :]
    @test m00 == VLBIFiles.DifxIMModel(; delay=poly(1), dry=poly(2), wet=poly(3), az=poly(4), el_corr=poly(5),
        el_geom=poly(6), par_angle=poly(7), sta=nothing, u=poly(8), v=poly(9),
        w=poly(10), lm=VLBIFiles.DifxIMLMDerivatives(; ddelay_dl=poly(11), ddelay_dm=poly(12), d2delay_dldl=poly(13),
            d2delay_dldm=poly(14), d2delay_dmdm=poly(15)),
        xyz=nothing)
    @test m01 == VLBIFiles.DifxIMModel(; delay=poly(21), dry=poly(22), wet=poly(23), az=poly(24), el_corr=nothing,
        el_geom=nothing, par_angle=nothing, sta=nothing, u=poly(25), v=poly(26),
        w=poly(27), lm=VLBIFiles.DifxIMLMDerivatives(; ddelay_dl=poly(28), ddelay_dm=poly(29), d2delay_dldl=poly(30),
            d2delay_dldm=poly(31), d2delay_dmdm=poly(32)),
        xyz=nothing)
    @test only(only(s1.polys).models) == VLBIFiles.DifxIMModel(; delay=poly(1), dry=poly(2), wet=poly(3), az=poly(4),
        el_corr=nothing, el_geom=nothing, par_angle=nothing, sta=(; x=poly(5), y=poly(6), z=poly(7)), u=poly(8),
        v=poly(9), w=poly(10), lm=nothing,
        xyz=VLBIFiles.DifxIMXYZDerivatives(; ddelay_dx=poly(11), ddelay_dy=poly(12), ddelay_dz=poly(13),
            d2delay_dxdx=poly(14), d2delay_dxdy=poly(15), d2delay_dxdz=poly(16), d2delay_dydy=poly(17),
            d2delay_dydz=poly(18), d2delay_dzdz=poly(19)))
    @test map(p -> only(p.models).delay, s2.polys) == [poly(1), poly(41)]
    @test map(p -> only(p.models).w, s2.polys) == [poly(7), poly(47)]

    # value mutations: the full message once per kind, then its location, key and value
    @testset for (key, value, msg) in [
        ("SRC 0 ANT 0 AZ", "4.0", "job.im:26: key `SRC 0 ANT 0 AZ` has 1 values, expected 2"),
        ("SRC 0 ANT 0 WET (us)", "3.0 x", "job.im:25: cannot parse the value `3.0 x` of key `SRC 0 ANT 0 WET (us)`"),
        ("SRC 0 ANT 0 WET (us)", "3.0 nan",
         "job.im:25: cannot parse the value `3.0 nan` of key `SRC 0 ANT 0 WET (us)`"),
        ("SCAN 2 NUM POLY", 3, "job.im:96: file ends where key `SCAN 2 POLY 2 MJD` is expected"),
        ("NUM TELESCOPES", -1, "job.im:13: key `NUM TELESCOPES` is a negative count"),
        ("POLYNOMIAL ORDER", -1, "job.im:10: key `POLYNOMIAL ORDER` is a negative count"),
    ]
        @test_throws msg load_im(replace(im, setkey(key, value)))
    end
    @testset for (text, msg) in [
        replace(im, "SRC 0 ANT 0 U (m): 8.0 -8.5\n" => ""; count=1) =>
            "job.im:30: expected key `SRC 0 ANT 0 U (m)`, found `SRC 0 ANT 0 V (m)`",
        replace(im, "SRC 1 ANT 0 dDELAYdM: 29.0 -29.5\n" => "") =>
            "job.im:46: expected key `SRC 1 ANT 0 dDELAYdM`, found `SRC 1 ANT 0 d2DELAYdLdL`",
        # an antenna's rows omitted, as writeDifxIM does for an antenna without a model
        replace(im, setkey("NUM TELESCOPES", 2),
                "TELESCOPE 0 NAME:   XX\n" => "TELESCOPE 0 NAME:   XX\nTELESCOPE 1 NAME:   YY\n") =>
            "job.im:39: expected key `SRC 0 ANT 1 DELAY (us)`, found `SRC 1 ANT 0 DELAY (us)`",
        # station positions: all three or none
        replace(im, "SRC 0 ANT 0 STA X (m): 5.0 -5.5\n" => "") =>
            "job.im:60: expected key `SRC 0 ANT 0 U (m)`, found `SRC 0 ANT 0 STA Y (m)`",
        replace(im, "SRC 0 ANT 0 STA Z (m): 7.0 -7.5\n" => "") =>
            "job.im:62: expected key `SRC 0 ANT 0 STA Z (m)`, found `SRC 0 ANT 0 U (m)`",
        # derivative rows exactly with their DELTA, at most one DELTA per scan
        replace(im, "SCAN 0 DELTA LM (rad):0.00000100\n" =>
                    "SCAN 0 DELTA LM (rad):0.00000100\nSCAN 0 DELTA XYZ (m):10.000\n") =>
            "job.im:21: scan 0 has both DELTA LM and DELTA XYZ",
        replace(im, "SCAN 0 DELTA LM (rad):0.00000100\n" => "") =>
            "job.im:32: expected key `SRC 1 ANT 0 DELAY (us)`, found `SRC 0 ANT 0 dDELAYdL`",
        replace(im, "SCAN 1 DELTA XYZ (m):10.000\n" => "") =>
            "job.im:65: expected key `SCAN 2 POINTING SRC`, found `SRC 0 ANT 0 dDELAYdX`",
        replace(im, "SCAN 1 DELTA XYZ (m):10.000" => "SCAN 1 DELTA LM (rad):0.00000100") =>
            "job.im:66: expected key `SRC 0 ANT 0 dDELAYdL`, found `SRC 0 ANT 0 dDELAYdX`",
        replace(im, "SCAN 2 NUM POLY:    2" => "SCAN 2 NUM POLY:    2\nSCAN 2 DELTA LM (rad):0.00000100") =>
            "job.im:88: expected key `SRC 0 ANT 0 dDELAYdL`, found `SCAN 2 POLY 1 MJD`",
        im * "EXTRA:              1\n" =>
            "job.im:96: unexpected line `EXTRA:              1` after the end of the content",
    ]
        @test_throws msg load_im(text)
    end
end

@testitem "DiFX SWIN, DiFX 2.6.2 (e21f19-1-b4_1014)" tags=[:external_data] setup=[TestData] begin
    using Unitful, StaticArrays, Accessors
    # expected values read from the file with Python `struct`, independently of the reader
    D = VLBIFiles.load(VLBIFiles.DifxInput, testdata("difx/e21f19-1-b4_1014.input"))
    t = @inferred VLBIFiles.load(VLBIFiles.DifxSwin,
                                 testdata("difx/e21f19-1-b4_1014.difx/DIFX_59323_012480.s0000.b0000"), D)
    @test length(t) == 752
    @test all(==(116), length.(t.visibility))
    header(r) = @delete r.visibility
    @test header(@inferred t[1]) == (; baseline=257, mjd=59323, seconds=12480.2u"s", config_index=0, source_index=0,
        freq_index=35, pol_pair=('X', 'X'), pulsar_bin=0, weight=0.9631999731063843, uvw=SVector(0.0, 0.0, 0.0)u"m")
    @test header(t[129]) == (; baseline=258, mjd=59323, seconds=12480.2u"s", config_index=0, source_index=0,
        freq_index=35, pol_pair=('X', 'L'), pulsar_bin=0, weight=0.9631999731063843,
        uvw=SVector(5888990.257731577, 6186720.365735453, -1191100.0992704253)u"m")
    @test header(t[752]) == (; baseline=514, mjd=59323, seconds=12480.6u"s", config_index=0, source_index=0,
        freq_index=65, pol_pair=('R', 'R'), pulsar_bin=0, weight=1.0, uvw=SVector(0.0, 0.0, 0.0)u"m")
    @test eltype(t.baseline) == Int32 && eltype(t.freq_index) == Int32

    vis = @inferred t.visibility[129]
    @test length(vis) == 116 && eltype(vis) == ComplexF32
    @test vis[[1, 2, 58, 116]] == [-0.008556937f0 - 0.00218697f0im, -0.0037088671f0 - 0.0018206812f0im,
                                   -0.0033601616f0 + 0.0009222925f0im, -0.0022325923f0 + 0.000863101f0im]
    @test (@inferred t.visibility[1][58]) === 4.234911f0 + 0f0im
    @test t.visibility[1][[1, 2, 116]] == [4.1697593f0, 4.1038747f0, 4.3423257f0]
    @test t.visibility[2][[1, 2, 58, 116]] == [4.3131886f0, 4.2340007f0, 4.1907477f0, 4.325396f0]
    @test t.visibility[377][[1, 2, 58, 116]] == [4.1798587f0, 4.1020913f0, 4.2323465f0, 4.345454f0]
    @test t.visibility[752][[1, 2, 58, 116]] == [3.781852f0, 3.768385f0, 2.5604682f0, 1.9179698f0]
    @test t[100].freq_index == 38 && t[100].pol_pair == ('Y', 'Y')
    @test t[377].seconds == 12480.6u"s" && t[377].weight == 1.0

    @test unique(t.seconds) == [12480.2, 12480.6]u"s" && all(==(59323), t.mjd)
    @test [count(==(b), t.baseline) for b in (257, 258, 514)] == [256, 248, 248]
    @test issubset(t.baseline, (257, 258, 514))
    @test issetequal(t.pol_pair[t.baseline .== 258], [('X', 'L'), ('X', 'R'), ('Y', 'L'), ('Y', 'R')])
    @test issetequal(t.pol_pair[t.baseline .== 514], [('L', 'L'), ('L', 'R'), ('R', 'L'), ('R', 'R')])
    @test sort(unique(t.freq_index)) == 35:66
    @test all(iszero, t.config_index) && all(iszero, t.source_index) && all(iszero, t.pulsar_bin)
    @test sort(unique(t.weight)) == [0.9631999731063843, 0.9678400158882141, 1.0]
    @test all(iszero, t.uvw[t.baseline .!= 258]) && !any(iszero, t.uvw[t.baseline .== 258])
end

@testitem "DiFX SWIN, DiFX 2.7.1 (e21f19-1-b2_1014)" tags=[:external_data] setup=[TestData] begin
    using Unitful, StaticArrays, Accessors
    # expected values read from the file with Python `struct`, independently of the reader
    D = VLBIFiles.load(VLBIFiles.DifxInput, testdata("difx/e21f19-1-b2_1014.input"))
    t = @inferred VLBIFiles.load(VLBIFiles.DifxSwin,
                                 testdata("difx/e21f19-1-b2_1014.difx/DIFX_59323_012480.s0000.b0000"), D)
    @test length(t) == 1464
    @test all(==(116), length.(t.visibility))
    header(r) = @delete r.visibility
    @test header(t[1]) == (; baseline=257, mjd=59323, seconds=12480.2u"s", config_index=0, source_index=0,
        freq_index=67, pol_pair=('X', 'X'), pulsar_bin=0, weight=0.9631999731063843, uvw=SVector(0.0, 0.0, 0.0)u"m")
    @test header(t[138]) == (; baseline=258, mjd=59323, seconds=12480.2u"s", config_index=0, source_index=0,
        freq_index=76, pol_pair=('X', 'L'), pulsar_bin=0, weight=0.9177904725074768,
        uvw=SVector(6259088.525912709, 6672861.523171106, -2161580.3970225058)u"m")
    @test header(t[1464]) == (; baseline=771, mjd=59323, seconds=12480.6u"s", config_index=0, source_index=0,
        freq_index=98, pol_pair=('R', 'R'), pulsar_bin=0, weight=1.0, uvw=SVector(0.0, 0.0, 0.0)u"m")
    @test t.visibility[1][[1, 2, 58, 116]] == [5.2631435f0, 5.175479f0, 4.320653f0, 0.592961f0]
    @test t.visibility[138][[1, 2, 58, 116]] ==
          [0, 0, -0.0015992323f0 - 0.0015698188f0im, -0.0032514555f0 - 0.004078445f0im]
    @test t.visibility[733][[1, 2, 58, 116]] == [5.2427425f0, 5.152154f0, 4.312646f0, 0.5886003f0]
    @test t.visibility[1464][[1, 2, 58, 116]] == [3.376395f0, 3.3775985f0, 4.633604f0, 1.8632772f0]

    # two records of one cell (baseline 515, freq index 76, LL), of different weights, overlapping at sample 6 only
    a, b = t[498], t[509]
    @test (a.baseline, a.freq_index, a.pol_pair, a.seconds) == (b.baseline, b.freq_index, b.pol_pair, b.seconds) ==
          (515, 76, ('L', 'L'), 12480.2u"s")
    @test (a.weight, b.weight) == (0.922211766242981, 0.04562823474407196)
    @test a.uvw == b.uvw == SVector(-370098.26818113076, -486141.15743565466, 970480.2977520805)u"m"
    @test a.visibility[[1, 2, 58, 116]] == [0, 0, 0.0006978714f0 - 0.0022528651f0im, 0.0018072322f0 - 0.0019383442f0im]
    @test b.visibility[[1, 2, 58, 116]] ==
          [-0.0044951867f0 + 0.0025762224f0im, 0.00066067325f0 + 0.002449701f0im, 0, 0]
    @test findall(!iszero, a.visibility) == 6:116 && findall(!iszero, b.visibility) == 1:6
    @test (a.visibility[6], b.visibility[6]) == (0.003613297f0 + 0.0007092416f0im, -0.0031199404f0 - 0.0042790147f0im)
    ks = tuple.(t.seconds, t.baseline, t.freq_index, t.pol_pair)
    @test length(ks) - length(unique(ks)) == 24
    @test t.weight[[508, 528, 547, 566, 594, 604]] == [0.922211766242981, 0.04562823474407196, 0.04562823474407196,
                                                      0.04562823474407196, 0.922211766242981, 0.922211766242981]
    @test ks[508] == ks[528] && ks[547] == ks[594] && ks[566] == ks[604]

    @test unique(t.seconds) == [12480.2, 12480.6]u"s"
    @test [count(==(b), t.baseline) for b in (257, 258, 259, 514, 515, 771)] == [256, 232, 256, 232, 232, 256]
    @test sort(unique(t.freq_index)) == 67:98
    @test all(iszero, t.config_index) && all(iszero, t.source_index) && all(iszero, t.pulsar_bin)
    @test extrema(t.weight) == (0.04540948197245598, 1.0) && length(unique(t.weight)) == 16
    autos = t.baseline .÷ 256 .== t.baseline .% 256
    @test all(iszero, t.uvw[autos]) && !any(iszero, t.uvw[.!autos])
end

@testitem "DiFX SWIN: records and strictness (unit)" setup=[DifxFiles] begin
    using Unitful, StaticArrays, StructArrays, Accessors
    using DataManipulation: flatmap

    # records of 8, 4, 1, 0 samples (6 ÷ 4 and 2 ÷ 4 truncate, as in writedifx), and of byte counts overflowing Int
    freq(nchan, chans_to_avg) = VLBIFiles.DifxFreq(; freq=230000.0u"MHz", bw=64.0u"MHz", sideband='U', rx_name=nothing,
        nchan, chans_to_avg, oversample=1, decimation=1, phase_cal_tones=Int[])
    config(name, pulsar_config_file) = VLBIFiles.DifxConfig(; name, int_time=1.0u"s", subint=3200000u"ns",
        guard=2000u"ns", fringe_rotation_order=1, array_stride_length=0, xmac_stride_length=0, num_buffered_ffts=20,
        write_autocorrs=true, pulsar_config_file, phased_array_config_file=nothing, datastream_indices=Int[],
        baseline_indices=Int[])
    telescope(name) = VLBIFiles.DifxTelescope(; name, clock_ref_mjd=59000.0, clock_coeffs=[0.0])
    D = VLBIFiles.DifxInput(;
        common=(; calc_filename="job.calc", core_conf_filename="job.threads", execute_time=60.0u"s", start_mjd=59000,
            start_seconds=0.0u"s", active_datastreams=0, active_baselines=0, vis_buffer_length=40, output_format="SWIN",
            output_filename="job.difx"),
        configs=StructArray([config("a", nothing), config("b", "job.binconfig")]),
        rules=StructArray(VLBIFiles.DifxRule[]),
        freqs=StructArray([freq(8, 1), freq(64, 16), freq(6, 4), freq(8, 1), freq(8, 1), freq(2, 4),
                           freq(2^61 - 10, 1), freq(2^61 - 1, 1), freq(typemax(Int), 1)]),
        telescopes=StructArray(telescope.(["AA", "BB", "CC"])),
        data_buffer_factor=32, num_data_segments=8, datastreams=StructArray(VLBIFiles.DifxDatastream[]),
        baselines=StructArray(VLBIFiles.DifxBaseline[]), data_files=Vector{String}[], network=nothing)
    swin(bytes, input=D) = load_written(VLBIFiles.DifxSwin, "DIFX_59000_000000.s0000.b0000", bytes, input)
    records(rs) = flatmap(r -> swin_record(; r...), rs)

    nan32 = reinterpret(Float32, 0x7fc12345)   # quiet NaN with a payload
    snan32 = reinterpret(Float32, 0x7f812345)  # signalling NaN
    nan64 = reinterpret(Float64, 0x7ff8000000000123)
    # the integer fields of the records differ pairwise, so that reading one field for another cannot pass
    recs = [
        (; baseline=258, mjd=59000, seconds=3600.5, config=0, source=2, freq=0, pol="RL", bin=0, weight=0.75,
           uvw=(1.5e6, -2.25e6, 3.0e5),
           vis=ComplexF32[1 + 2im, complex(-0f0, 0f0), complex(nan32, -nan32), complex(snan32, Inf32),
                          complex(-Inf32, nextfloat(0f0)), complex(floatmax(Float32), -floatmin(Float32)), 0,
                          3.25f0 - 1.5f0im]),
        (; baseline=257, mjd=59000, seconds=86400.25, config=1, source=5, freq=1, pol="LL", bin=3, weight=nan64,
           uvw=(0.0, -0.0, 0.0), vis=ComplexF32[1, 2, 3, complex(0f0, -0f0)]),
        (; baseline=771, mjd=-1, seconds=-0.0, config=1, source=0, freq=2, pol="XY", bin=7, weight=-0.0,
           uvw=(nan64, -Inf, 1e-300), vis=ComplexF32[nan32]),
        (; baseline=515, mjd=typemax(Int32), seconds=1e300, config=0, source=typemax(Int32), freq=0, pol="HV", bin=0,
           weight=1.0, uvw=(1.0, 2.0, 3.0), vis=ComplexF32[i - im for i in 1:8]),
    ]
    @test length(swin_record(; recs[1]..., vis=ComplexF32[])) == 74
    bytes = records(recs)
    t = @inferred swin(bytes)

    # every field and sample, bit for bit
    @test length(t) == 4
    @test t.baseline == [258, 257, 771, 515] && t.mjd == [59000, 59000, -1, typemax(Int32)]
    @test all(t.seconds .=== [3600.5, 86400.25, -0.0, 1e300]u"s")
    @test t.config_index == [0, 1, 1, 0] && t.source_index == [2, 5, 0, typemax(Int32)] && t.freq_index == [0, 1, 2, 0]
    @test t.pol_pair == [('R', 'L'), ('L', 'L'), ('X', 'Y'), ('H', 'V')]
    @test t.pulsar_bin == [0, 3, 7, 0]
    @test all(t.weight .=== [0.75, nan64, -0.0, 1.0])
    @test all(t.uvw .=== [SVector(r.uvw)u"m" for r in recs])
    @test length.(t.visibility) == [8, 4, 1, 8]
    @test all(Tuple.(t.visibility) .=== [Tuple(r.vis) for r in recs])

    # element types, and type-stable access
    @test eltype(t) == @NamedTuple{baseline::Int32, mjd::Int32, seconds::typeof(1.0u"s"), config_index::Int32,
        source_index::Int32, freq_index::Int32, pol_pair::Tuple{Char,Char}, pulsar_bin::Int32, weight::Float64,
        uvw::SVector{3,typeof(1.0u"m")}, visibility::eltype(t.visibility)}
    @test eltype(eltype(t.visibility)) == ComplexF32
    @test (@inferred t[2]).freq_index == 1
    @test (@inferred t.visibility[4])[2] == 2 - im
    @test (@inferred t.visibility[4][8]) == 8 - im
    @test_throws BoundsError t.visibility[5]
    @test_throws BoundsError t.visibility[3][2]

    # equal-length records, records without samples, and an empty file
    t1 = swin(records(recs[[1, 4, 1]]))
    @test length.(t1.visibility) == [8, 8, 8]
    @test all(Tuple.(t1.visibility) .=== [Tuple(r.vis) for r in recs[[1, 4, 1]]])
    @test (@inferred t1.visibility[2][3]) == 3 - im
    empty5 = (; recs[1]..., freq=5, vis=ComplexF32[])
    t0 = swin(records([empty5, recs[2], empty5]))
    @test length.(t0.visibility) == [0, 4, 0] && t0.freq_index == [5, 1, 5]
    @test all(Tuple.(t0.visibility) .=== [(), Tuple(recs[2].vis), ()])
    @test length(swin(UInt8[])) == 0

    rec1 = swin_record(; recs[1]...)
    # the DiFX 1 text header, as the commented-out part of writeDiFXHeader prints it
    legacy = """
        BASELINE NUM:       258
        MJD:                59000
        SECONDS:            3600.500000000
        CONFIG INDEX:       0
        SOURCE INDEX:       0
        FREQ INDEX:         0
        POLARISATION PAIR:  RL
        PULSAR BIN:         0
        FLAGGED:            0
        DATA WEIGHT:        0.750000000
        U (METRES):         1500000.000000000
        V (METRES):         -2250000.000000000
        W (METRES):         300000.000000000
        """
    # the full message once per kind, then its location and values
    at2 = "DIFX_59000_000000.s0000.b0000: record 2 at byte offset 138:"
    @testset for (bytes, msg) in [
        # truncated and over-long files
        bytes[1:end-1] => "DIFX_59000_000000.s0000.b0000: record 4 at byte offset 326: the file ends 63 bytes into " *
                          "the samples: freq index 0 has 8 samples of 8 bytes per record",
        bytes[1:end-64] => "record 4 at byte offset 326: the file ends 0 bytes into the samples",
        bytes[1:end-65] => "record 4 at byte offset 326: the file ends 73 bytes into the 74-byte header",
        bytes[1:1] => "DIFX_59000_000000.s0000.b0000: record 1 at byte offset 0: the file ends 1 bytes into the 74",
        [bytes; 0x00] => "record 5 at byte offset 464: the file ends 1 bytes into the 74-byte",
        [bytes; zeros(UInt8, 100)] => "record 5 at byte offset 464: sync word 0x00000000, expected 0xff00ff00",
        [bytes; rec1[1:80]] => "record 5 at byte offset 464: the file ends 6 bytes into the samples",
        [bytes; rec1[1:75]] => "record 5 at byte offset 464: the file ends 1 bytes into the samples",
        # sample counts whose byte counts overflow Int: compared with the bytes left, never read past them
        [rec1; swin_record(; recs[1]..., freq=6, vis=ComplexF32[])] =>
            "$at2 the file ends 0 bytes into the samples: freq index 6 has 2305843009213693942 samples",
        [rec1; swin_record(; recs[1]..., freq=6); zeros(UInt8, 100)] =>
            "$at2 the file ends 164 bytes into the samples: freq index 6 has 2305843009213693942 samples",
        [rec1; swin_record(; recs[1]..., freq=7); rec1] =>
            "$at2 the file ends 202 bytes into the samples: freq index 7 has 2305843009213693951 samples",
        [rec1; swin_record(; recs[1]..., freq=8); rec1] =>
            "$at2 the file ends 202 bytes into the samples: freq index 8 has 9223372036854775807 samples",
        # the DiFX 1 text header
        Vector{UInt8}(legacy) => "DIFX_59000_000000.s0000.b0000: record 1 at byte offset 0: sync word 0x45534142",
        [rec1; Vector{UInt8}(legacy)] => "$at2 sync word 0x45534142",
    ]
        @test_throws msg swin(bytes)
    end
    # a second record with header fields overridden
    @testset for (fields, msg) in [
        (; order=hton) => "$at2 sync word 0x00ff00ff",
        (; sync=0xff00ff01) => "$at2 sync word 0xff00ff01",
        (; version=0) => "$at2 binary header version 0, expected 1",
        (; version=2) => "$at2 binary header version 2,",
        (; freq=9) => "$at2 freq index 9 is outside the 0-based range of 9 FREQ TABLE entries",
        (; freq=-1) => "$at2 freq index -1 is outside",
        (; config=2) => "$at2 config index 2 is outside the 0-based range of 2 configurations",
        (; config=-1) => "$at2 config index -1 is outside",
        (; pol="RQ") => "$at2 polarization pair bytes 0x52, 0x51 are not two of `RLXYHV`",
        (; pol="\0L") => "$at2 polarization pair bytes 0x00, 0x4c are not",
        (; source=-1) => "$at2 source index -1 is negative",
        (; source=typemin(Int32)) => "$at2 source index -2147483648 is negative",
        (; config=0, bin=1) => "$at2 pulsar bin 1, expected 0: configuration 0 has no pulsar config file",
        (; config=0, bin=-1) => "$at2 pulsar bin -1, expected 0: configuration 0",
        (; config=1, bin=-1) => "$at2 pulsar bin -1 is negative",
    ]
        @test_throws msg swin([rec1; swin_record(; recs[1]..., fields...)])
    end
    # baselines not of two TELESCOPE TABLE entries
    @testset for baseline in [0, 9999, 1, 256, 260, 1025, -1]
        @test_throws "$at2 baseline $baseline is not 256(a+1) + (b+1) for 0-based indices a, b of the 3 TELESCOPE " *
                     "TABLE entries" swin([rec1; swin_record(; recs[1]..., baseline)])
    end

    # FREQ TABLE entries without a record length
    @testset for (f, msg) in [freq(8, 0) => "FREQ TABLE entry 3 of the .input has NUM CHANNELS 8 and CHANS TO AVG 0: " *
                                            "no record length",
                              freq(-8, 1) => "FREQ TABLE entry 3 of the .input has NUM CHANNELS -8 and CHANS TO AVG 1"]
        @test_throws msg swin(rec1, @set D.freqs[4] = f)
    end
end

@testitem "DiFX: prefetch! (unit)" setup=[PageCache] skip=!Sys.islinux() begin
    using VLBIFiles: Mmap
    using StructArrays
    using DataManipulation: flatmap
    P = Mmap.PAGESIZE
    function evicted(nbytes)
        path, io = mktemp()
        write(io, rand(UInt8, nbytes)); close(io)
        data = Mmap.mmap(path, Vector{UInt8})
        evict!(data, path)
        data
    end

    # SWIN records: the bytes between consecutive `bounds`
    bounds = cumsum([0, 3P + 100, 74, 2P + 7, 80, 4P + 3, 3P, P + 1, 2P])
    data = evicted(last(bounds))
    col = VLBIFiles.DifxVisColumn(data, bounds)
    pages(r) = bounds[r] ÷ P + 1 : cld(bounds[r+1], P)
    # runs 5:5, 1:2 and 7:7, through a StructArray with an in-memory component
    @test VLBIFiles.prefetch!(StructArray((; i=1:8, visibility=col)), [5, 1, 2, 7]) === nothing
    want = sort!(unique!(flatmap(pages, [1, 2, 5, 7])))
    @test timedwait(() -> all(resident(data)[want]), 10) === :ok
    @test findall(resident(data)) == want
    @test_throws BoundsError VLBIFiles.prefetch!(col, [9])
    @test_throws BoundsError VLBIFiles.prefetch!(col, [0])

    # job rows of 1.5-page records, 0-based, even ones page-aligned: row 1 has 4 | 0, 1, row 2 has 2 | 3, row 3 has 6
    counts = [1, 2, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0]
    data = evicted(7 * 3P ÷ 2)
    cells = VLBIFiles.DifxCells(data, 3P ÷ 2, 1, 1, cumsum([1; counts]), [4, 0, 1, 2, 3, 6])
    @test VLBIFiles.prefetch!(cells, [3, 1]) === nothing
    want = [1, 2, 3, 7, 8, 10, 11]
    @test timedwait(() -> all(resident(data)[want]), 10) === :ok
    @test findall(resident(data)) == want
    @test_throws BoundsError VLBIFiles.prefetch!(cells, [4])
end

@testitem "DiFX job, DiFX 2.6.2 (e21f19-1-b4_1014)" tags=[:external_data] setup=[TestData] begin
    using Unitful, StaticArrays, AxisKeys, Dates, SkyCoords
    using VLBIFiles: frequencies
    # expected values from the .input and .calc text, SWIN record numbers from Python `struct`, not from the reader
    path = testdata("difx/e21f19-1-b4_1014.input")
    @test VLBIFiles.guess_type(path) == VLBIFiles.DifxJob
    @test VLBIFiles.load(path) isa VLBIFiles.DifxJob
    job = @inferred VLBIFiles.load(VLBIFiles.DifxJob, path)

    # FREQ TABLE entries 35…66: 58 MHz, 3712 channels averaged 32 at a time
    fws = job.freq_windows
    @test length(fws) == 32 && job.out_freqs == 35:66
    @test map(fw -> fw.freq, fws[[1, 2, 32]]) == [348662.796875, 348721.390625, 350479.203125]u"MHz"
    @test all(fw -> fw.width == 58u"MHz" && fw.nchan == 116 && fw.sideband == 1, fws)
    @test frequencies(fws[1])[[1, 2, 116]] ≈ [348663.0390625, 348663.5390625, 348720.5390625]u"MHz" rtol=1e-15
    @test frequencies(fws[32])[1] ≈ 350479.4453125u"MHz" rtol=1e-15

    arr = only(job.ant_arrays)
    @test collect(keys(arr.antennas)) == [1, 2]
    aa, pv = arr.antennas[1], arr.antennas[2]
    @test (aa.name, aa.poltypes, aa.mount_type) == (:AA, (:X, :Y), VLBIFiles.VLBIData.AntennaMountType.AltAzimuth)
    @test (pv.name, pv.poltypes, pv.mount_type) == (:PV, (:R, :L), VLBIFiles.VLBIData.AntennaMountType.AltAzimuth)
    @test aa.xyz == [2225061.2846, -5440061.73794, -2481681.15054]
    @test pv.xyz == [5088967.74544, -301681.18586, 3825012.20561]
    @test all(isnan, aa.feed_offsets) && all(isnan, arr.array_xyz) && isnan(arr.freq) && arr.name == ""

    srcs = @inferred VLBIFiles.sources(job)
    @test collect(keys(srcs)) == [0]
    @test srcs[0].name == Symbol("J1512-0905") && srcs[0].coords == ICRSCoords(3.9830255526277658, -0.1588241368270801)

    wt = @inferred uvtable_wide(job)
    @test length(wt) == 6
    @test wt.baseline == Baseline.([(:AA, :AA), (:AA, :PV), (:PV, :PV), (:AA, :AA), (:AA, :PV), (:PV, :PV)])
    @test wt.datetime == repeat([DateTime(2021, 4, 19, 3, 28, 0, 200), DateTime(2021, 4, 19, 3, 28, 0, 600)], inner=3)
    @test wt.uvw[2] == -SVector(5888990.257731577, 6186720.365735453, -1191100.0992704253)u"m"
    @test wt.uvw[5] == -SVector(5888984.748484522, 6186693.015737887, -1191269.4022103674)u"m"
    @test all(iszero, wt.uvw[[1, 3, 4, 6]])
    @test all(==(Symbol("J1512-0905")), wt.source) && all(iszero, wt.source_id)
    @test all(==(0.4f0u"s"), wt.int_time)

    nch = 116
    chans(band) = (band - 1) * nch .+ (1:nch)
    # X/Y at AA, R/L at PV: the circular nominal labels of the slot pairs
    @test axiskeys(wt.visibility[1], :stokes) == axiskeys(wt.weight[1], :stokes) == [:RR, :LL, :RL, :LR]
    @test axiskeys(wt.visibility[1], :freq) == axiskeys(wt.weight[1], :freq) == frequencies(fws)
    @test size(wt.visibility[1]) == size(wt.weight[1]) == (4, 32 * nch)
    # cells with records, per row: the slot pairs of all 32 bands, except band 32 (FREQ TABLE entry 66) at PV
    @test [count(>(0), wt.weight[r][:, 1:nch:end]) for r in 1:6] == [128, 124, 124, 128, 124, 124]
    @test all(r -> all(iszero, wt.weight[r][:, chans(32)]) && all(iszero, wt.visibility[r][:, chans(32)]), (2, 3, 5, 6))

    # cells as the sum of their SWIN records: (row, band, slot pair), record numbers, weight
    t = VLBIFiles.load(VLBIFiles.DifxSwin, job.swin_path, job.input)
    @testset for ((r, b, s), recnos, w) in [
        # AA X, Y × PV R, L of FREQ TABLE entry 35: slot pairs (1,1), (2,2), (1,2), (2,1)
        ((2, 1, 1), [160], 0.9632f0), ((2, 1, 2), [191], 0.9632f0), ((2, 1, 3), [129], 0.9632f0),
        ((2, 1, 4), [222], 0.9632f0),
        # autocorrelations: PV RR and RL of entry 65, AA XY of entry 50
        ((6, 31, 1), [752], 1f0), ((6, 31, 3), [721], 1f0), ((1, 16, 3), [48], 0.9632f0),
    ]
        @test wt.visibility[r][s, chans(b)] == sum(t.visibility[recnos])
        @test all(==(w), wt.weight[r][s, chans(b)])
    end

    # per channel, the 2×2 matrix of receptor slots: [XR XL; YR YL] on AA–PV
    C = coherencymatrices(wt.visibility)
    @test (@inferred C[2])[1] == [t.visibility[160][1] t.visibility[129][1]; t.visibility[222][1] t.visibility[191][1]]
    @test (@inferred C[2][1]) isa SMatrix{2,2,ComplexF32}
    W = coherencymatrices(wt.weight)
    @test W[2][1] == fill(0.9632f0, 2, 2) && W[2][chans(32)[1]] == zeros(2, 2)
    @test (@inferred wt.visibility[2])[3, 1] === (@inferred wt.visibility[2][3, 1]) === t.visibility[129][1]
    @test (@inferred wt.weight[2])[3, 1] === (@inferred wt.weight[2][3, 1]) === 0.9632f0

    # samples are read from the file on access: a sample changed after the load is seen; in a copy of the test data
    dir = cp(testdata("difx"), joinpath(mktempdir(), "difx"))
    wt2 = uvtable_wide(VLBIFiles.load(joinpath(dir, "e21f19-1-b4_1014.input")))
    # records are 74 + 116·8 = 1002 bytes; record 129 is AA X × PV L of band 1 in the first integration
    open(joinpath(dir, "e21f19-1-b4_1014.difx/DIFX_59323_012480.s0000.b0000"), "r+") do io
        seek(io, 128 * 1002 + 74)
        write(io, htol(1.5f0), htol(-2.5f0))
    end
    @test wt2.visibility[2][3, 1] == 1.5f0 - 2.5f0im
    @test wt2.visibility[2][3, 2] == wt.visibility[2][3, 2]
end

@testitem "DiFX job: prefetch! (b4_1014)" tags=[:external_data] setup=[TestData, PageCache] skip=!Sys.islinux() begin
    using VLBIFiles: Mmap
    # a copy, so that the file evicted is in the temporary directory
    dir = cp(testdata("difx"), joinpath(mktempdir(), "difx"))
    wt = uvtable_wide(VLBIFiles.load(joinpath(dir, "e21f19-1-b4_1014.input")))
    data = parent(wt.visibility).data
    evict!(data, joinpath(dir, "e21f19-1-b4_1014.difx/DIFX_59323_012480.s0000.b0000"))
    # in memory: nothing to read
    @test VLBIFiles.prefetch!(wt.weight, [1, 2]) === nothing
    @test !any(resident(data))
    # through a view of the coherency matrices; row 2 holds the 1002-byte records 129…252
    @test VLBIFiles.prefetch!(view(coherencymatrices(wt.visibility), [1, 2, 4]), [2]) === nothing
    want = fld(128 * 1002, Mmap.PAGESIZE) + 1 : cld(252 * 1002, Mmap.PAGESIZE)
    @test timedwait(() -> all(resident(data)[want]), 10) === :ok
    @test findall(resident(data)) == want
    @test_throws BoundsError VLBIFiles.prefetch!(wt.visibility, [7])
end

@testitem "DiFX job, DiFX 2.7.1 (e21f19-1-b2_1014)" tags=[:external_data] setup=[TestData] begin
    using Unitful, StaticArrays, AxisKeys, Dates
    using VLBIFiles: frequencies
    # expected values from the .input and .calc text, SWIN record numbers from Python `struct`, not from the reader
    job = @inferred VLBIFiles.load(VLBIFiles.DifxJob, testdata("difx/e21f19-1-b2_1014.input"))

    # the TARGET FREQ values of the BASELINE TABLE: FREQ TABLE entries 67…98, 58 MHz, 3712 channels averaged 32
    fws = job.freq_windows
    @test length(fws) == 32 && job.out_freqs == 67:98
    @test map(fw -> fw.freq, fws[[1, 10, 32]]) == [338420.609375, 337893.265625, 336604.203125]u"MHz"
    @test all(fw -> fw.width == 58u"MHz" && fw.nchan == 116 && fw.sideband == 1 && fw.crpix == 0.515625, fws)

    ants = only(job.ant_arrays).antennas
    @test [a.name for a in ants] == [:AA, :NN, :PV] && [a.poltypes for a in ants] == [(:X, :Y), (:R, :L), (:R, :L)]
    @test ants[2].xyz == [4523993.3697, 467949.1227, 4460328.5248]

    wt = @inferred uvtable_wide(job)
    bls = Baseline.([(:AA, :AA), (:AA, :NN), (:AA, :PV), (:NN, :NN), (:NN, :PV), (:PV, :PV)])
    @test wt.baseline == [bls; bls]
    @test wt.datetime == repeat([DateTime(2021, 4, 19, 3, 28, 0, 200), DateTime(2021, 4, 19, 3, 28, 0, 600)], inner=6)
    @test wt.uvw[[2, 3, 5]] == [-SVector(6259088.525912709, 6672861.523171106, -2161580.3970225058)u"m",
                                -SVector(5888990.257731577, 6186720.365735453, -1191100.0992704253)u"m",
                                -SVector(-370098.26818113076, -486141.15743565466, 970480.2977520805)u"m"]
    @test wt.uvw[11] == -SVector(-370072.5864828937, -486139.47872141097, 970490.933033416)u"m"

    nch = 116
    chans(band) = (band - 1) * nch .+ (1:nch)
    # NN has no record of bands 29…32 (FREQ TABLE entries 95…98)
    @test [count(>(0), wt.weight[r][:, 1:nch:end]) for r in 1:12] == repeat([128, 112, 128, 112, 112, 128], 2)
    nn_missing = chans(29)[1]:chans(32)[end]
    @test all(r -> all(iszero, wt.weight[r][:, nn_missing]) && all(iszero, wt.visibility[r][:, nn_missing]),
              (2, 4, 5, 8, 10, 11))

    # cells as the sum of their SWIN records: (row, band, slot pair), record numbers, weight (the records' sum)
    t = VLBIFiles.load(VLBIFiles.DifxSwin, job.swin_path, job.input)
    @testset for ((r, b, s), recnos, w) in [
        # FREQ TABLE entry 76, two records each: NN L × PV L, NN R × PV R, NN R × L, AA Y × NN R
        ((5, 10, 2), [498, 509], 0.96784f0), ((11, 10, 1), [1298, 1336], 1f0), ((4, 10, 3), [431, 478], 0.976f0),
        ((2, 10, 4), [216, 244], 0.9632f0),
        # one record each: AA Y × PV L and AA X × NN R of entry 70
        ((3, 4, 2), [312], 0.9632f0), ((2, 4, 1), [180], 0.9632f0),
    ]
        @test wt.visibility[r][s, chans(b)] == sum(t.visibility[recnos])
        @test all(==(w), wt.weight[r][s, chans(b)])
    end
    # records 498 and 509 overlap at sample 6 only: their Float32 sum
    @test wt.visibility[5][2, chans(10)[6]] == 0.0004933565f0 - 0.003569773f0im
end

@testitem "DiFX job: structure and strictness (unit)" setup=[DifxFiles] begin
    using Unitful, StaticArrays, AxisKeys, Dates, SkyCoords, Accessors
    using VLBIFiles: frequencies

    U0, U1 = (1.5e6, -2.25e6, 3.0e5), (1.25e6, -2.5e6, 3.5e5)
    rec(; baseline, mjd=59000, seconds=3600.25, freq, pol, weight, uvw=U0, vis, source=1) =
        swin_record(; baseline, mjd, seconds, config=0, source, freq, pol, bin=0, weight, uvw, vis)
    auto(; kw...) = rec(; uvw=(0.0, 0.0, 0.0), kw...)
    xr(vis; kw...) = rec(; baseline=258, freq=0, pol="XR", weight=1.0, vis, kw...)
    recs = [
        rec(baseline=258, freq=0, pol="XR", weight=0.5, vis=ComplexF32[1, 2, 3, 4]),
        rec(baseline=258, freq=0, pol="YL", weight=0.75, vis=ComplexF32[5im, 6im, 7im, 8im]),
        # one cell in two records, whose samples meet at sample 3, where both hold a partial sum
        rec(baseline=258, freq=1, pol="XL", weight=0.25, vis=ComplexF32[1 + im, -1, 0.5, 0]),
        auto(baseline=257, freq=0, pol="XY", weight=1.0, vis=ComplexF32[9, 9, 9, 9 - im]),
        rec(baseline=258, freq=1, pol="XL", weight=0.125, vis=ComplexF32[0, 0, 1.5, 2 - 2im]),
        auto(baseline=514, freq=1, pol="LR", weight=1.0, vis=ComplexF32[1, 2, 3, 4] .* im),
        rec(baseline=258, seconds=3600.75, freq=0, pol="YR", weight=0.5, uvw=U1, vis=ComplexF32[-1, -2, -3, -4]),
    ]
    load_job(records; kw...) = VLBIFiles.load(VLBIFiles.DifxJob, difx_job(records; kw...))

    path = difx_job(recs)
    @test VLBIFiles.guess_type(path) == VLBIFiles.DifxJob
    @test VLBIFiles.load(path) isa VLBIFiles.DifxJob
    j = @inferred VLBIFiles.load(VLBIFiles.DifxJob, path)

    # DiFX 2.6: the entries of the bands correlated, 0 and 1; centres f + (2k + 1/2)·8 MHz
    @test j.out_freqs == [0, 1]
    @test frequencies(j.freq_windows) ≈
          [230004, 230020, 230036, 230052, 230068, 230084, 230100, 230116]u"MHz" rtol=1e-15
    @test [(fw.ix, fw.nchan, fw.crpix, fw.width) for fw in j.freq_windows] ==
          [(1, 4, 0.75, 64u"MHz"), (2, 4, 0.75, 64u"MHz")]
    ants = only(j.ant_arrays).antennas
    @test collect(keys(ants)) == [1, 2]
    @test [(a.name, a.poltypes, a.mount_type) for a in ants] ==
          [(:AA, (:X, :Y), VLBIFiles.VLBIData.AntennaMountType.AltAzimuth),
           (:BB, (:R, :L), VLBIFiles.VLBIData.AntennaMountType.Equatorial)]
    @test ants[1].xyz == [1000000.25, -2000000.5, 3000000.75] && ants[2].xyz == [-4e6, 5e6, -6e6]
    srcs = @inferred VLBIFiles.sources(j)
    @test collect(keys(srcs)) == [0, 1] && [s.name for s in srcs] == [:SRC1, :SRC2]
    @test srcs[1].coords == ICRSCoords(1.25, 0.25)

    wt = @inferred uvtable_wide(j)
    @test wt.baseline == Baseline.([(:AA, :BB), (:AA, :AA), (:BB, :BB), (:AA, :BB)])
    @test wt.datetime == DateTime(2020, 5, 31, 1, 0, 0) .+ Millisecond.([250, 250, 250, 750])
    @test wt.uvw == [-SVector(U0)u"m", zero(SVector(U0))u"m", zero(SVector(U0))u"m", -SVector(U1)u"m"]
    @test wt.source == fill(:SRC2, 4) && wt.source_id == fill(1, 4) && wt.int_time == fill(0.5u"s", 4)
    @test axiskeys(wt.visibility[1], :freq) == frequencies(j.freq_windows)
    @test axiskeys(wt.visibility[1], :stokes) == axiskeys(wt.weight[1], :stokes) == [:RR, :LL, :RL, :LR]
    # slot pairs: [:RR, :LL, :RL, :LR] are (1,1), (2,2), (1,2), (2,1); X and R are slot 1 at AA and BB
    @test wt.visibility[1] == ComplexF32[1 2 3 4 0 0 0 0; 5im 6im 7im 8im 0 0 0 0; 0 0 0 0 1+im -1 2 2-2im; zeros(1, 8)]
    @test wt.weight[1] == Float32[fill(0.5, 1, 4) zeros(1, 4); fill(0.75, 1, 4) zeros(1, 4)
                                  zeros(1, 4) fill(0.375, 1, 4); zeros(1, 8)]
    @test wt.visibility[2] == ComplexF32[zeros(2, 8); 9 9 9 9-im 0 0 0 0; zeros(1, 8)]
    @test wt.weight[2] == [zeros(2, 8); ones(1, 4) zeros(1, 4); zeros(1, 8)]
    @test wt.visibility[3] == ComplexF32[zeros(3, 8); 0 0 0 0 im 2im 3im 4im]
    @test wt.weight[3] == [zeros(3, 8); zeros(1, 4) ones(1, 4)]
    @test wt.visibility[4] == ComplexF32[zeros(3, 8); -1 -2 -3 -4 0 0 0 0]
    @test wt.weight[4] == [zeros(3, 8); fill(0.5, 1, 4) zeros(1, 4)]
    @test coherencymatrices(wt.visibility)[1][5] == ComplexF32[0 1+im; 0 0]

    # integration centres: rounded to the millisecond, on the record's MJD, also past its midnight; rows differ by MJD
    wtt = uvtable_wide(load_job([xr(ComplexF32[1, 2, 3, 4]; seconds=3600.2499999),
                                 xr(ComplexF32[5, 6, 7, 8]; mjd=59001, seconds=3600.2499999),
                                 xr(ComplexF32[9, 9, 9, 9]; seconds=86400 + 3600.75)]))
    @test wtt.datetime ==
          [DateTime(2020, 5, 31, 1, 0, 0, 250), DateTime(2020, 6, 1, 1, 0, 0, 250), DateTime(2020, 6, 1, 1, 0, 0, 750)]
    @test [m[1, 1:4] for m in wtt.visibility] ==
          [ComplexF32[1, 2, 3, 4], ComplexF32[5, 6, 7, 8], ComplexF32[9, 9, 9, 9]]
    # weights summed exactly and rounded once: 3 + 3·2⁻²⁴ is 3 + 2⁻²² in Float32, each 1 + 2⁻²⁴ is 1
    w3 = uvtable_wide(load_job(fill(xr(ComplexF32[1, 2, 3, 4]; weight=1 + 2.0^-24), 3)))
    @test only(w3).weight[1, 1] === 3f0 + 2f0^-22
    # rows of two sources
    ws = uvtable_wide(load_job([xr(ComplexF32[1, 2, 3, 4]; source=0), xr(ComplexF32[5, 6, 7, 8]; seconds=3600.75)]))
    @test ws.source == [:SRC1, :SRC2] && ws.source_id == [0, 1]

    # DiFX 2.7: the TARGET FREQ entries, 1 and 2, in FREQ TABLE order; entry 2 averages 4 channels of 4 MHz
    recs12 = [xr(ComplexF32[1, 2, 3, 4]; freq=2), xr(ComplexF32[5, 6, 7, 8]; freq=1)]
    input27 = difx_input(target=[2, 1])
    j27 = load_job(recs12; input=input27)
    @test j27.out_freqs == [1, 2]
    @test frequencies(j27.freq_windows) ≈
          [230068, 230084, 230100, 230116, 229942, 229958, 229974, 229990]u"MHz" rtol=1e-15
    @test j27.freq_windows[2].crpix == 0.625
    @test only(uvtable_wide(j27)).visibility[1, :] == ComplexF32[5, 6, 7, 8, 1, 2, 3, 4]
    # DiFX 2.6 takes the entry of datastream A's band: here BB records entry 2 where AA records entry 0
    @test load_job(recs; input=difx_input(datastreams=(@set DATASTREAMS[2].recorded = [2, 1]))).out_freqs == [0, 1]
    # a zoom band: AA zooms to entry 2, the A band of baseline frequency 0's first product
    jz = load_job(recs12; input=difx_input(datastreams=(@set DATASTREAMS[1].zoom = [2]), bands=[(4, 0), (2, 2)]))
    @test jz.out_freqs == [1, 2]
    @test only(uvtable_wide(jz)).visibility[1, :] == ComplexF32[5, 6, 7, 8, 1, 2, 3, 4]

    # all telescopes with the same receptors: the stokes axis takes their letters
    wxy = only(uvtable_wide(load_job([rec(baseline=258, freq=0, pol="XY", weight=0.5, vis=ComplexF32[1, 2, 3, 4]),
                                      rec(baseline=258, freq=1, pol="YX", weight=0.25, vis=ComplexF32[5, 6, 7, 8]),
                                      rec(baseline=258, freq=0, pol="YY", weight=1.0, vis=ComplexF32[9, 9, 9, 9])];
                                     input=difx_input(datastreams=(@set DATASTREAMS[2].pols = "XY")))))
    @test axiskeys(wxy.visibility, :stokes) == [:XX, :YY, :XY, :YX]
    @test wxy.visibility == ComplexF32[zeros(1, 8); 9 9 9 9 0 0 0 0; 1 2 3 4 0 0 0 0; 0 0 0 0 5 6 7 8]
    @test wxy.weight ==
          Float32[zeros(1, 8); ones(1, 4) zeros(1, 4); fill(0.5, 1, 4) zeros(1, 4); zeros(1, 4) fill(0.25, 1, 4)]

    # the row-order warnings FITS files get: rows in the order of their first record
    @test_logs (:warn, "visibility rows are not time-sorted") uvtable_wide(load_job(recs[[7, 1]]))
    @test_logs (:warn, "some physical baselines appear in both orientations") uvtable_wide(load_job(
        [recs[1], rec(baseline=513, freq=0, pol="RX", weight=0.5, vis=ComplexF32[1, 2, 3, 4])]))

    # what the reader cannot represent, or files that do not fit the job: the full message once per kind
    receptors(datastreams) = difx_job(recs; input=difx_input(; datastreams))
    @testset for (path, msg) in [
        # the job's files
        replace(difx_job(recs), ".input" => ".calc") => "a DiFX job is loaded from its `.input` file",
        difx_job(recs; calc=nothing) => r"opening file .*/job\.calc.*: No such file or directory",
        difx_job(recs; difx_files=nothing) => r"readdir\(.*/job\.difx.*\): no such file or directory",
        difx_job(recs; difx_files=String[]) => "job.difx: holds the DIFX files (none); only a single one, of phase " *
                                               "centre 0 and pulsar bin 0 (`.s0000.b0000`), is supported",
        difx_job(recs; difx_files=["DIFX_59000_003600.s0000.b0000", "DIFX_59000_003600.s0001.b0000"]) =>
            "holds the DIFX files DIFX_59000_003600.s0000.b0000, DIFX_59000_003600.s0001.b0000;",
        difx_job(recs; difx_files=["DIFX_59000_003600.s0000.b0001"]) =>
            "holds the DIFX files DIFX_59000_003600.s0000.b0001;",
        # the configuration
        difx_job(recs; input=difx_input(nconfig=2)) =>
            "job.input: 2 configurations; only a job with a single configuration is supported",
        difx_job(recs; input=difx_input(pulsar=true)) =>
            "job.input: configuration cfg1 has pulsar binning, which is not supported",
        # the output bands
        difx_job(recs; input=difx_input(freqs=(@set FREQS[2].sideband = 'L'))) =>
            "job.input: output band FREQ TABLE entry 1 is lower sideband, which is not supported",
        difx_job(recs; input=difx_input(freqs=(@set FREQS[2].nchan = 9))) =>
            "job.input: output band FREQ TABLE entry 1 has NUM CHANNELS 9, not a multiple of CHANS TO AVG 2",
        difx_job(recs; input=difx_input(freqs=(@set FREQS[2].nchan = 16))) =>
            "job.input: output bands 0, 1 differ in record samples (4, 8) or bandwidth (64.0 MHz, 64.0 MHz)",
        difx_job(recs; input=difx_input(freqs=(@set FREQS[2].bw = 32))) =>
            "job.input: output bands 0, 1 differ in record samples (4, 4) or bandwidth (64.0 MHz, 32.0 MHz)",
        # the telescopes; mounts without a counterpart in the package's enum, too
        (difx_job(recs; calc=difx_calc(telescopes=(@set TELESCOPES[2].mount = m))) =>
            Regex("/job\\.calc: telescope BB has mount $m, not one of AZEL, EQUA, SPACE, XYEW, NASR, NASL\$")
         for m in ("ALTZ", "XYNS", "OTHER"))...,
        difx_job(recs; calc=difx_calc(telescopes=(@set TELESCOPES[2].name = "CC"))) =>
            ["job.calc: telescope names [\"AA\", \"CC\"] differ from those of the TELESCOPE TABLE of ",
             "/job.input, [\"AA\", \"BB\"]"],
        receptors(@set DATASTREAMS[2].pols = "RLX") => "job.input: the datastream bands of telescope BB have " *
                                                       "polarizations L, R, X, not one receptor pair R, L or X, Y",
        receptors(@set DATASTREAMS[2].pols = "RR") => "job.input: the datastream bands of telescope BB have " *
                                                      "polarizations R,",
        receptors(@set DATASTREAMS[2].pols = "HH") => "job.input: the datastream bands of telescope BB have " *
                                                      "polarizations H,",
        receptors(DATASTREAMS[[2, 2]]) => "job.input: the datastream bands of telescope AA have polarizations (none),",
    ]
        @test_throws msg VLBIFiles.load(VLBIFiles.DifxJob, path)
    end
    @testset for (records, msg) in [
        [recs[1], rec(baseline=258, freq=0, pol="YL", weight=0.5, uvw=U1, vis=ComplexF32[1, 2, 3, 4])] =>
            "DIFX_59000_003600.s0000.b0000: records [1, 2] of one integration and baseline differ in uvw or source " *
            "index",
        [recs[1], rec(baseline=258, freq=0, pol="YL", weight=0.5, source=0, vis=ComplexF32[1, 2, 3, 4])] =>
            "DIFX_59000_003600.s0000.b0000: records [1, 2] of one integration and baseline differ",
        [recs[1], rec(baseline=258, freq=0, pol="YL", weight=0.5, source=2, vis=ComplexF32[1, 2, 3, 4])] =>
            "DIFX_59000_003600.s0000.b0000: a source index is outside the 0-based range of the 2 sources of the .calc",
        [recs[1], rec(baseline=258, freq=2, pol="YL", weight=0.5, vis=ComplexF32[1, 2, 3, 4])] =>
            "DIFX_59000_003600.s0000.b0000: record 2 has freq index 2, not an output band of the configuration (0, 1)",
        [recs[1], rec(baseline=258, freq=0, pol="RL", weight=0.5, vis=ComplexF32[1, 2, 3, 4])] =>
            "DIFX_59000_003600.s0000.b0000: record 2 has polarization R, not a receptor of telescope AA, which has " *
            "X, Y",
        [recs[1], auto(baseline=514, freq=0, pol="RX", weight=0.5, vis=ComplexF32[1, 2, 3, 4])] =>
            "DIFX_59000_003600.s0000.b0000: record 2 has polarization X, not a receptor of telescope BB",
    ]
        @test_throws msg uvtable_wide(load_job(records))
    end
    @test_throws "record 1 has freq index 0, not an output band of the configuration (1, 2)" uvtable_wide(
        load_job(recs; input=input27))
end

@testitem "_" begin
    import Aqua
    Aqua.test_all(VLBIFiles; ambiguities=false, piracies=false)

    import CompatHelperLocal as CHL
    CHL.@check()
end
