@testitem "UVFITS lazy random-groups reader vs eager" tags=[:external_data] setup=[TestData] begin
    using VLBIFiles: FITSIO

    fixtures = [
        "0332-391.uvfits",
        "SR1_3C279_2017_101_hi_hops_netcal_StokesI.uvfits",
        "hops_3600_OJ287_LO+HI.medcal_dcal_full.uvfits",
        "datafile_01-01_230GHz.uvfits",
        "mwa_1061316296.uvfits",
        "paper_zen.uvfits",
    ]

    for fname in fixtures
        path = testdata("pkg-data", fname)
        @testset "$fname" begin
            # eager reader
            eager = FITSIO.FITS(path) do f
                read(VLBIFiles.GroupedHDU(f.fitsfile, 1))
            end

            # lazy reader
            lazy = FITSIO.FITS(path) do f
                VLBIFiles.lazycolumntable(VLBIFiles.GroupedHDU(f.fitsfile, 1))
            end

            # both list the columns in PTYPE order, then :DATA; compared ordered, as a set would hide reordering
            @test keys(eager) == keys(lazy)

            # eager columns are Float64; lazy ones keep the on-disk Float32 unless a nonzero PZERO needs
            # Float64 (DATE), so compare at the lazy column's precision
            for k in keys(eager)
                k === :DATA && continue
                @test isequal(eltype(lazy[k]).(eager[k]), lazy[k])
            end

            # DATA: eager has groups along the last axis, lazy one KeyedArray per group, both column-major;
            # compare `vec`s of the first, last and middle groups
            edata = eager[:DATA]
            ldata_col = lazy[:DATA]
            @test length(ldata_col) == size(edata, ndims(edata))
            for g in [1, length(ldata_col), length(ldata_col) ÷ 2 + 1]
                e_g = vec(selectdim(edata, ndims(edata), g))
                l_g = ldata_col[g]
                @test isequal(e_g, vec(l_g))
            end
        end
    end
end
