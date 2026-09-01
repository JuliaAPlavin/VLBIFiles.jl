module VLBIFiles

using Reexport
using DataManipulation
using DataManipulation.FlexiMaps: MappedArray
using Tables
import Tables: table, columnnames
using FITSIO: FITSHeader, FITS, TableHDU, read_header, colnames, FITSIO
using Dates
using Unitful, UnitfulAstro, UnitfulAngles
using AxisKeys
using AxisKeys: keyless_unname
using AxisKeys.IntervalSets
using StaticArrays
using StructArrays
using AccessorsExtra
using DelimitedFiles: readdlm
using DateFormats: julian_day
using PyFormattedStrings
using Statistics
using Uncertain
@reexport using InterferometricModels
using InterferometricModels: components
@reexport using VLBIData
import VLBIData: frequency, uvtable
using VLBIData: filter  # for Julia below 1.11
using Dictionaries
using CSV
import SkyCoords: ICRSCoords

export VLBI, table, uvtable, uvw_wavelengths, uvtable_wide, sources, coherencymatrices, prefetch!,
    band_frequencies, interferometer_model, model_comps, calc_table, phase_cal, system_temperature,
    gain_curve, weather, flags

function prefetch! end

include("fitsio/grouphdu.jl")
include("fitsio/fitsutils.jl")
include("fitsio/lazy_table.jl")
include("fitsio/fast_column_read.jl")
include("fitsio/fitsmatrix.jl")

include("uvdata.jl")
include("idi_tables.jl")
include("fitsimage.jl")
include("difmap_files.jl")
include("alist.jl")
include("loading.jl")
include("ngehtsim_data.jl")

baremodule VLBI
using Reexport
using Base: filter, !==

import ..VLBIData
_names = filter(n -> n !== :VLBI, VLBIData.names(VLBIData.VLBI))
Core.eval(VLBI, Expr(:import, Expr(:(:), Expr(:., :., :., :VLBIData), [Expr(:., n) for n in _names]...)))
Core.eval(VLBI, Expr(:export, _names...))

@reexport import ..VLBIFiles:
    VLBIFiles,
    load, save, guess_type, ngehtsim_antenna_catalog,
    table, uvw_wavelengths, uvtable_wide, sources, coherencymatrices, prefetch!,
    band_frequencies, interferometer_model, model_comps, calc_table, phase_cal, system_temperature,
    gain_curve, weather, flags,
    FitsImage, FrequencyWindow, UVHeader, AntArray, UVData, Alist,
    pixel_size, pixel_steps, pixel_area,
    image_stored, image_clean, image_residual, image_clean_with_residual
using ..InterferometricModels
end

# using PrecompileTools
# @compile_workload begin
#     load(joinpath(@__DIR__, "../test/data/map.fits"))
#     load(joinpath(@__DIR__, "../test/data/vis.fits"))
#     load(joinpath(@__DIR__, "../test/data/difmap_model_empty.mod"))
# end

end
