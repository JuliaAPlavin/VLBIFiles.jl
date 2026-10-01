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

export table, uvtable, uvw_wavelengths, uvtable_wide, sources, coherencymatrices, prefetch!,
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

end
