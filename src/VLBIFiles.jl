module VLBIFiles

using Reexport
using DataManipulation
using DataManipulation.FlexiMaps: MappedArray
using Tables
using Tables: columnnames
using FITSIO: FITSHeader, FITS, TableHDU, read_header, FITSIO, assert_open, fits_get_col_info, CFITSIO, fits_try_read_extname
using FITSIO.Libcfitsio: fits_get_coltype, fits_get_colnum, fits_get_num_rows, fits_file_name, fits_movabs_hdu
using Mmap
using NamedDims: NamedDimsArray
using Dates
using Unitful, UnitfulAstro, UnitfulAngles
using AxisKeys
using AxisKeys: keyless_unname
using AxisKeys.IntervalSets
using StaticArrays
using StructArrays
using StructHelpers: @batteries
using AccessorsExtra
using DelimitedFiles: readdlm
using DateFormats: julian_day, modified_julian_day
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

export uvtable, uvw_wavelengths, uvtable_wide, sources, coherencymatrices, prefetch!,
    interferometer_model, model_comps, calc_table, phase_cal, system_temperature,
    gain_curve, GainCurve, weather, flags

"""
    prefetch!(col, rows::AbstractVector{<:Integer})

Ask the OS to read the file bytes behind `col[rows]` ahead of use; columns held in memory need nothing.
"""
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
include("difx/lines.jl")
include("difx/input.jl")
include("difx/calc.jl")
include("difx/im.jl")
include("difx/swin.jl")
include("difx/job.jl")
include("loading.jl")
include("ngehtsim_data.jl")

end
