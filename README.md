# VLBIFiles.jl

Reads and writes images, visibilities, and source models used in very long baseline interferometry.

```julia
using VLBIFiles, AxisKeys

# Automatic format detection
data = VLBIFiles.load("your_data_file")

# Specify output type explicitly
image = VLBIFiles.load(KeyedArray, "image.fits")
uvdata = VLBIFiles.load(VLBIFiles.UVData, "visibilities.uvf")
model = VLBIFiles.load(MultiComponentModel, "source.mod")
clean_model = VLBIFiles.load(MultiComponentModel, "clean_image.fits")

# Convert visibilities to table format for analysis
uv_table = VLBIFiles.load("visibilities.uvfits") |> uvtable
```

Part of the [VLBIData](https://github.com/JuliaAPlavin/VLBIData.jl) ecosystem — loaded visibility data is directly compatible with VLBIData.jl operations (averaging, closures, error rescaling, polarization, and more).

## Supported data types

### Images

Astronomical images as `KeyedArray`s from [AxisKeys.jl](https://github.com/mcabbott/AxisKeys.jl):

- **FITS files**: ✅ Read, ✅ Write

### Visibilities

Complex interferometric visibility data, read-only:

- **UVFITS files**: ✅ Read
- **FITS-IDI files**: 🟡 Read (multi-FREQID files are not supported)
- **HOPS alist files**: ✅ Read

`uvtable_wide` retains each record's full polarization/channel matrix. FITS-IDI readers also expose
source catalogues, correlator models, phase-cal tones, system temperatures, gain curves, weather,
and flags.

### Source models

Parametric source models via [InterferometricModels.jl](https://github.com/JuliaAPlavin/InterferometricModels.jl):

- **Difmap model files**: ✅ Read, ✅ Write
- **CLEAN components** (from FITS images): ✅ Read, ❌ Write

## Documentation

More examples in the [Pluto notebook](https://aplavin.github.io/VLBIFiles.jl/notebooks/examples.html). See the [VLBIData.jl README](https://github.com/JuliaAPlavin/VLBIData.jl) for documentation on working with loaded data: visibility tables, averaging, closures, polarization, and more.
