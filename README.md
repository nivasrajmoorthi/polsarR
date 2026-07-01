# polsarR

**An R-native toolkit for polarimetric SAR processing and analysis.**

`polsarR` is built exclusively for R users working with large polarimetric
SAR datasets. It currently supports NISAR L-band GSLC (Geocoded Single Look
Complex, L2) HDF5 products and is designed to grow — future updates will
extend support to additional sensors and processing workflows. All functions
are pure R, depend only on established R packages (`rhdf5`, `terra`,
`progress`), and are designed to work within RStudio or any standard R
environment with no external software required.

\---

## What it does

NISAR GSLC scenes are large — a single polarisation band can be tens of GB
of complex float32 data. `polsarR` handles the full processing chain in
memory-safe row tiles so the scene never has to fit in RAM at once with CPU support alone.

### Reading \& Pre-processing

|Function|What it does|
|-|-|
|`read\_gslc\_meta()`|Grid metadata (extent, spacing, CRS) — no pixel data loaded|
|`read\_scale\_factor()`|Radiometric calibration factor from product metadata|
|`read\_noise\_profile()`|Noise-equivalent backscatter LUT collapsed to 1-D range profile|
|`read\_tile\_cmat()`|One row-tile of complex data for a polarisation band|
|`read\_complex\_aoi()`|Complex AOI subset across all polarisations|
|`refined\_lee\_rast()`|Adaptive 5x5 Refined Lee speckle filter|
|`process\_pol\_tiled()`|End-to-end driver: tile to calibrate to denoise to dB to speckle filter to mosaic to GeoTIFF|

### Polarimetric Decompositions

|Function|Type|Output layers|
|-|-|-|
|`pauli\_decomposition()`|Full-pol|Surface, Double-bounce, Volume|
|`ha\_alpha\_decomposition()`|Full-pol|Entropy (H), Anisotropy (A), Alpha angle|
|`freeman\_durden\_decomposition()`|Full-pol|Surface, Double-bounce, Volume|
|`yamaguchi4\_decomposition()`|Full-pol|Surface, Double-bounce, Volume, Helix|
|`mchi\_mdelta\_decomposition()`|Dual-pol HH+HV|m-Chi and m-Delta components, degree of polarisation|

Decomposition functions take plain R complex matrices in and return named
lists of numeric vectors out — you decide how to rasterise and write them.

\---

## Installation

> \*\*R users only.\*\* This package is designed exclusively for R (>= 4.1)

```r
# Step 1 - Bioconductor HDF5 backend (one-time)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("rhdf5")

# Step 2 - CRAN dependencies
install.packages(c("terra", "progress"))

# Step 3 - Install polsarR from GitHub
devtools::install\_github("nivasrajmoorthi/polsarR")
```

\---

## Minimal example

```r
library(polsarR)

# 1. Read metadata (no pixel data loaded)
meta <- read\_gslc\_meta("NISAR\_GSLC.h5", freq = "A")

# 2. Calibration factor and noise LUT
sf2  <- read\_scale\_factor("NISAR\_GSLC.h5", pol = "HH", freq = "A")
nlut <- read\_noise\_profile("NISAR\_GSLC.h5", pol = "HH",
                            freq = "A", ncols\_full = meta$ncols)

# 3. Process full band in memory-safe tiles (tune tile\_rows to your RAM)
#    16 GB free -> tile\_rows = 1000 | 8 GB -> 500 | 4 GB -> 250
sigma0\_HH <- process\_pol\_tiled(
  h5\_file    = "NISAR\_GSLC.h5",
  pol        = "HH",
  meta       = meta,
  sf2        = sf2,
  noise\_prof = nlut,
  tile\_rows  = 500,
  proc\_dir   = "output/processed",
  tiff\_dir   = "output/scratch"
)

# 4. Read complex AOI subset for decomposition
gslc\_aoi <- read\_complex\_aoi(
  "NISAR\_GSLC.h5", meta,
  pols    = c("HH", "HV", "VH", "VV"),
  row\_min = row\_min, row\_max = row\_max,
  col\_min = col\_min, col\_max = col\_max
)

# 5. Decompositions
pauli <- pauli\_decomposition(gslc\_aoi$HH$cmat, gslc\_aoi$HV$cmat,
                             gslc\_aoi$VH$cmat, gslc\_aoi$VV$cmat)
fd    <- freeman\_durden\_decomposition(gslc\_aoi$HH$cmat, gslc\_aoi$HV$cmat,
                                      gslc\_aoi$VH$cmat, gslc\_aoi$VV$cmat)
yam   <- yamaguchi4\_decomposition(gslc\_aoi$HH$cmat, gslc\_aoi$HV$cmat,
                                   gslc\_aoi$VH$cmat, gslc\_aoi$VV$cmat)

# dual-pol fallback when only HH+HV are available
mchi  <- mchi\_mdelta\_decomposition(gslc\_aoi$HH$cmat, gslc\_aoi$HV$cmat)
```

\---

## Notes

* If read\_scale\_factor() warns that no calibration factor was found, run
rhdf5::h5ls("your\_file.h5") and check the calibrationInformation group.
* ha\_alpha\_decomposition() performs a pixel-wise 3x3 eigendecomposition
and is the slowest function for large AOIs. A progress bar shows
estimated remaining time.

\---

## Roadmap

Planned additions in future updates:

* Additional radiometric pre-processing workflows within NISAR
* Multi-look coherence matrix computation
* Crop/Soil classification/regression tasks
* Sentinel-1C based pseudo decomposition workflows for benchmarking

\---

## License

MIT

