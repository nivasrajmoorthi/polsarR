# polsarR

**An R-native toolkit for polarimetric SAR processing and analysis.**

`polsarR` is built exclusively for R users working with large polarimetric
SAR datasets. It currently supports NISAR L-band GSLC (Geocoded Single Look
Complex, L2) HDF5 products and is designed to grow — future updates will
extend support to additional sensors and processing workflows. All functions
are pure R, depend only on established R packages (`rhdf5`, `terra`,
`progress`), and are designed to work within RStudio or any standard R
environment with no external software required.

---

## What it does

NISAR GSLC scenes are large — a single polarisation band can be tens of GB
of complex float32 data. `polsarR` handles the full processing chain in
memory-safe row tiles so the scene never has to fit in RAM at once.

### Reading & Pre-processing

| Function | What it does |
|---|---|
| `read_gslc_meta()` | Grid metadata (extent, spacing, CRS) — no pixel data loaded |
| `read_scale_factor()` | Radiometric calibration factor from product metadata |
| `read_noise_profile()` | Noise-equivalent backscatter LUT collapsed to 1-D range profile |
| `read_tile_cmat()` | One row-tile of complex data for a polarisation band |
| `read_complex_aoi()` | Complex AOI subset across all polarisations |
| `refined_lee_rast()` | Adaptive 5x5 Refined Lee speckle filter |
| `process_pol_tiled()` | End-to-end driver: tile to calibrate to denoise to dB to speckle filter to mosaic to GeoTIFF |

### Polarimetric Decompositions

| Function | Type | Output layers |
|---|---|---|
| `pauli_decomposition()` | Full-pol | Surface, Double-bounce, Volume |
| `ha_alpha_decomposition()` | Full-pol | Entropy (H), Anisotropy (A), Alpha angle |
| `freeman_durden_decomposition()` | Full-pol | Surface, Double-bounce, Volume |
| `yamaguchi4_decomposition()` | Full-pol | Surface, Double-bounce, Volume, Helix |
| `mchi_mdelta_decomposition()` | Dual-pol HH+HV | m-Chi and m-Delta components, degree of polarisation |

Decomposition functions take plain R complex matrices in and return named
lists of numeric vectors out — you decide how to rasterise and write them.

---

## Installation

> **R users only.** This package is designed exclusively for R (>= 4.1) and
> is not available for Python, MATLAB, or any other environment.

```r
# Step 1 - Bioconductor HDF5 backend (one-time)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("rhdf5")

# Step 2 - CRAN dependencies
install.packages(c("terra", "progress"))

# Step 3 - Install polsarR from GitHub
devtools::install_github("nivasrajmoorthi/polsarR")
```

---

## Minimal example

```r
library(polsarR)

# 1. Read metadata (no pixel data loaded)
meta <- read_gslc_meta("NISAR_GSLC.h5", freq = "A")

# 2. Calibration factor and noise LUT
sf2  <- read_scale_factor("NISAR_GSLC.h5", pol = "HH", freq = "A")
nlut <- read_noise_profile("NISAR_GSLC.h5", pol = "HH",
                            freq = "A", ncols_full = meta$ncols)

# 3. Process full band in memory-safe tiles (tune tile_rows to your RAM)
#    16 GB free -> tile_rows = 1000 | 8 GB -> 500 | 4 GB -> 250
sigma0_HH <- process_pol_tiled(
  h5_file    = "NISAR_GSLC.h5",
  pol        = "HH",
  meta       = meta,
  sf2        = sf2,
  noise_prof = nlut,
  tile_rows  = 500,
  proc_dir   = "output/processed",
  tiff_dir   = "output/scratch"
)

# 4. Read complex AOI subset for decomposition
gslc_aoi <- read_complex_aoi(
  "NISAR_GSLC.h5", meta,
  pols    = c("HH", "HV", "VH", "VV"),
  row_min = row_min, row_max = row_max,
  col_min = col_min, col_max = col_max
)

# 5. Decompositions
pauli <- pauli_decomposition(gslc_aoi$HH$cmat, gslc_aoi$HV$cmat,
                             gslc_aoi$VH$cmat, gslc_aoi$VV$cmat)
fd    <- freeman_durden_decomposition(gslc_aoi$HH$cmat, gslc_aoi$HV$cmat,
                                      gslc_aoi$VH$cmat, gslc_aoi$VV$cmat)
yam   <- yamaguchi4_decomposition(gslc_aoi$HH$cmat, gslc_aoi$HV$cmat,
                                   gslc_aoi$VH$cmat, gslc_aoi$VV$cmat)

# dual-pol fallback when only HH+HV are available
mchi  <- mchi_mdelta_decomposition(gslc_aoi$HH$cmat, gslc_aoi$HV$cmat)
```

---

## Notes

- Output GeoTIFFs are in the native GSLC CRS (WGS84 for beta products).
  Reproject with terra::project() afterwards if metric pixel spacing is
  needed for area statistics.
- If read_scale_factor() warns that no calibration factor was found, run
  rhdf5::h5ls("your_file.h5") and check the calibrationInformation group.
- ha_alpha_decomposition() performs a pixel-wise 3x3 eigendecomposition
  and is the slowest function for large AOIs. A progress bar shows
  estimated remaining time.

---

## Roadmap

Planned additions in future updates:
- Sentinel-1 SLC reader support
- Multi-look coherence matrix computation
- Wishart unsupervised classification
- Additional vegetation indices (RVI, DpRVI)

---

## Author

Developed by Nivas Raj (https://github.com/nivasrajmoorthi) as part of
doctoral research in polarimetric SAR crop mapping and soil characterisation,
Tamil Nadu Agricultural University.

## License

MIT
