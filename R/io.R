################################################################################
# R/io.R — Metadata, calibration, noise, and tiled complex-data readers
# for NISAR L-band GSLC (Geocoded Single Look Complex, L2) HDF5 products.
################################################################################

#' Read NISAR GSLC frequency-grid metadata without loading pixel data
#'
#' @param h5_file Path to the GSLC HDF5 file.
#' @param freq Frequency group, "A" or "B".
#' @return A list with coordinate vectors, pixel spacing, raster dimensions,
#'   extent, CRS string, and the HDF5 group path for the grid.
#' @export
read_gslc_meta <- function(h5_file, freq = "A") {
  grid_path <- sprintf("/science/LSAR/GSLC/grids/frequency%s", freq)

  x_coords <- as.numeric(rhdf5::h5read(h5_file, paste0(grid_path, "/xCoordinates")))
  y_coords <- as.numeric(rhdf5::h5read(h5_file, paste0(grid_path, "/yCoordinates")))

  ncols <- length(x_coords)  # range/longitude axis
  nrows <- length(y_coords)  # azimuth/latitude axis

  dx <- if (ncols > 1) x_coords[2] - x_coords[1] else 1
  dy <- if (nrows > 1) y_coords[2] - y_coords[1] else -1

  epsg <- tryCatch(
    as.integer(rhdf5::h5read(h5_file, paste0(grid_path, "/projection"))),
    error = function(e) 4326L
  )
  if (is.na(epsg) || epsg == 0L) epsg <- 4326L

  list(
    x_coords = x_coords, y_coords = y_coords,
    dx = dx, dy = dy,
    nrows = nrows, ncols = ncols,
    xmin = min(x_coords) - abs(dx) / 2,
    xmax = max(x_coords) + abs(dx) / 2,
    ymin = min(y_coords) - abs(dy) / 2,
    ymax = max(y_coords) + abs(dy) / 2,
    crs = paste0("EPSG:", epsg),
    grid_path = grid_path
  )
}

#' Read the absolute radiometric calibration (scale) factor for one polarisation
#'
#' NISAR GSLC products store an absolute calibration factor in the
#' calibrationInformation metadata group. Sigma-naught is obtained as
#' \code{|complex amplitude|^2 * scaleFactor^2}. This function checks a small
#' set of plausible HDF5 paths (the exact dataset name varies slightly across
#' NISAR product-spec revisions) and falls back to an uncalibrated factor of
#' 1.0 with a warning if none are found, so a pipeline using this function
#' degrades gracefully instead of erroring out outright.
#'
#' @param h5_file Path to the GSLC HDF5 file.
#' @param pol Polarisation code, e.g. "HH".
#' @param freq Frequency group, "A" or "B".
#' @return Numeric scalar: the squared linear scale factor to multiply
#'   \code{|amplitude|^2} by to obtain calibrated sigma-naught (linear power).
#' @export
read_scale_factor <- function(h5_file, pol, freq = "A") {
  candidate_paths <- c(
    sprintf("/science/LSAR/GSLC/metadata/calibrationInformation/frequency%s/%s/scaleFactor", freq, pol),
    sprintf("/science/LSAR/GSLC/metadata/calibrationInformation/frequency%s/absoluteCalibrationFactor/%s", freq, pol),
    sprintf("/science/LSAR/GSLC/metadata/processingInformation/parameters/frequency%s/%s/scaleFactor", freq, pol),
    sprintf("/science/LSAR/GSLC/grids/frequency%s/%s/scaleFactor", freq, pol)
  )

  for (p in candidate_paths) {
    val <- tryCatch(rhdf5::h5read(h5_file, p), error = function(e) NULL)
    if (!is.null(val)) {
      val <- as.numeric(val)[1]
      if (!is.na(val) && val > 0) return(val^2)
    }
  }

  warning(sprintf(
    "[read_scale_factor] No calibration factor found for pol=%s, freq=%s. Using 1.0 (UNCALIBRATED amplitude-squared output). Run rhdf5::h5ls(h5_file) and check the calibrationInformation group for the correct path on your product.",
    pol, freq
  ))
  1.0
}

#' Read and collapse the noise-equivalent backscatter LUT to a 1-D range profile
#'
#' @param h5_file Path to the GSLC HDF5 file.
#' @param pol Polarisation code.
#' @param freq Frequency group.
#' @param ncols_full Number of columns in the full image, used to interpolate
#'   the LUT onto the image's range/column axis.
#' @return Numeric vector of length \code{ncols_full}, or NULL if no NEB LUT
#'   is present in the product.
#' @export
read_noise_profile <- function(h5_file, pol, freq = "A", ncols_full) {
  npath <- sprintf(
    "/science/LSAR/GSLC/metadata/calibrationInformation/frequency%s/noiseEquivalentBackscatter/%s",
    freq, pol
  )
  neb <- tryCatch(rhdf5::h5read(h5_file, npath), error = function(e) NULL)
  if (is.null(neb)) {
    message(sprintf("[read_noise_profile] No NEB LUT for %s - noise subtraction skipped.", pol))
    return(NULL)
  }
  if (!is.null(dim(neb))) {
    lut_1d <- rowMeans(neb, na.rm = TRUE)
  } else {
    lut_1d <- as.numeric(neb)
  }
  stats::approx(seq_along(lut_1d), lut_1d, xout = seq(1, length(lut_1d), length.out = ncols_full))$y
}

#' Parse an HDF5 read result into a complex matrix
#'
#' Internal helper shared by the tiled reader and the AOI-subset reader.
#' NISAR GSLC complex datasets may be stored either as native HDF5 complex64
#' (returned by \code{rhdf5} as a base R \code{complex} array) or as a
#' compound dtype with separate real/imaginary fields — this function
#' transparently handles either layout so callers don't need to care which
#' one a given product uses.
#'
#' @param raw The object returned by \code{rhdf5::h5read()} for a complex
#'   dataset slice.
#' @param nr Expected number of rows in the output.
#' @param nc Expected number of columns in the output.
#' @return A complex matrix of dimension \code{nr x nc}.
#' @keywords internal
.parse_h5_complex <- function(raw, nr, nc) {
  if (is.complex(raw)) {
    if (is.vector(raw)) raw <- matrix(raw, nrow = nr, byrow = TRUE)
    if (nrow(raw) == nc && ncol(raw) == nr) raw <- t(raw)
    return(raw)
  }

  nms <- names(raw)
  re_nm <- grep("^(r|real|re|Real|x)$", nms, ignore.case = TRUE, value = TRUE)[1]
  im_nm <- grep("^(i|imag|imaginary|im|Imag|y)$", nms, ignore.case = TRUE, value = TRUE)[1]
  if (is.na(re_nm) || is.na(im_nm)) {
    stop("Could not identify real/imaginary fields in compound HDF5 dataset. Field names found: ",
         paste(nms, collapse = ", "))
  }

  re_m <- raw[[re_nm]]
  im_m <- raw[[im_nm]]
  if (is.vector(re_m)) re_m <- matrix(re_m, nrow = nr, byrow = TRUE)
  if (is.vector(im_m)) im_m <- matrix(im_m, nrow = nr, byrow = TRUE)
  if (nrow(re_m) == nc && ncol(re_m) == nr) {
    re_m <- t(re_m)
    im_m <- t(im_m)
  }
  matrix(complex(real = as.vector(re_m), imaginary = as.vector(im_m)), nrow = nr, ncol = nc)
}

#' Read one row-tile of a GSLC complex polarisation band
#'
#' Reads a single row-tile of a polarisation band via \code{rhdf5::h5read()}
#' using an HDF5 index range, so only the requested rows are pulled off disk
#' rather than the full multi-gigabyte band.
#'
#' @param h5_file Path to the GSLC HDF5 file.
#' @param ds_path Full HDF5 dataset path for the polarisation, e.g.
#'   "/science/LSAR/GSLC/grids/frequencyA/HH".
#' @param row_start 1-based starting row of the tile.
#' @param row_count Number of rows in the tile.
#' @param ncols Number of columns in the full image.
#' @param nrows_total Total number of rows in the full image (used to clamp
#'   the tile's end row).
#' @return A complex matrix of dimension \code{row_count x ncols}.
#' @export
read_tile_cmat <- function(h5_file, ds_path, row_start, row_count, ncols, nrows_total) {
  row_end <- min(row_start + row_count - 1, nrows_total)
  actual_rows <- row_end - row_start + 1

  raw <- rhdf5::h5read(
    h5_file, ds_path,
    index = list(1:ncols, row_start:row_end)
  )
  .parse_h5_complex(raw, nr = actual_rows, nc = ncols)
}

#' Read a complex AOI subset directly from the GSLC HDF5 for all requested
#' polarisations
#'
#' Useful when downstream work (e.g. polarimetric decomposition) needs phase
#' information over a small area of interest rather than the full scene —
#' reading only the AOI's index range is far cheaper than reading and
#' clipping the full band.
#'
#' @param h5_file Path to the GSLC HDF5 file.
#' @param meta Metadata list from \code{read_gslc_meta()}.
#' @param pols Character vector of polarisation codes to read.
#' @param row_min,row_max,col_min,col_max 1-based inclusive index ranges.
#' @return A named list (one entry per polarisation) of lists containing
#'   `cmat` (complex matrix) and the subset's coordinate vectors.
#' @export
read_complex_aoi <- function(h5_file, meta, pols, row_min, row_max, col_min, col_max) {
  nr_t <- row_max - row_min + 1
  nc_t <- col_max - col_min + 1
  out <- list()

  for (pol in pols) {
    message("  Reading AOI complex: ", pol, " ...")
    ds_path <- sprintf("%s/%s", meta$grid_path, pol)

    raw <- tryCatch(
      rhdf5::h5read(h5_file, ds_path, index = list(row_min:row_max, col_min:col_max)),
      error = function(e) NULL
    )
    if (is.null(raw)) {
      raw <- rhdf5::h5read(h5_file, ds_path, index = list(col_min:col_max, row_min:row_max))
    }

    cmat <- .parse_h5_complex(raw, nr = nr_t, nc = nc_t)

    out[[pol]] <- list(
      cmat = cmat,
      row_min = row_min, row_max = row_max,
      col_min = col_min, col_max = col_max,
      x_coords = meta$x_coords[col_min:col_max],
      y_coords = meta$y_coords[row_min:row_max]
    )
  }
  out
}
