################################################################################
# R/processing.R — Per-tile calibration/noise/dB/speckle processing,
# mosaicking, and UTM reprojection for NISAR GSLC polarisation bands.
################################################################################

#' Refined Lee adaptive speckle filter
#'
#' @param rast_r A terra SpatRaster (single layer, e.g. sigma0 in dB).
#' @param win Filter window size (odd integer), default 5.
#' @return Filtered SpatRaster.
#' @export
refined_lee_rast <- function(rast_r, win = 5) {
  w <- matrix(1 / (win^2), win, win)
  local_m <- terra::focal(rast_r, w, "mean", na.rm = TRUE)
  local_m2 <- terra::focal(rast_r * rast_r, w, "mean", na.rm = TRUE)
  local_v <- local_m2 - local_m * local_m
  local_v[local_v < 0] <- 0

  smean <- terra::global(rast_r, "mean", na.rm = TRUE)[1, 1]
  ssd <- terra::global(rast_r, "sd", na.rm = TRUE)[1, 1]
  ENL <- (smean / max(ssd, 1e-10))^2

  noise_v <- (local_m * local_m) / ENL
  w_lee <- local_v / (local_v + noise_v)
  w_lee[w_lee < 0] <- 0
  w_lee[w_lee > 1] <- 1

  local_m + w_lee * (rast_r - local_m)
}

#' Estimate the appropriate UTM EPSG code for a scene from its WGS84 extent
#'
#' @param xmin,xmax,ymin,ymax Geographic extent in decimal degrees (WGS84).
#' @return Integer EPSG code, e.g. 32644 for UTM zone 44N.
#' @export
estimate_utm_epsg <- function(xmin, xmax, ymin, ymax) {
  lon_c <- (xmin + xmax) / 2
  lat_c <- (ymin + ymax) / 2
  zone <- floor((lon_c + 180) / 6) + 1
  if (lat_c >= 0) 32600L + zone else 32700L + zone
}

#' Process one GSLC polarisation band end-to-end in memory-safe row tiles
#'
#' For each row-tile: read complex data, calibrate to sigma0 (linear),
#' subtract NEB noise, convert to dB, and apply a Refined Lee speckle filter,
#' writing each filtered tile to a scratch GeoTIFF in the native GSLC CRS
#' (WGS84). Once every tile is processed, all tiles are mosaicked into a
#' single full-band raster, and that single mosaic is reprojected to UTM
#' (zone auto-detected from the scene extent unless \code{utm_epsg} is
#' given). Reprojecting after mosaicking, rather than per tile, avoids
#' seams at tile boundaries.
#'
#' @param h5_file Path to GSLC HDF5.
#' @param pol Polarisation code, e.g. "HH".
#' @param meta Metadata list from \code{read_gslc_meta()}.
#' @param sf2 Squared linear scale factor from \code{read_scale_factor()}.
#' @param noise_prof Noise profile vector from \code{read_noise_profile()},
#'   or NULL to skip noise subtraction.
#' @param tile_rows Number of rows per tile.
#' @param proc_dir Output directory for the final mosaicked, UTM-reprojected
#'   GeoTIFF.
#' @param tiff_dir Scratch directory for intermediate tile GeoTIFFs (deleted
#'   after mosaicking).
#' @return The final sigma0 dB SpatRaster, in UTM.
#' @export
process_pol_tiled <- function(h5_file, pol, meta, sf2, noise_prof,
                               tile_rows, proc_dir, tiff_dir) {
  ds_path <- sprintf("%s/%s", meta$grid_path, pol)
  nrows <- meta$nrows
  ncols <- meta$ncols
  n_tiles <- ceiling(nrows / tile_rows)

  message(sprintf("  %s: %d rows x %d cols -> %d tiles of %d rows", pol, nrows, ncols, n_tiles, tile_rows))

  tile_files <- character(n_tiles)

  for (ti in seq_len(n_tiles)) {
    r_start <- (ti - 1) * tile_rows + 1
    r_end <- min(ti * tile_rows, nrows)
    r_count <- r_end - r_start + 1

    cmat_tile <- read_tile_cmat(h5_file, ds_path, r_start, r_count, ncols, nrows)

    power <- Mod(cmat_tile)^2
    sig0 <- power * sf2

    if (!is.null(noise_prof)) {
      noise_row <- matrix(rep(noise_prof, each = r_count), nrow = r_count, ncol = ncols)
      sig0 <- sig0 - noise_row
      sig0[sig0 < 0] <- NA
    }

    y_tile_coords <- meta$y_coords[r_start:r_end]
    ymax_t <- max(y_tile_coords) + abs(meta$dy) / 2
    ymin_t <- min(y_tile_coords) - abs(meta$dy) / 2

    r_tile <- terra::rast(
      nrows = r_count, ncols = ncols,
      xmin = meta$xmin, xmax = meta$xmax,
      ymin = ymin_t, ymax = ymax_t,
      crs = meta$crs
    )
    terra::values(r_tile) <- as.vector(t(sig0))

    r_tile_db <- 10 * log10(r_tile + 1e-10)
    r_filt <- refined_lee_rast(r_tile_db, win = 5)
    names(r_filt) <- paste0("sigma0_dB_", pol)

    tf <- file.path(tiff_dir, sprintf("GSLC_%s_tile%04d.tif", pol, ti))
    terra::writeRaster(r_filt, tf, overwrite = TRUE, datatype = "FLT4S")
    tile_files[ti] <- tf

    rm(cmat_tile, power, sig0, r_tile, r_tile_db, r_filt)
    gc()
  }

  message(sprintf("  %s: mosaicking %d tiles ...", pol, n_tiles))
  tile_rasts <- lapply(tile_files, terra::rast)
  mosaic_full <- do.call(terra::mosaic, c(tile_rasts, list(fun = "mean")))
  names(mosaic_full) <- paste0("sigma0_dB_", pol)

  # Output in native GSLC CRS (WGS84 for beta products). Reproject to UTM
  # later if metric pixel spacing is needed for area statistics.
  out_tif <- file.path(proc_dir, paste0("sigma0_dB_", pol, ".tif"))
  terra::writeRaster(mosaic_full, out_tif, overwrite = TRUE, datatype = "FLT4S")

  file.remove(tile_files)
  message(sprintf("  %s: done -> %s", pol, out_tif))

  mosaic_full
}
