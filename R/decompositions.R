################################################################################
# R/decompositions.R
# Polarimetric SAR target decompositions, mission-agnostic.
#
# Every function here takes plain R complex matrices/vectors as input
# (one per polarisation channel) and returns a named list of numeric
# vectors out (same length/order as input). There is no dependency on
# any SAR mission's file format - rasterisation, mosaicking, and I/O are
# the caller's responsibility. Pull complex scattering values out of NISAR
# GSLC (see nisar.gslc.reader), Sentinel-1, ALOS-2, RADARSAT, or any other
# full- or dual-pol SLC/SAR product and feed them straight in.
################################################################################

#' Pauli decomposition (full-pol)
#'
#' @param HH,HV,VH,VV Complex matrices (same dimensions) for the four
#'   linear polarisations.
#' @return Named list of numeric vectors: Pauli_Surface, Pauli_DoubleBounce,
#'   Pauli_Volume.
#' @export
pauli_decomposition <- function(HH, HV, VH, VV) {
  HVavg <- (HV + VH) / 2
  list(
    Pauli_Surface = as.vector(Mod(HH + VV)^2 / 2),
    Pauli_DoubleBounce = as.vector(Mod(HH - VV)^2 / 2),
    Pauli_Volume = as.vector(Mod(2 * HVavg)^2 / 2)
  )
}

#' Cloude-Pottier H / A / Alpha decomposition (full-pol, pixel-wise eigendecomp)
#'
#' @param HH,HV,VH,VV Complex matrices for the four linear polarisations.
#' @param show_progress Logical; show a progress bar (pixel-wise eigen
#'   decomposition can be slow for large AOIs).
#' @return Named list of numeric vectors: Entropy_H, Anisotropy_A, Alpha_deg.
#' @export
ha_alpha_decomposition <- function(HH, HV, VH, VV, show_progress = TRUE) {
  HVavg <- (HV + VH) / 2
  k1 <- as.vector((HH + VV) / sqrt(2))
  k2 <- as.vector((HH - VV) / sqrt(2))
  k3 <- as.vector(sqrt(2) * HVavg)

  N <- length(k1)
  H_v <- numeric(N); A_v <- numeric(N); alpha_v <- numeric(N)

  pb <- if (show_progress) {
    progress::progress_bar$new(format = "  [:bar] :percent eta: :eta", total = N, clear = FALSE)
  } else NULL

  for (i in seq_len(N)) {
    if (!is.null(pb)) pb$tick()
    k <- c(k1[i], k2[i], k3[i])
    T3 <- outer(k, Conj(k))

    eig <- tryCatch(eigen(T3), error = function(e) NULL)
    if (is.null(eig)) { H_v[i] <- NA; A_v[i] <- NA; alpha_v[i] <- NA; next }

    lam <- pmax(Re(eig$values), 0)
    tot <- sum(lam)
    if (tot < 1e-12) { H_v[i] <- NA; A_v[i] <- NA; alpha_v[i] <- NA; next }
    p <- lam / tot

    H_v[i] <- -sum(p * log(p + 1e-10) / log(3))
    A_v[i] <- if ((p[2] + p[3]) > 1e-10) (p[2] - p[3]) / (p[2] + p[3]) else 0
    ai <- acos(pmin(abs(Re(eig$vectors[1, ])), 1)) * 180 / pi
    alpha_v[i] <- sum(p * ai)
  }

  list(Entropy_H = H_v, Anisotropy_A = A_v, Alpha_deg = alpha_v)
}

#' Freeman-Durden 3-component decomposition (full-pol)
#'
#' Reference: Freeman & Durden (1998) IEEE TGRS 36(3):963-973.
#'
#' @param HH,HV,VH,VV Complex matrices for the four linear polarisations.
#' @return Named list of numeric vectors: FD_Surface, FD_DoubleBounce, FD_Volume.
#' @export
freeman_durden_decomposition <- function(HH, HV, VH, VV) {
  HVavg <- (HV + VH) / 2
  HHv <- as.vector(HH); VVv <- as.vector(VV); HVv <- as.vector(HVavg)

  C11 <- Mod(HHv)^2
  C33 <- Mod(VVv)^2
  C22 <- 2 * Mod(HVv)^2
  C13 <- HHv * Conj(VVv)

  Pv_v <- (8 / 3) * C22
  C11r <- Re(C11) - Pv_v / 3
  C33r <- Re(C33) - Pv_v / 3
  C13r <- C13 - Pv_v / 6

  N <- length(HHv)
  Ps_v <- numeric(N); Pd_v <- numeric(N)

  for (i in seq_len(N)) {
    if (any(is.na(c(C11r[i], C33r[i])))) next
    if (Re(C13r[i]) < 0) {
      Pd_v[i] <- pmax(C33r[i] - Mod(C13r[i])^2 / max(C11r[i], 1e-10), 0)
      Ps_v[i] <- pmax(C11r[i] - Mod(C13r[i])^2 / max(C33r[i], 1e-10), 0)
    } else {
      Ps_v[i] <- pmax(C11r[i] - Mod(C13r[i])^2 / max(C33r[i], 1e-10), 0)
      Pd_v[i] <- pmax(C33r[i] - Mod(C13r[i])^2 / max(C11r[i], 1e-10), 0)
    }
  }

  list(FD_Surface = Ps_v, FD_DoubleBounce = Pd_v, FD_Volume = Re(Pv_v))
}

#' Yamaguchi 4-component decomposition (full-pol)
#'
#' Reference: Yamaguchi et al. (2005) IEEE TGRS 43(8):1849-1856.
#'
#' @param HH,HV,VH,VV Complex matrices for the four linear polarisations.
#' @return Named list of numeric vectors: Yam_Surface, Yam_DoubleBounce,
#'   Yam_Volume, Yam_Helix.
#' @export
yamaguchi4_decomposition <- function(HH, HV, VH, VV) {
  HVavg <- (HV + VH) / 2
  HHv <- as.vector(HH); VVv <- as.vector(VV); HVv <- as.vector(HVavg)

  C11 <- Mod(HHv)^2
  C33 <- Mod(VVv)^2
  C22 <- 2 * Mod(HVv)^2
  C13 <- HHv * Conj(VVv)
  N <- length(HHv)

  Pc_v <- 2 * abs(Im(HVv * Conj(HHv - VVv)))

  C11y <- Re(C11) - Pc_v / 4
  C33y <- Re(C33) - Pc_v / 4
  C22y <- C22 - Pc_v / 2

  ratio_dB <- 10 * log10(pmax(Re(C11) / pmax(Re(C33), 1e-10), 1e-10))
  Pv_y <- ifelse(abs(ratio_dB) <= 2,
                 (15 / 8) * (2 * C11y + C22y + 2 * C33y),
                 ifelse(ratio_dB > 2,
                        (15 / 16) * (2 * C11y - C33y + C22y),
                        (15 / 16) * (2 * C33y - C11y + C22y)))
  Pv_y <- pmax(Re(Pv_y), 0)

  fac <- ifelse(abs(ratio_dB) <= 2, 1 / 4, ifelse(ratio_dB > 2, 2 / 8, 0))
  C11r2 <- C11y - Pv_y * fac
  C33r2 <- C33y - Pv_y * (1 / 4 - fac)

  Psy_v <- numeric(N); Pdy_v <- numeric(N)
  for (i in seq_len(N)) {
    if (any(is.na(c(C11r2[i], C33r2[i])))) next
    if (Re(C13[i]) < 0) {
      Pdy_v[i] <- pmax(C33r2[i] - Mod(C13[i])^2 / max(C11r2[i], 1e-10), 0)
      Psy_v[i] <- pmax(C11r2[i] - Mod(C13[i])^2 / max(C33r2[i], 1e-10), 0)
    } else {
      Psy_v[i] <- pmax(C11r2[i] - Mod(C13[i])^2 / max(C33r2[i], 1e-10), 0)
      Pdy_v[i] <- pmax(C33r2[i] - Mod(C13[i])^2 / max(C11r2[i], 1e-10), 0)
    }
  }

  list(Yam_Surface = Psy_v, Yam_DoubleBounce = Pdy_v, Yam_Volume = Pv_y, Yam_Helix = Pc_v)
}

#' m-Chi and m-Delta decompositions (dual-pol fallback, HH + HV)
#'
#' References: Raney et al. (2012) IEEE GRSL; Cloude et al. (2012) IEEE TGRS.
#'
#' @param HH,HV Complex matrices for the two available polarisations.
#' @return Named list of numeric vectors: mChi_Surface, mChi_DoubleBounce,
#'   mChi_Volume, mDelta_Surface, mDelta_DoubleBounce, mDelta_Volume, DegPol_m.
#' @export
mchi_mdelta_decomposition <- function(HH, HV) {
  S1 <- HH; S2 <- HV

  g0 <- Mod(S1)^2 + Mod(S2)^2
  g1 <- Mod(S1)^2 - Mod(S2)^2
  g2 <- 2 * Re(S1 * Conj(S2))
  g3 <- -2 * Im(S1 * Conj(S2))

  m <- sqrt(g1^2 + g2^2 + g3^2) / (g0 + 1e-10)
  chi <- 0.5 * asin(pmin(pmax(g3 / (m * g0 + 1e-10), -1), 1))
  delta <- atan2(g3, g2 + 1e-10)

  list(
    mChi_Surface = as.vector(Re(m * g0 * (1 - sin(2 * chi)) / 2)),
    mChi_DoubleBounce = as.vector(Re(m * g0 * (1 + sin(2 * chi)) / 2)),
    mChi_Volume = as.vector(Re(g0 * (1 - m))),
    mDelta_Surface = as.vector(Re(m * g0 * (1 + cos(delta)) / 2)),
    mDelta_DoubleBounce = as.vector(Re(m * g0 * (1 - cos(delta)) / 2)),
    mDelta_Volume = as.vector(Re(g0 * (1 - m))),
    DegPol_m = as.vector(Re(m))
  )
}
