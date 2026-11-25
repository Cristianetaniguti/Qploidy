#' BAF dispersion relative to the peaks expected for a copy number
#'
#' Measures how far BAF values sit from the nearest peak expected under copy
#' number \code{cn} (peaks at \code{0, 1/cn, ..., 1}), as the root mean square
#' distance divided by the value expected for BAFs spread uniformly between
#' peaks. Values near 0 mean tight peaks at the expected positions; values near
#' (or above) 1 mean the BAFs are no better than noise for that copy number.
#'
#' @param baf Numeric vector of BAF values (typically heterozygous markers only).
#' @param cn Integer copy number (>= 1).
#'
#' @return Numeric scalar, or \code{NA} if \code{baf} is empty or \code{cn} is
#'   not a positive number.
#'
#' @keywords internal
baf_peak_dispersion <- function(baf, cn) {
  baf <- baf[is.finite(baf)]
  if (length(baf) == 0L || !is.finite(cn) || cn < 1) return(NA_real_)
  res <- abs(baf * cn - round(baf * cn)) / cn
  sqrt(mean(res^2)) / ((1 / cn) / sqrt(12))
}

#' Evidence that BAF peaks sit at the positions expected for a copy number
#'
#' Tests whether heterozygous BAF values are periodic with peaks at
#' \code{1/cn, ..., (cn - 1)/cn}, whatever their width. BAFs between
#' \code{1/(2 cn)} and \code{1 - 1/(2 cn)} (whole periods between the midpoints
#' next to the homozygous peaks) give \eqn{C = mean(\cos(2 \pi \cdot cn \cdot
#' baf))}: positive when the peaks are at the expected positions (lower, but
#' still positive, when they are wide), about 0 when there are no peaks, and
#' negative when the peaks sit between the expected positions. The returned
#' value is \eqn{C \sqrt{2n}}, approximately standard normal when there are no
#' peaks, so it grows with the number of BAFs \eqn{n}.
#'
#' Unlike \code{\link{baf_peak_dispersion}}, which is scaled by the distance
#' between peaks, this separates high copy numbers with wide peaks (peaks still
#' at the expected positions) from noisy data (no peaks, or peaks elsewhere).
#'
#' @param baf Numeric vector of BAF values.
#' @param cn Integer copy number.
#'
#' @return Numeric scalar, or \code{NA} when \code{cn < 2} (no heterozygous
#'   peaks expected) or fewer than 10 BAFs fall in the range used.
#'
#' @keywords internal
baf_peak_position_z <- function(baf, cn) {
  if (length(cn) != 1L || !is.finite(cn) || cn < 2) return(NA_real_)
  baf <- baf[is.finite(baf) & baf > 1 / (2 * cn) & baf < 1 - 1 / (2 * cn)]
  if (length(baf) < 10L) return(NA_real_)
  mean(cos(2 * pi * cn * baf)) * sqrt(2 * length(baf))
}

#' Copy-number call reliability per window
#'
#' Combines the HMM posterior with independent checks of the BAF and depth
#' evidence into a score meant to be read as the probability that the window's
#' copy-number call is correct.
#'
#' @details
#' \deqn{CN\_reliability = post\_max \times [s \cdot fit
#'   + (1 - s \cdot fit) \cdot z\_no\_baf\_scale \cdot depth]
#'   \times [1 - s (1 - agree)] \times sample\_baf \times depth\_fit}
#'
#' \describe{
#'   \item{\code{rel_baf_support} (\eqn{s})}{Share of the score that can rest
#'     on BAF: \code{min(1, n_het / het_ref)}. With no heterozygotes the score
#'     rests on depth alone and cannot exceed \code{z_no_baf_scale}.}
#'   \item{\code{rel_baf_agree}}{1 when the heterozygous BAFs fit the peaks of
#'     the called CN at least as well as those of any other CN in
#'     \code{cn_grid}. When another CN fits better it falls towards
#'     \code{conflict_prior} as the evidence
#'     \eqn{n (\log(disp_{call} / disp_{best}) - conflict\_margin)} grows, with \eqn{n} the number
#'     of heterozygous BAFs and \eqn{disp} their dispersion (see
#'     \code{\link{baf_peak_dispersion}}). BAFs are pooled over each run of
#'     consecutive windows with the same call within a chromosome, so a single
#'     noisy window has little effect.}
#'   \item{\code{rel_baf_fit}}{How well the window's heterozygous BAFs (inside
#'     \code{het_band}) resolve the peaks expected for the called CN (see
#'     \code{\link{baf_peak_dispersion}}): 1 up to \code{disp_ok}, falling
#'     linearly to 0 when the BAFs are no better than noise. Peaks get closer
#'     as CN grows, so the same BAF noise resolves them less well at high CN.
#'     Poorly resolved peaks are therefore not counted against the call:
#'     \eqn{s \cdot fit} is the share of the score resting on BAF, and the rest
#'     rests on depth.}
#'   \item{\code{rel_depth}}{Posterior probability of the called CN from the
#'     window's own z-score, with prior \code{mode_prior} on the sample's most
#'     common CN. A depth-only call that departs from the sample's baseline
#'     needs a clear depth shift to score high.}
#'   \item{\code{rel_sample_baf}}{Sample-level check of the baseline:
#'     \code{pnorm(zp - peak_z_ok)}, where \code{zp} is
#'     \code{\link{baf_peak_position_z}} on the BAFs of all well-supported
#'     windows called with the sample's most common CN. It is close to 1 when
#'     the BAF peaks sit at the positions expected for the baseline CN, even
#'     when wide (high ploidy), and close to 0 when the sample's BAF shows no
#'     peaks or peaks at other positions (messy data, or a wrong baseline
#'     ploidy). It multiplies every window of the sample. It is 1 when the
#'     baseline CN is 1 or there are too few BAFs to test.}
#'   \item{\code{rel_depth_fit}}{1 when the window's z is within
#'     \code{z_ok} standard deviations of the mean of the called state,
#'     decaying beyond that.}
#' }
#'
#' @param post_max Numeric vector. HMM posterior of the called state per window.
#' @param cn_call Integer vector. Called CN per window (\code{NA} allowed).
#' @param chr Vector. Chromosome of each window.
#' @param n_snps Numeric vector. Number of markers per window.
#' @param z Numeric vector. Mean z per window.
#' @param mu Named numeric vector of z means per CN state (names are the CN
#'   values), or \code{NULL}/\code{NA} when depth was not modelled.
#' @param sig Numeric. Standard deviation of the z emission.
#' @param cn_grid Integer vector of CN states considered by the HMM.
#' @param n_het Numeric vector. Number of heterozygous markers per window.
#' @param baf_list List of numeric vectors with the BAF values of each window,
#'   or \code{NULL} when BAF was not modelled.
#' @param z_no_baf_scale Numeric in [0,1]. Maximum score of a call supported by
#'   depth only.
#' @param conflict_prior Numeric. Score factor when BAF clearly prefers another
#'   CN than the one called.
#' @param conflict_scale Numeric. Scale of the decay towards
#'   \code{conflict_prior} as evidence for another CN grows.
#' @param conflict_margin Numeric. Minimum log ratio between the dispersion
#'   under the called CN and under the best-fitting CN before it counts as
#'   evidence against the call.
#' @param het_ref Numeric. Number of heterozygotes at which BAF support is full.
#' @param het_band Numeric vector of length 2. BAF interval used for the
#'   dispersion measure.
#' @param disp_ok Numeric. Dispersion up to which \code{rel_baf_fit} is 1.
#' @param peak_z_ok Numeric. Value of \code{\link{baf_peak_position_z}} at
#'   which \code{rel_sample_baf} is 0.5.
#' @param mode_prior Numeric. Prior probability of the sample's most common CN.
#' @param z_ok Numeric. Tolerated distance (in \code{sig}) between the window z
#'   and the mean of the called state.
#'
#' @return A data.frame with one row per window and columns
#'   \code{CN_reliability}, \code{rel_baf_support}, \code{rel_baf_agree},
#'   \code{rel_baf_fit}, \code{rel_depth}, \code{rel_sample_baf}, and
#'   \code{rel_depth_fit}.
#'
#' @importFrom stats dnorm pnorm
#' @keywords internal
cn_reliability_score <- function(post_max, cn_call, chr, n_snps, z,
                                 mu = NULL, sig = NA_real_, cn_grid,
                                 n_het = NULL, baf_list = NULL,
                                 z_no_baf_scale = 0.9,
                                 conflict_prior = 0.3, conflict_scale = 5,
                                 conflict_margin = 0.1,
                                 het_ref = 30, het_band = c(0.1, 0.9),
                                 disp_ok = 0.65, peak_z_ok = 3,
                                 mode_prior = 0.9, z_ok = 2.5) {
  W <- length(post_max)
  called <- !is.na(cn_call)
  col_call <- match(cn_call, cn_grid)

  # --- BAF support ---
  has_baf <- !is.null(baf_list)
  n_het <- if (is.null(n_het)) rep(0, W) else rep_len(n_het, W)
  n_het[!is.finite(n_het)] <- 0
  support <- if (has_baf) pmin(1, n_het / het_ref) else rep(0, W)

  agree <- rep(1, W)
  fit <- rep(1, W)
  sample_baf <- 1
  w_call <- tapply(n_snps[called], cn_call[called], sum)
  mode_cn <- if (length(w_call)) as.integer(names(w_call)[which.max(w_call)]) else NA_integer_
  if (has_baf) {
    het_baf <- lapply(baf_list, function(b) {
      b[is.finite(b) & b > het_band[1] & b < het_band[2]]
    })

    # evidence that another CN fits the BAF peaks better than `cn`
    cand <- cn_grid[cn_grid >= 1]
    agree_fun <- function(b, cn) {
      if (length(b) < 5L || length(cand) < 2L) return(1)
      disp_all <- vapply(cand, function(k) baf_peak_dispersion(b, k), numeric(1L))
      evid <- length(b) *
        (log(baf_peak_dispersion(b, cn) / min(disp_all)) - conflict_margin)
      if (!is.finite(evid) || evid <= 0) return(1)
      conflict_prior + (1 - conflict_prior) * exp(-evid / conflict_scale)
    }
    fit_fun <- function(b, cn) {
      if (length(b) < 5L) return(1)
      max(0, min(1, (1 - baf_peak_dispersion(b, cn)) / (1 - disp_ok)))
    }

    # --- BAF agreement: per run of equal calls within a chromosome ---
    same <- chr[-1] == chr[-W] & cn_call[-1] == cn_call[-W]
    run_id <- cumsum(c(TRUE, !(same %in% TRUE)))
    for (r in unique(run_id[called])) {
      idx <- which(run_id == r)
      agree[idx] <- agree_fun(unlist(het_baf[idx], use.names = FALSE), cn_call[idx[1]])
    }

    # --- BAF fit: dispersion around the peaks expected for the called CN ---
    fit <- vapply(seq_len(W), function(i) {
      if (!called[i]) return(1)
      fit_fun(het_baf[[i]], cn_call[i])
    }, numeric(1L))

    # --- sample-level BAF check: peaks at the positions of the baseline CN ---
    if (!is.na(mode_cn)) {
      idx <- which(called & cn_call == mode_cn & support >= 0.5)
      zp <- baf_peak_position_z(unlist(baf_list[idx], use.names = FALSE), mode_cn)
      if (is.finite(zp)) sample_baf <- pnorm(zp - peak_z_ok)
    }
  }

  # --- depth: prior-weighted z posterior of the called state, and outlier check ---
  depth <- rep(1, W)
  depth_fit <- rep(1, W)
  has_z <- !is.null(mu) && all(is.finite(mu)) && is.finite(sig) && sig > 0 &&
    !is.null(names(mu))
  if (has_z) {
    mu_grid <- mu[as.character(cn_grid)]
    ok_state <- is.finite(mu_grid)
    if (sum(ok_state) > 1 && !is.na(mode_cn)) {
      prior <- ifelse(cn_grid == mode_cn, mode_prior,
                      (1 - mode_prior) / max(1, sum(ok_state) - 1))
      prior[!ok_state] <- 0
      depth <- vapply(seq_len(W), function(i) {
        if (!called[i] || is.na(col_call[i]) || !is.finite(z[i])) return(1)
        ll <- dnorm(z[i], mu_grid, sig, log = TRUE)
        ll[!ok_state] <- -Inf
        p <- exp(ll - max(ll)) * prior
        p[col_call[i]] / sum(p)
      }, numeric(1L))
    }
    z_dev <- abs(z - mu_grid[col_call]) / sig
    depth_fit <- ifelse(!is.finite(z_dev) | z_dev <= z_ok, 1,
                        exp(-0.5 * (z_dev - z_ok)^2))
  }

  # BAF that cannot resolve the peaks of the called CN (wide peaks at high CN)
  # shifts the score to depth instead of counting against the call; BAF that
  # fits another CN better still counts against it, whatever the fit
  s_baf <- support * fit
  conflict <- 1 - support * (1 - agree)
  rel <- post_max * (s_baf + (1 - s_baf) * z_no_baf_scale * depth) *
    conflict * sample_baf * depth_fit
  rel[!called | !is.finite(rel)] <- NA_real_

  out <- data.frame(
    CN_reliability = rel,
    rel_baf_support = support,
    rel_baf_agree = agree,
    rel_baf_fit = fit,
    rel_depth = depth,
    rel_sample_baf = sample_baf,
    rel_depth_fit = depth_fit
  )
  out[!called, ] <- NA_real_
  out
}
