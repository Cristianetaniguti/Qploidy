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

#' Copy-number call reliability per window
#'
#' Combines the HMM posterior with independent checks of the BAF and depth
#' evidence into a score meant to be read as the probability that the window's
#' copy-number call is correct.
#'
#' @details
#' \deqn{CN\_reliability = post\_max \times [s \cdot agree \cdot fit
#'   + (1 - s) \cdot z\_no\_baf\_scale \cdot depth \cdot sample\_baf]
#'   \times depth\_fit}
#'
#' \describe{
#'   \item{\code{rel_baf_support} (\eqn{s})}{Share of the score that rests on
#'     BAF: \code{min(1, n_het / het_ref)}. With no heterozygotes the score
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
#'   \item{\code{rel_baf_fit}}{How tightly the heterozygous BAFs (inside
#'     \code{het_band}) sit on the peaks expected for the called CN (see
#'     \code{\link{baf_peak_dispersion}}): 1 up to \code{disp_ok}, falling
#'     linearly to 0 when the BAFs are no better than noise.}
#'   \item{\code{rel_depth}}{Posterior probability of the called CN from the
#'     window's own z-score, with prior \code{mode_prior} on the sample's most
#'     common CN. A depth-only call that departs from the sample's baseline
#'     needs a clear depth shift to score high.}
#'   \item{\code{rel_sample_baf}}{Sample-level check of the baseline: the
#'     agreement and fit terms computed once on the heterozygous BAFs of all
#'     well-supported windows called with the sample's most common CN. It
#'     lowers depth-only calls when the BAF of the rest of the genome does not
#'     back the baseline ploidy.}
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
#' @param mode_prior Numeric. Prior probability of the sample's most common CN.
#' @param z_ok Numeric. Tolerated distance (in \code{sig}) between the window z
#'   and the mean of the called state.
#'
#' @return A data.frame with one row per window and columns
#'   \code{CN_reliability}, \code{rel_baf_support}, \code{rel_baf_agree},
#'   \code{rel_baf_fit}, \code{rel_depth}, \code{rel_sample_baf}, and
#'   \code{rel_depth_fit}.
#'
#' @importFrom stats dnorm
#' @keywords internal
cn_reliability_score <- function(post_max, cn_call, chr, n_snps, z,
                                 mu = NULL, sig = NA_real_, cn_grid,
                                 n_het = NULL, baf_list = NULL,
                                 z_no_baf_scale = 0.9,
                                 conflict_prior = 0.3, conflict_scale = 5,
                                 conflict_margin = 0.1,
                                 het_ref = 30, het_band = c(0.1, 0.9),
                                 disp_ok = 0.65, mode_prior = 0.9, z_ok = 2.5) {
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

    # --- sample-level BAF check of the baseline (most common) CN ---
    if (!is.na(mode_cn)) {
      idx <- which(called & cn_call == mode_cn & support >= 0.5)
      b <- unlist(het_baf[idx], use.names = FALSE)
      sample_baf <- agree_fun(b, mode_cn) * fit_fun(b, mode_cn)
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

  rel <- post_max * (support * agree * fit +
    (1 - support) * z_no_baf_scale * depth * sample_baf) * depth_fit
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
