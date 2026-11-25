# Suppress R CMD check notes for dplyr/ggplot2 NSE column references
if (getRversion() >= "2.15.1") utils::globalVariables(c(
  "CN_call", "Sample", "Chr", "n_cn", "dom_cn", "sample_cn", "cell_type",
  "has_mixed", "has_aneuploid", "sample_type", "expected_cn", "called_frac",
  "Start", "End"
))


#'
#' Sets \code{CN_call}, \code{post_max}, \code{CN_reliability}, and all
#' \code{post_CN*} columns to \code{NA} for windows that fail any of the
#' supplied quality thresholds.  Masked calls are treated as missing by
#' downstream plotting and analysis functions.  The \code{by_marker} data
#' frame is also updated when present.
#'
#' @param hmm_CN An object of class \code{hmm_CN}.
#' @param min_CN_reliability Numeric \[0,1\]. Minimum \code{CN_reliability},
#'   the probability-like score that the call is correct (see the
#'   \code{CN reliability} section of \code{\link{hmm_estimate_CN}}).
#'   Default \code{0.5}. Calls supported by depth only score at most
#'   \code{z_no_baf_scale} (default 0.9), so use a threshold above that value,
#'   or \code{min_n_het}, to drop them. Results computed with Qploidy2 <= 1.25.1
#'   use a different, much lower scale (most calls below 0.3) and need to be
#'   re-estimated or filtered with a threshold chosen for that scale.
#' @param min_post_max Numeric \[0,1\]. Minimum raw HMM posterior probability.
#'   Use when you need a floor on the HMM's own confidence regardless of BAF.
#'   Default \code{NULL} (no filter).
#' @param min_w_baf Numeric \[0,1\]. Minimum BAF weight. Set to a positive
#'   value to exclude windows where BAF evidence is absent or negligible.
#'   Default \code{NULL} (no filter).
#' @param min_n_snps Integer. Minimum number of SNPs per window.  Windows
#'   with very few markers produce noisy z-score and BAF estimates.
#'   Default \code{NULL} (no filter).
#' @param min_n_het Integer. Minimum number of heterozygous markers per window.
#'   A finer control than \code{min_w_baf}: excludes windows where the BAF
#'   weight is non-zero but only a handful of hets drive it.
#'   Default \code{NULL} (no filter).
#' @param min_window_size Numeric. Minimum genomic window span in base pairs.
#'   Very short windows can reflect assembly gaps or edge artefacts.
#'   Default \code{NULL} (no filter).
#' @param max_CN_call Integer. Maximum CN call to retain.  Extreme values
#'   (e.g., > 8 in most polyploid contexts) are often noise rather than
#'   genuine amplifications.  Default \code{NULL} (no filter).
#' @param min_mean_reliability Numeric \[0,1\]. Minimum mean
#'   \code{CN_reliability} of a sample. All windows of samples whose mean is
#'   lower are masked, including the windows that pass the other thresholds.
#'   Use it to drop samples with a wrong baseline ploidy or messy BAF, whose
#'   remaining calls are not trustworthy either (see also
#'   \code{$low_reliability} in \code{\link{count_types}}). The mean is taken
#'   over the sample's windows in the input object, before any masking done by
#'   this call, and ignores windows with missing reliability (e.g. masked by an
#'   earlier \code{filter_hmm_CN()} call). Samples without any reliability
#'   value are not masked by this filter. Default \code{NULL} (no filter).
#'
#' @return A modified object of class \code{hmm_CN} with \code{NA} substituted
#'   in \code{by_window} (and \code{by_marker} when present) for all windows
#'   that fail at least one threshold.
#'
#' @examples
#' \dontrun{
#' # Mask any window without BAF support and with low overall reliability
#' filtered <- filter_hmm_CN(hmm_CN,
#'                           min_CN_reliability = 0.5,
#'                           min_w_baf          = 0.05,
#'                           min_n_snps         = 20L)
#'
#' # Also drop every call of samples with mean reliability below 0.6
#' filtered <- filter_hmm_CN(hmm_CN, min_mean_reliability = 0.6)
#' }
#'
#' @export
filter_hmm_CN <- function(hmm_CN,
                          min_CN_reliability = 0.5,
                          min_post_max       = NULL,
                          min_w_baf          = NULL,
                          min_n_snps         = NULL,
                          min_n_het          = NULL,
                          min_window_size    = NULL,
                          max_CN_call        = NULL,
                          min_mean_reliability = NULL) {

  stopifnot(inherits(hmm_CN, "hmm_CN"))
  if (!is.null(min_mean_reliability) &&
        (!is.numeric(min_mean_reliability) ||
           length(min_mean_reliability) != 1L ||
           is.na(min_mean_reliability) || min_mean_reliability < 0 ||
           min_mean_reliability > 1)) {
    stop("`min_mean_reliability` must be NULL or a single number between 0 and 1.")
  }
  bw <- hmm_CN$by_window

  # ---- samples with low mean reliability (before this call's masking) ----
  low_samples <- character(0)
  if (!is.null(min_mean_reliability)) {
    if ("CN_reliability" %in% names(bw)) {
      ok <- !is.na(bw$CN_reliability)
      mean_rel <- tapply(bw$CN_reliability[ok], as.character(bw$Sample[ok]), mean)
      low_samples <- names(mean_rel)[mean_rel < min_mean_reliability]
    } else {
      warning("`by_window` has no `CN_reliability` column; ",
              "`min_mean_reliability` is ignored.")
    }
  }

  # ---- build failure mask (TRUE = window fails >= 1 criterion) ----
  fail <- rep(FALSE, nrow(bw))

  if (!is.null(min_CN_reliability) && "CN_reliability" %in% names(bw))
    fail <- fail | is.na(bw$CN_reliability) | bw$CN_reliability < min_CN_reliability

  if (!is.null(min_post_max) && "post_max" %in% names(bw))
    fail <- fail | is.na(bw$post_max) | bw$post_max < min_post_max

  if (!is.null(min_w_baf) && "w_baf" %in% names(bw))
    fail <- fail | is.na(bw$w_baf) | bw$w_baf < min_w_baf

  if (!is.null(min_n_snps) && "n_snps" %in% names(bw))
    fail <- fail | is.na(bw$n_snps) | bw$n_snps < as.integer(min_n_snps)

  if (!is.null(min_n_het) && "n_het" %in% names(bw))
    fail <- fail | is.na(bw$n_het) | bw$n_het < as.integer(min_n_het)

  if (!is.null(min_window_size)) {
    win_size <- as.numeric(bw$End) - as.numeric(bw$Start)
    fail <- fail | is.na(win_size) | win_size < min_window_size
  }

  if (!is.null(max_CN_call) && "CN_call" %in% names(bw))
    fail <- fail | (!is.na(bw$CN_call) & bw$CN_call > as.integer(max_CN_call))

  if (length(low_samples) > 0) {
    message(sprintf(
      "%d of %d samples with mean CN_reliability < %s: all their windows masked.",
      length(low_samples), length(unique(bw$Sample)),
      format(min_mean_reliability)))
    fail <- fail | as.character(bw$Sample) %in% low_samples
  }

  if (!any(fail)) {
    message("No windows failed the thresholds; hmm_CN returned unchanged.")
    return(hmm_CN)
  }

  message(sprintf("%d of %d windows (%.1f%%) masked.",
                  sum(fail), nrow(bw), 100 * mean(fail)))

  # ---- mask by_window ----
  post_cols  <- grep("^post_CN", names(bw), value = TRUE)
  rel_cols   <- grep("^rel_", names(bw), value = TRUE)
  cols_to_na <- intersect(c("CN_call", "post_max", "CN_reliability", rel_cols, post_cols), names(bw))
  bw[fail, cols_to_na] <- NA
  hmm_CN$by_window <- bw

  # ---- propagate to by_marker ----
  if (!is.null(hmm_CN$by_marker) && ".__w__" %in% names(hmm_CN$by_marker)) {
    bm <- hmm_CN$by_marker
    # composite key: Sample + Chr + WindowID avoids collisions across samples
    bw_key  <- paste(bw$Sample,       bw$Chr, bw$WindowID,    sep = "|||")
    bm_key  <- paste(bm$SampleName,   bm$Chr, bm[[".__w__"]], sep = "|||")
    bm_fail <- bm_key %in% bw_key[fail]
    marker_cols <- intersect(c("CN_call", "post_max", "CN_reliability", "w_baf"), names(bm))
    bm[bm_fail, marker_cols] <- NA
    hmm_CN$by_marker <- bm
  }

  hmm_CN
}


#' Count and classify samples by ploidy category
#'
#' Classifies every sample in an \code{hmm_CN} object as euploid, aneuploid,
#' or segmental aneuploidy, prints a summary table, and returns a list of
#' sample-ID vectors for each (sample-level CN, category) combination.
#'
#' Definitions used:
#' \describe{
#'   \item{euploid}{All chromosomes carry the same CN as the sample-wide mode CN.}
#'   \item{aneuploid}{At least one chromosome has a different but uniform CN
#'     (whole-chromosome aneuploidy); no within-chromosome mixed CN.}
#'   \item{segmental}{At least one chromosome has windows with mixed CN
#'     (segmental/partial aneuploidy).}
#' }
#'
#' @param hmm_CN  An object of class \code{hmm_CN}.
#' @param chromosomes  Optional character vector. If supplied, only these
#'   chromosomes are used for classification.
#' @param samplesID  Optional character vector of sample IDs. If supplied,
#'   only these samples are used for classification.
#' @param sex_system Character or \code{NULL}. Sex-determination system:
#'   \code{"none"}, \code{"XY"}, \code{"ZW"}, \code{"X0"}, or
#'   \code{"haplodiploid"} (see \code{\link{karyotype_notation}}). When
#'   \code{NULL} (default), the value stored in the \code{hmm_CN}
#'   \code{params} is used, falling back to \code{"none"}. When set, sex
#'   chromosomes are compared to the copy number expected for the sample's
#'   inferred sex complement instead of the sample ploidy, so e.g. a single X
#'   in an XY male is not counted as aneuploidy, and they are excluded from
#'   the sample-level CN.
#' @param sex_chr Named list mapping sex-chromosome groups to chromosome IDs,
#'   e.g. \code{list(X = "ChrX", Y = "ChrY", PAR = "ChrX_PAR")} (see
#'   \code{\link{karyotype_notation}} for the allowed names per system). When
#'   \code{NULL} (default), the value stored in the \code{hmm_CN}
#'   \code{params} is used if its \code{sex_system} matches.
#' @param min_mean_reliability Numeric in \code{[0, 1]}. Samples whose mean
#'   \code{CN_reliability} over the windows used is lower than this value are
#'   listed in \code{$low_reliability}. Default \code{0.5}.
#' @param min_called_fraction Numeric in \code{[0, 1]}. Chromosomes where less
#'   than this fraction of the span (sum of \code{End - Start + 1} over the
#'   sample's windows on that chromosome) has a CN call, e.g. because most
#'   windows were masked by \code{\link{filter_hmm_CN}}, are left unclassified:
#'   they do not make a sample euploid, aneuploid or segmental. The sample is
#'   classified from its other chromosomes, and is left out when none has
#'   enough calls. The sample-level CN still uses every called window.
#'   Default \code{0.5}; \code{0} uses whatever calls remain (previous
#'   behaviour).
#'
#' @return Invisibly returns a named list.  The top-level names are
#'   \code{"euploid"}, \code{"aneuploid"}, and \code{"segmental"}, each
#'   containing the sample IDs of that type.  A nested element \code{$by_cn}
#'   further splits those vectors by sample-level CN
#'   (e.g. \code{result$by_cn[["2x"]]$euploid}). \code{$low_reliability}
#'   holds the IDs of the classified samples whose mean \code{CN_reliability}
#'   is below \code{min_mean_reliability}; their count is printed. These
#'   samples stay in their type; the flag only marks their calls as ones to
#'   inspect. The mean uses the windows left after the \code{chromosomes} and
#'   \code{samplesID} filters and ignores windows with missing reliability
#'   (e.g. masked by \code{\link{filter_hmm_CN}}). It is empty when
#'   \code{by_window} has no \code{CN_reliability} column. When
#'   \code{sex_system} is set,
#'   \code{$sex} is a \code{data.frame} with \code{Sample}, \code{Sex},
#'   \code{SexChr}, \code{SexChrConsistent}, \code{SexHetCN} (estimated Y/W
#'   copies), and \code{SexHetScore} (Y/W depth score, e.g.
#'   \code{"5/9"}; see \code{sex_min_depth} in \code{\link{hmm_estimate_CN}})
#'   per sample (see \code{\link{karyotype_notation}}). Samples with
#'   \code{SexChr == "?"} or \code{SexChrConsistent == FALSE} have
#'   sex-chromosome evidence that disagrees (e.g. Y present by depth but
#'   PAR == X) and should be inspected; their count is printed. For samples
#'   with \code{SexChr == "?"}, sex chromosomes are not compared with an
#'   expected CN, so they do not make the sample aneuploid; only mixed CN
#'   within a chromosome (segmental) is counted.
#'
#' @importFrom dplyr group_by summarise mutate left_join n_distinct
#' @export
count_types <- function(hmm_CN, chromosomes = NULL, samplesID = NULL,
                        sex_system = NULL,
                        sex_chr = NULL,
                        min_mean_reliability = 0.5,
                        min_called_fraction = 0.5) {

  stopifnot(inherits(hmm_CN, "hmm_CN"))
  if (!is.numeric(min_mean_reliability) || length(min_mean_reliability) != 1L ||
        is.na(min_mean_reliability) || min_mean_reliability < 0 ||
        min_mean_reliability > 1) {
    stop("`min_mean_reliability` must be a single number between 0 and 1.")
  }
  .check_min_called_fraction(min_called_fraction)
  sex <- .resolve_sex_args(hmm_CN, sex_system, sex_chr)
  sex_system <- sex$sex_system
  sex_chr    <- sex$sex_chr
  bw <- hmm_CN$by_window

  if (!is.null(chromosomes))
    bw <- bw[bw$Chr %in% chromosomes, ]
  if (!is.null(samplesID))
    bw <- bw[bw$Sample %in% samplesID, ]
  if (nrow(bw) == 0) stop("No data remaining after chromosome/sample filter.")

  # NA-safe mode: ignores NA values; returns NA_integer_ when all values are NA
  .mode <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) return(NA_integer_)
    tt <- table(x); as.integer(names(tt)[which.max(tt)])
  }

  sample_cn_df <- bw %>%
    group_by(Sample) %>%
    summarise(sample_cn = .mode(CN_call), .groups = "drop") %>%
    filter(!is.na(sample_cn))

  # Chromosomes mostly without calls (e.g. masked by filter_hmm_CN()) are left
  # unclassified, so they don't take the CN of the small part that remains
  has_pos <- all(c("Start", "End") %in% names(bw))
  cell_df <- bw %>%
    group_by(Sample, Chr) %>%
    summarise(n_cn = n_distinct(CN_call, na.rm = TRUE), dom_cn = .mode(CN_call),
              called_frac = if (has_pos) .called_fraction(CN_call, Start, End)
                            else .called_fraction(CN_call),
              .groups = "drop") %>%
    filter(!is.na(dom_cn), called_frac >= min_called_fraction)

  sex_df <- NULL
  if (sex_system == "none") {
    cell_df <- cell_df %>%
      left_join(sample_cn_df, by = "Sample") %>%
      mutate(expected_cn = sample_cn)
  } else {
    # karyotype_notation() infers sex and expected CN per chromosome. Feed it the
    # same marker-level calls it uses on an hmm_CN, so modes (ploidy, X, PAR) are
    # counted per marker and Sex/SexChr match karyotype_notation(hmm_CN)
    kn_cols <- c("SampleName", "Chr", "Position", "CN_call")
    bm <- hmm_CN$by_marker
    kn_df <- NULL
    if (!is.null(bm) && all(kn_cols %in% names(bm))) {
      bm <- as.data.frame(bm)[, kn_cols]   # also handles data.table/tibble
      bm$SampleName <- as.character(bm$SampleName)
      bm$Chr <- as.character(bm$Chr)
      kn_df <- bm[bm$SampleName %in% unique(bw$Sample) &
                    bm$Chr %in% unique(as.character(bw$Chr)), ]
    }
    # Samples missing from by_marker (or no by_marker): one pseudo-marker per
    # SNP of each window
    bw_ok <- bw[!is.na(bw$CN_call) &
                  !bw$Sample %in% if (is.null(kn_df)) character(0) else kn_df$SampleName, ]
    if (nrow(bw_ok) > 0) {
      reps <- if ("n_snps" %in% names(bw_ok))
        pmax(1L, dplyr::coalesce(as.integer(bw_ok$n_snps), 1L)) else 1L
      idx <- rep(seq_len(nrow(bw_ok)), reps)
      kn_df <- rbind(kn_df, data.frame(
        SampleName = as.character(bw_ok$Sample[idx]), Chr = as.character(bw_ok$Chr[idx]),
        Position = bw_ok$Start[idx], CN_call = bw_ok$CN_call[idx],
        stringsAsFactors = FALSE))
    }
    kn <- karyotype_notation(
      kn_df,
      sex_system = sex_system, sex_chr = sex_chr,
      sex_het_depth = if (.het_depth_applies(sex_system, sex_chr)) .het_depth_table(hmm_CN))
    sample_cn_df <- unique(data.frame(Sample = kn$SampleName, sample_cn = as.integer(kn$Ploidy)))
    sample_cn_df <- sample_cn_df[!is.na(sample_cn_df$sample_cn), ]
    exp_df <- data.frame(Sample = kn$SampleName, Chr = kn$ChrID,
                         expected_cn = kn$ExpectedCN, stringsAsFactors = FALSE)
    # Unresolved complement (SexChr "?"): the expected sex-chromosome CNs are a
    # guess, so these are not counted as whole-chromosome aneuploidy; the sample
    # is only flagged in $sex (mixed CN within a chromosome still counts)
    unresolved_sex <- kn$SexChr %in% "?" & kn$ChrType != "autosome"
    exp_df$expected_cn[unresolved_sex] <- NA_integer_
    cell_df <- cell_df %>%
      left_join(sample_cn_df, by = "Sample") %>%
      left_join(exp_df, by = c("Sample", "Chr")) %>%
      # Sex chromosomes of unknown complement are compared to themselves (not flagged)
      mutate(expected_cn = dplyr::coalesce(as.integer(expected_cn), as.integer(dom_cn)))
    sex_df <- unique(data.frame(Sample = kn$SampleName, Sex = kn$Sex, SexChr = kn$SexChr,
                                SexChrConsistent = kn$SexChrConsistent,
                                SexHetCN = kn$SexHetCN, SexHetScore = kn$SexHetScore,
                                stringsAsFactors = FALSE))
  }

  cell_df <- cell_df %>%
    mutate(cell_type = ifelse(n_cn > 1, "mixed",
                       ifelse(dom_cn == expected_cn, "euploid_chr", "aneuploid_chr")))

  sample_class <- cell_df %>%
    group_by(Sample, sample_cn) %>%
    summarise(
      has_mixed     = any(cell_type == "mixed"),
      has_aneuploid = any(cell_type == "aneuploid_chr"),
      .groups = "drop"
    ) %>%
    mutate(
      sample_type = ifelse(has_mixed, "segmental",
                    ifelse(has_aneuploid, "aneuploid", "euploid"))
    )

  # ---- samples with low mean CN reliability ----
  low_rel <- character(0)
  if ("CN_reliability" %in% names(bw)) {
    ok <- !is.na(bw$CN_reliability) & bw$Sample %in% sample_class$Sample
    mean_rel <- tapply(bw$CN_reliability[ok], as.character(bw$Sample[ok]), mean)
    is_low <- sample_class$Sample[
      as.character(sample_class$Sample) %in%
        names(mean_rel)[mean_rel < min_mean_reliability]
    ]
    low_rel <- as.character(is_low)
  }

  # ---- build and return classified object ----
  all_cns <- sort(unique(sample_class$sample_cn))
  result <- list(
    euploid   = sample_class$Sample[sample_class$sample_type == "euploid"],
    aneuploid = sample_class$Sample[sample_class$sample_type == "aneuploid"],
    segmental = sample_class$Sample[sample_class$sample_type == "segmental"],
    by_cn     = setNames(lapply(all_cns, function(cn) {
      sub <- sample_class[sample_class$sample_cn == cn, ]
      list(
        euploid   = sub$Sample[sub$sample_type == "euploid"],
        aneuploid = sub$Sample[sub$sample_type == "aneuploid"],
        segmental = sub$Sample[sub$sample_type == "segmental"]
      )
    }), ifelse(all_cns == 1L, "1x or inbred", paste0(all_cns, "x"))),
    low_reliability = low_rel,
    .summary  = sample_class   # stored for print.count_types; not intended for direct use
  )
  attr(result, "min_mean_reliability") <- min_mean_reliability
  if (!is.null(sex_df)) result$sex <- sex_df[sex_df$Sample %in% sample_class$Sample, ]
  class(result) <- "count_types"
  result
}


#' Print method for count_types objects
#'
#' Displays the sample classification summary table produced by
#' \code{\link{count_types}}.
#'
#' @param x  A \code{count_types} object.
#' @param ... Ignored.
#'
#' @method print count_types
#' @export
print.count_types <- function(x, ...) {
  sample_class <- x$.summary
  all_cns   <- sort(unique(sample_class$sample_cn))
  all_types <- c("euploid", "aneuploid", "segmental")
  totals    <- c(euploid = 0L, aneuploid = 0L, segmental = 0L)

  cat("\nSample classification summary\n")
  cat(strrep("=", 52), "\n", sep = "")
  for (cn in all_cns) {
    sub <- sample_class[sample_class$sample_cn == cn, ]
    cn_label <- if (cn == 1L) "1x or inbred" else paste0(cn, "x")
    cat(sprintf("  %s  (n = %d)\n", cn_label, nrow(sub)))
    for (tp in all_types) {
      n <- sum(sub$sample_type == tp)
      if (n > 0) {
        cat(sprintf("    %-22s  %d\n", paste0(cn_label, " - ", tp), n))
        totals[tp] <- totals[tp] + n
      }
    }
  }
  cat(strrep("-", 52), "\n", sep = "")
  cat(sprintf("  Total euploid              %d\n", totals["euploid"]))
  cat(sprintf("  Total aneuploid            %d\n", totals["aneuploid"]))
  cat(sprintf("  Total segmental aneuploidy %d\n", totals["segmental"]))
  cat(sprintf("  Grand total                %d\n", nrow(sample_class)))
  if (!is.null(x$sex)) {
    sx <- table(factor(ifelse(is.na(x$sex$Sex), "unknown", x$sex$Sex),
                       levels = c("female", "male", "?", "unknown")))
    cat(sprintf("  Sex: female %d | male %d | ? %d | unknown %d\n",
                sx[["female"]], sx[["male"]], sx[["?"]], sx[["unknown"]]))
    n_check <- sum(x$sex$SexChr %in% "?" | x$sex$SexChrConsistent %in% FALSE)
    if (n_check > 0)
      cat(sprintf("  Sex chromosomes to check: %d (see $sex)\n", n_check))
  }
  if (length(x$low_reliability) > 0) {
    cat(sprintf(
      "  Low CN reliability samples: %d (mean < %s; see $low_reliability)\n",
      length(x$low_reliability),
      format(attr(x, "min_mean_reliability"))
    ))
  }
  cat(strrep("=", 52), "\n\n", sep = "")
  invisible(x)
}

