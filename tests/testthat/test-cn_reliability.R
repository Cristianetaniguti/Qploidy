het_bafs <- function(n, cn, sd = 0.03) {
  dose <- sample.int(cn - 1, n, replace = TRUE)
  pmin(1, pmax(0, dose / cn + rnorm(n, 0, sd)))
}

score <- function(cn_call, bafs = NULL, z = rep(0, length(cn_call)),
                  n_het = lengths(bafs), post_max = rep(1, length(cn_call)),
                  mu = c("2" = -0.5, "3" = -0.25, "4" = 0, "5" = 0.25),
                  sig = 0.05, ...) {
  cn_reliability_score(
    post_max = post_max, cn_call = cn_call,
    chr = rep("Chr1", length(cn_call)), n_snps = rep(500, length(cn_call)),
    z = z, mu = mu, sig = sig, cn_grid = 2:5,
    n_het = n_het, baf_list = bafs, ...
  )
}

test_that("baf_peak_dispersion separates tight peaks from noise", {
  set.seed(1)
  tight <- het_bafs(500, 4, sd = 0.02)
  expect_lt(baf_peak_dispersion(tight, 4), 0.5)
  # tetraploid peaks at 0.25/0.75 do not fit a triploid
  expect_gt(baf_peak_dispersion(tight, 3), 0.8)
  expect_equal(baf_peak_dispersion(runif(5000, 0.1, 0.9), 4), 1, tolerance = 0.05)
  expect_true(is.na(baf_peak_dispersion(numeric(0), 4)))
  expect_true(is.na(baf_peak_dispersion(tight, NA)))
})

test_that("supported, agreeing calls score close to 1", {
  set.seed(2)
  bafs <- replicate(4, het_bafs(200, 4), simplify = FALSE)
  r <- score(rep(4L, 4), bafs)
  expect_named(r, c("CN_reliability", "rel_baf_support", "rel_baf_agree",
                    "rel_baf_fit", "rel_depth", "rel_sample_baf", "rel_depth_fit"))
  expect_true(all(r$CN_reliability > 0.95 & r$CN_reliability <= 1))
  expect_equal(r$rel_baf_agree, rep(1, 4))
  # post_max scales the score
  r_half <- score(rep(4L, 4), bafs, post_max = rep(0.5, 4))
  expect_equal(r_half$CN_reliability, r$CN_reliability / 2)
})

test_that("depth-only calls are capped by z_no_baf_scale", {
  set.seed(3)
  bafs <- c(replicate(3, het_bafs(200, 4), simplify = FALSE), list(numeric(0)))
  r <- score(rep(4L, 4), bafs)
  expect_equal(r$rel_baf_support[4], 0)
  expect_lte(r$CN_reliability[4], 0.9)
  expect_gt(r$CN_reliability[4], 0.8)
  expect_lte(score(rep(4L, 4), bafs, z_no_baf_scale = 0.5)$CN_reliability[4], 0.5)

  # no BAF modelled at all (z_only): every window is depth-only
  r_z <- score(rep(4L, 4), bafs = NULL, n_het = NULL)
  expect_true(all(r_z$CN_reliability <= 0.9))
})

test_that("a depth-only departure from the baseline needs a clear z shift", {
  set.seed(4)
  bafs <- c(replicate(5, het_bafs(200, 4), simplify = FALSE), list(numeric(0)))
  cn <- c(rep(4L, 5), 5L)
  mu <- c("2" = -0.5, "3" = -0.25, "4" = 0, "5" = 0.25)
  # z between the CN4 and CN5 means: weak evidence for the gain
  weak <- score(cn, bafs, z = c(rep(0, 5), 0.15), mu = mu, sig = 0.1)
  # states 5 sigma apart and z on the CN5 mean: clear evidence
  clear <- score(cn, bafs, z = c(rep(0, 5), 0.25), mu = mu, sig = 0.05)
  expect_lt(weak$CN_reliability[6], 0.3)
  expect_gt(clear$CN_reliability[6], 0.8)
  expect_lte(clear$CN_reliability[6], 0.9)
})

test_that("calls contradicted by BAF score at most the conflict prior", {
  set.seed(5)
  bafs <- replicate(5, het_bafs(200, 4), simplify = FALSE)
  # windows 4-5 called CN3 although their BAF shows tetraploid peaks; CN4 is
  # the sample's baseline (most windows)
  r <- score(c(4L, 4L, 4L, 3L, 3L), bafs, z = c(0, 0, 0, -0.25, -0.25))
  expect_equal(r$rel_baf_agree[1:3], c(1, 1, 1))
  expect_equal(r$rel_baf_agree[4:5], c(0.3, 0.3), tolerance = 1e-3)
  expect_true(all(r$CN_reliability[4:5] <= 0.3))
  expect_true(all(r$CN_reliability[1:3] > 0.95))
})

test_that("dispersed BAF lowers the score, more so when it is pure noise", {
  set.seed(6)
  clean <- score(rep(4L, 4), replicate(4, het_bafs(300, 4, 0.03), simplify = FALSE))
  mild <- score(rep(4L, 4), replicate(4, het_bafs(300, 4, 0.07), simplify = FALSE))
  noise <- score(rep(4L, 4), replicate(4, runif(300, 0.1, 0.9), simplify = FALSE))
  expect_gt(mean(clean$CN_reliability), mean(mild$CN_reliability))
  expect_gt(mean(mild$CN_reliability), 0.4)
  expect_lt(mean(noise$CN_reliability), 0.1)
  expect_lt(noise$rel_sample_baf[1], 0.05)
})

test_that("baf_peak_position_z separates wide peaks in place from noise", {
  set.seed(11)
  wide6 <- het_bafs(5000, 6, sd = 0.06)
  # peaks too wide to resolve by dispersion, but at the expected positions
  expect_gt(baf_peak_position_z(wide6, 6), 5)
  expect_gt(baf_peak_dispersion(wide6, 6), 0.9)
  expect_lt(abs(baf_peak_position_z(runif(2000), 6)), 4)
  # tetraploid peaks are not at the positions of CN 6 or CN 3
  tetra <- het_bafs(2000, 4, sd = 0.03)
  expect_lt(baf_peak_position_z(tetra, 6), 3)
  expect_lt(baf_peak_position_z(tetra, 3), 0)
  expect_true(is.na(baf_peak_position_z(wide6, 1)))
  expect_true(is.na(baf_peak_position_z(numeric(0), 4)))
})

test_that("high ploidy with wide BAF peaks keeps a high score", {
  set.seed(12)
  mu <- c("4" = -0.4, "5" = -0.2, "6" = 0, "7" = 0.2)
  bafs <- replicate(10, het_bafs(500, 6, sd = 0.06), simplify = FALSE)
  r <- cn_reliability_score(
    post_max = rep(1, 10), cn_call = rep(6L, 10), chr = rep("Chr1", 10),
    n_snps = rep(800, 10), z = rep(0, 10), mu = mu, sig = 0.05, cn_grid = 4:7,
    n_het = lengths(bafs), baf_list = bafs
  )
  expect_gt(r$rel_sample_baf[1], 0.9)
  expect_true(all(r$rel_baf_fit < 0.5))
  # rests mostly on depth: close to, and at most about, z_no_baf_scale
  expect_true(all(r$CN_reliability > 0.8))

  # the same sample with BAF that shows no peaks scores close to 0
  noise <- replicate(10, runif(500, 0.05, 0.95), simplify = FALSE)
  r_noise <- cn_reliability_score(
    post_max = rep(1, 10), cn_call = rep(6L, 10), chr = rep("Chr1", 10),
    n_snps = rep(800, 10), z = rep(0, 10), mu = mu, sig = 0.05, cn_grid = 4:7,
    n_het = lengths(noise), baf_list = noise
  )
  expect_true(all(r_noise$CN_reliability < 0.1))
})

test_that("a baseline not backed by BAF lowers depth-only windows too", {
  set.seed(7)
  # all windows called CN2 but the BAF shows tetraploid peaks
  bafs <- c(replicate(4, het_bafs(200, 4), simplify = FALSE), list(numeric(0)))
  r <- score(rep(2L, 5), bafs, z = rep(-0.5, 5))
  expect_lt(r$rel_sample_baf[1], 0.35)
  expect_lt(r$CN_reliability[5], 0.35)
})

test_that("z far from the called state lowers the score", {
  set.seed(8)
  bafs <- replicate(4, het_bafs(200, 4), simplify = FALSE)
  # single state: no alternative CN, only the depth-fit check applies
  r <- cn_reliability_score(
    post_max = rep(1, 4), cn_call = rep(4L, 4), chr = rep("Chr1", 4),
    n_snps = rep(500, 4), z = c(0, 0, 0, -0.4), mu = c("4" = 0), sig = 0.1,
    cn_grid = 4L, n_het = lengths(bafs), baf_list = bafs
  )
  expect_equal(r$rel_depth_fit[1:3], rep(1, 3))
  expect_lt(r$rel_depth_fit[4], 0.5)
  expect_lt(r$CN_reliability[4], r$CN_reliability[1])
})

test_that("missing calls give NA and depth is skipped when not modelled", {
  set.seed(9)
  bafs <- replicate(3, het_bafs(200, 4), simplify = FALSE)
  r <- score(c(4L, NA, 4L), bafs)
  expect_true(all(is.na(r[2, ])))
  expect_false(anyNA(r[c(1, 3), ]))
  # baf_only: mu not available
  r_b <- score(rep(4L, 3), bafs, mu = NULL)
  expect_equal(r_b$rel_depth, rep(1, 3))
  expect_equal(r_b$rel_depth_fit, rep(1, 3))
})

test_that("summarize_cn_mode reports mean and minimum CN_reliability", {
  bw <- data.frame(
    Sample = "S1", Chr = rep(c("Chr1", "Chr2", "Chr3"), each = 3),
    Start = rep(c(1, 101, 201), 3), End = rep(c(100, 200, 300), 3),
    CN_call = c(4, 4, 4, 5, 5, 4, NA, NA, NA),
    CN_reliability = c(0.99, 0.98, 0.97, 0.9, NA, 0.3, NA, NA, NA),
    post_max = 1
  )
  by_chr <- summarize_cn_mode(bw, level = "chromosome")
  expect_named(by_chr, c("Sample", "Chr", "CN_mode", "mean_CN_reliability",
                         "min_CN_reliability", "n_windows", "called_fraction"))
  expect_equal(by_chr$CN_mode, c(4, 5, NA))
  # missing reliabilities are ignored; all missing gives NA
  expect_equal(by_chr$mean_CN_reliability, c(0.98, 0.6, NA))
  expect_equal(by_chr$min_CN_reliability, c(0.97, 0.3, NA))

  by_sample <- summarize_cn_mode(bw, level = "sample")
  expect_named(by_sample, c("Sample", "CN_mode", "mean_CN_reliability",
                            "min_CN_reliability", "n_windows", "called_fraction"))
  expect_equal(by_sample$mean_CN_reliability, mean(bw$CN_reliability, na.rm = TRUE))
  expect_equal(by_sample$min_CN_reliability, 0.3)

  by_arm <- summarize_cn_mode(bw, level = "chromosome-arm",
                              centromeres = c(Chr1 = 150, Chr2 = 150, Chr3 = 150))
  expect_equal(by_arm$min_CN_reliability[1:2], c(0.99, 0.97))

  # a custom column, and data without a reliability column
  bw$score <- bw$CN_reliability / 2
  expect_equal(summarize_cn_mode(bw, level = "sample", rel_col = "score")$min_CN_reliability,
               0.15)
  no_rel <- summarize_cn_mode(bw[, c("Sample", "Chr", "Start", "End", "CN_call")])
  expect_true(is.na(no_rel$mean_CN_reliability) && is.na(no_rel$min_CN_reliability))

  # post_col is deprecated and ignored
  expect_warning(dep <- summarize_cn_mode(bw, post_col = "post_max"), "deprecated")
  expect_false("mean_max_prob" %in% names(dep))
  expect_equal(dep, by_sample)
})

test_that("summarize_cn_mode does not extend a partly masked chromosome's CN", {
  # Chr1: a small CN 6 window (100 bp) kept, the CN 4 rest (900 bp) masked
  # Chr2: one small window masked, the rest called
  bw <- data.frame(
    Sample = "S1", Chr = rep(c("Chr1", "Chr2"), each = 4),
    Start = rep(c(1, 101, 401, 701), 2), End = rep(c(100, 400, 700, 1000), 2),
    CN_call = c(6, NA, NA, NA, NA, 4, 4, 4),
    CN_reliability = c(0.95, NA, NA, NA, NA, 0.9, 0.9, 0.9)
  )
  hmm <- structure(list(by_window = bw), class = "hmm_CN")

  by_chr <- summarize_cn_mode(hmm, level = "chromosome")
  expect_equal(by_chr$called_fraction, c(0.1, 0.9))
  expect_equal(by_chr$CN_mode, c(NA, 4))
  expect_equal(by_chr$n_windows, c(4L, 4L))

  # the threshold is adjustable; 0 keeps the mode of the remaining calls
  expect_equal(summarize_cn_mode(hmm, level = "chromosome",
                                 min_called_fraction = 0)$CN_mode, c(6, 4))
  expect_equal(summarize_cn_mode(hmm, level = "chromosome",
                                 min_called_fraction = 0.95)$CN_mode,
               c(NA_real_, NA_real_))
  expect_error(summarize_cn_mode(hmm, min_called_fraction = 2), "between 0 and 1")

  # whole-sample level: 1000 of 2000 bp called
  by_sample <- summarize_cn_mode(hmm, level = "sample")
  expect_equal(by_sample$called_fraction, 0.5)
  expect_equal(by_sample$CN_mode, 4)

  # export_mappoly() follows the same rule
  mp <- export_mappoly(hmm)
  expect_true(is.na(mp["S1", "Chr1"]))
  expect_equal(mp["S1", "Chr2"], 4)
  expect_equal(export_mappoly(hmm, min_called_fraction = 0)["S1", "Chr1"], 6)
})

test_that("count_types and karyotype_notation leave mostly masked chromosomes unclassified", {
  # S1 (4x): Chr1 keeps a small CN 6 window, its CN 4 rest is masked;
  #          Chr2 and Chr3 are CN 4 throughout.
  # S2 (4x): like S1, but Chr3 has a real CN 6 segment (both called)
  bw <- data.frame(
    Sample = rep(c("S1", "S2"), each = 12),
    Chr = rep(rep(c("Chr1", "Chr2", "Chr3"), each = 4), 2),
    WindowID = rep(1:4, 6),
    Start = rep(c(1, 101, 401, 701), 6), End = rep(c(100, 400, 700, 1000), 6),
    CN_call = c(6, NA, NA, NA, rep(4, 8),
                6, NA, NA, NA, rep(4, 4), 6, 4, 4, 4),
    CN_reliability = 0.9
  )
  bm <- do.call(rbind, lapply(seq_len(nrow(bw)), function(i) data.frame(
    SampleName = bw$Sample[i], Chr = bw$Chr[i],
    Position = seq(bw$Start[i], bw$End[i], length.out = 5),
    CN_call = bw$CN_call[i], .__w__ = bw$WindowID[i])))
  hmm <- structure(list(by_window = bw, by_marker = bm, params = list()),
                   class = "hmm_CN")

  # Chr1 is unclassified: S1 is euploid from Chr2 and Chr3, S2 is segmental
  # because of Chr3 only
  ct <- count_types(hmm)
  expect_equal(ct$euploid, "S1")
  expect_equal(ct$segmental, "S2")
  expect_length(ct$aneuploid, 0)
  # previous behaviour: Chr1 counted as a whole CN 6 chromosome
  ct0 <- count_types(hmm, min_called_fraction = 0)
  expect_equal(ct0$aneuploid, "S1")
  expect_error(count_types(hmm, min_called_fraction = -1), "between 0 and 1")

  # a sample where no chromosome has enough calls is not classified
  hmm_all <- hmm
  hmm_all$by_window <- bw[bw$Sample == "S1" & bw$Chr == "Chr1", ]
  expect_length(unlist(count_types(hmm_all)[c("euploid", "aneuploid", "segmental")]), 0)

  # karyotype_notation: no ChrCN for Chr1, but the CN 6 segment is reported
  kn <- karyotype_notation(hmm, sample_name = "S1")
  expect_true(is.na(kn$ChrCN[kn$ChrID == "Chr1"]))
  expect_equal(kn$ChrCN[kn$ChrID != "Chr1"], c(4, 4))
  expect_equal(kn$Segment[kn$ChrID == "Chr1"], "Chr1:g.1_100×6")
  expect_equal(unique(kn$Ploidy), 4)
  kn0 <- karyotype_notation(hmm, sample_name = "S1", min_called_fraction = 0)
  expect_equal(kn0$ChrCN[kn0$ChrID == "Chr1"], 6)
  expect_error(karyotype_notation(hmm, min_called_fraction = NA), "between 0 and 1")
})

test_that("count_types lists samples with low mean CN_reliability", {
  bw <- data.frame(
    Sample = rep(c("good", "bad", "mid", "nocall"), each = 4),
    Chr = rep(c("Chr1", "Chr1", "Chr2", "Chr2"), 4),
    WindowID = rep(1:4, 4), Start = rep(c(1, 101, 1, 101), 4),
    End = rep(c(100, 200, 100, 200), 4),
    CN_call = c(rep(4, 12), rep(NA, 4)),
    CN_reliability = c(0.99, 0.98, 0.97, 0.9,   # good: mean 0.96
                       0.2, 0.3, NA, 0.1,       # bad: mean 0.2, NA ignored
                       0.9, 0.9, 0.3, 0.3,      # mid: mean 0.6
                       rep(NA, 4))
  )
  hmm <- structure(list(by_window = bw), class = "hmm_CN")

  ct <- count_types(hmm)
  expect_equal(ct$low_reliability, "bad")
  # flagged samples stay in their type; samples without calls are not listed
  expect_setequal(ct$euploid, c("good", "bad", "mid"))
  expect_output(print(ct), "Low CN reliability samples: 1 \\(mean < 0.5; see \\$low_reliability\\)")

  ct_strict <- count_types(hmm, min_mean_reliability = 0.7)
  expect_setequal(ct_strict$low_reliability, c("bad", "mid"))
  expect_output(print(ct_strict), "Low CN reliability samples: 2 \\(mean < 0.7")

  # the mean follows the chromosome filter: mid is low on Chr2 alone
  expect_setequal(count_types(hmm, chromosomes = "Chr2")$low_reliability,
                  c("bad", "mid"))

  # nothing flagged: empty vector and no line printed
  ct_none <- count_types(hmm, min_mean_reliability = 0)
  expect_identical(ct_none$low_reliability, character(0))
  expect_false(any(grepl("Low CN reliability", capture.output(print(ct_none)))))
})

test_that("filter_hmm_CN masks every call of samples with low mean reliability", {
  bw <- data.frame(
    Sample = rep(c("good", "bad", "mid", "nocall"), each = 4),
    Chr = rep(c("Chr1", "Chr1", "Chr2", "Chr2"), 4),
    WindowID = rep(1:4, 4), Start = rep(c(1, 101, 1, 101), 4),
    End = rep(c(100, 200, 100, 200), 4),
    CN_call = c(rep(4, 12), rep(NA, 4)),
    CN_reliability = c(0.99, 0.98, 0.97, 0.9,   # good: mean 0.96
                       0.2, 0.9, NA, 0.1,       # bad: mean 0.4, NA ignored
                       0.9, 0.9, 0.3, 0.3,      # mid: mean 0.6
                       rep(NA, 4))
  )
  hmm <- structure(list(by_window = bw), class = "hmm_CN")

  # window filter off: only the sample-level filter acts
  expect_message(
    f <- filter_hmm_CN(hmm, min_CN_reliability = NULL, min_mean_reliability = 0.5),
    "1 of 4 samples with mean CN_reliability < 0.5"
  )
  fb <- f$by_window
  # the bad sample's 0.9 window is masked too; other samples are untouched
  expect_true(all(is.na(fb$CN_call[fb$Sample == "bad"])))
  expect_equal(fb[fb$Sample != "bad", ], bw[bw$Sample != "bad", ])

  # the mean uses the input values, not those left after window masking
  f2 <- suppressMessages(filter_hmm_CN(hmm, min_CN_reliability = 0.5,
                                       min_mean_reliability = 0.5))
  fb2 <- f2$by_window
  expect_equal(fb2$CN_call[fb2$Sample == "mid"], c(4, 4, NA, NA))
  expect_true(all(is.na(fb2$CN_call[fb2$Sample == "bad"])))

  # NULL (default) keeps the previous behaviour
  expect_identical(
    suppressMessages(filter_hmm_CN(hmm, min_CN_reliability = NULL)), hmm)

  # objects without the column, and invalid thresholds
  old <- hmm
  old$by_window$CN_reliability <- NULL
  expect_warning(
    suppressMessages(filter_hmm_CN(old, min_mean_reliability = 0.5)),
    "is ignored"
  )
  expect_error(filter_hmm_CN(hmm, min_mean_reliability = 2), "between 0 and 1")
  expect_error(filter_hmm_CN(hmm, min_mean_reliability = NA), "between 0 and 1")

  # objects without the column, and invalid thresholds
  old <- hmm
  old$by_window$CN_reliability <- NULL
  expect_identical(count_types(old)$low_reliability, character(0))
  expect_error(count_types(hmm, min_mean_reliability = 1.5), "between 0 and 1")
  expect_error(count_types(hmm, min_mean_reliability = "a"), "between 0 and 1")
})

test_that("hmm_estimate_CN returns the reliability components and filter uses them", {
  set.seed(10)
  n <- 600
  d <- do.call(rbind, lapply(c("Chr1", "Chr2", "Chr3"), function(ch) {
    cn <- if (ch == "Chr3") 5L else 4L
    het <- runif(n) < 0.4
    dose <- ifelse(het, sample.int(cn - 1, n, replace = TRUE),
                   ifelse(runif(n) < 0.5, 0L, cn))
    data.frame(
      MarkerName = paste0(ch, "_", seq_len(n)), SampleName = "S1", Chr = ch,
      Position = sort(sample.int(1e7, n)),
      baf = pmin(1, pmax(0, dose / cn + rnorm(n, 0, 0.03))),
      z = (cn - 4) * 1.5 + rnorm(n), stringsAsFactors = FALSE
    )
  }))
  std <- structure(list(data = d), class = "qploidy_standardization")
  res <- suppressMessages(hmm_estimate_CN(std, sample_id = "S1", cn_grid = 2:6,
                                          exp_ploidy = 4, verbose = FALSE))
  bw <- res$by_window
  rel_cols <- c("rel_baf_support", "rel_baf_agree", "rel_baf_fit", "rel_depth",
                "rel_sample_baf", "rel_depth_fit")
  expect_true(all(c("CN_reliability", rel_cols) %in% names(bw)))
  expect_true(all(bw$CN_reliability >= 0 & bw$CN_reliability <= 1))
  expect_equal(unique(bw$CN_call[bw$Chr == "Chr3"]), 5)
  # clean, BAF-supported calls score high, including the true gain
  expect_true(all(bw$CN_reliability > 0.9))
  expect_true("CN_reliability" %in% names(res$by_marker))

  # z_only: depth-only calls never exceed z_no_baf_scale
  res_z <- suppressMessages(hmm_estimate_CN(std, sample_id = "S1", cn_grid = 2:6,
                                            exp_ploidy = 4, z_only = TRUE,
                                            verbose = FALSE))
  expect_true(all(res_z$by_window$CN_reliability <= 0.9))

  # default filter keeps reliable calls; a strict one masks calls and components
  expect_message(kept <- filter_hmm_CN(res), "No windows failed")
  expect_identical(kept, res)
  masked <- suppressMessages(filter_hmm_CN(res_z, min_CN_reliability = 0.95))
  expect_true(all(is.na(masked$by_window$CN_call)))
  expect_true(all(is.na(masked$by_window[, rel_cols])))
})
