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
  bafs <- replicate(4, het_bafs(200, 4), simplify = FALSE)
  # windows 3-4 called CN3 although their BAF shows tetraploid peaks
  r <- score(c(4L, 4L, 3L, 3L), bafs, z = c(0, 0, -0.25, -0.25))
  expect_equal(r$rel_baf_agree[1:2], c(1, 1))
  expect_equal(r$rel_baf_agree[3:4], c(0.3, 0.3), tolerance = 1e-3)
  expect_true(all(r$CN_reliability[3:4] <= 0.3))
  expect_true(all(r$CN_reliability[1:2] > 0.95))
})

test_that("dispersed BAF lowers the score, more so when it is pure noise", {
  set.seed(6)
  clean <- score(rep(4L, 4), replicate(4, het_bafs(300, 4, 0.03), simplify = FALSE))
  mild <- score(rep(4L, 4), replicate(4, het_bafs(300, 4, 0.05), simplify = FALSE))
  noise <- score(rep(4L, 4), replicate(4, runif(300, 0.1, 0.9), simplify = FALSE))
  expect_gt(mean(clean$CN_reliability), mean(mild$CN_reliability))
  expect_gt(mean(mild$CN_reliability), 0.4)
  expect_lt(mean(noise$CN_reliability), 0.1)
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
                         "min_CN_reliability", "n_windows"))
  expect_equal(by_chr$CN_mode, c(4, 5, NA))
  # missing reliabilities are ignored; all missing gives NA
  expect_equal(by_chr$mean_CN_reliability, c(0.98, 0.6, NA))
  expect_equal(by_chr$min_CN_reliability, c(0.97, 0.3, NA))

  by_sample <- summarize_cn_mode(bw, level = "sample")
  expect_named(by_sample, c("Sample", "CN_mode", "mean_CN_reliability",
                            "min_CN_reliability", "n_windows"))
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
