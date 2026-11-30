# Diagnostics (when CN reliability is low)

Load this when many samples have mean `CN_reliability` < 0.5, when a few low samples need explaining, or before a full run on a dataset too large to re-run easily. Work through the steps to find the cause, change the relevant settings, and re-run the quick first pass in `SKILL.md`. Start with the low-reliability samples.

## Understanding `CN_reliability`

`CN_reliability` (0–1, column of `by_window`) reads as the probability that the call is correct. It is `post_max × [s × fit + (1 − s × fit) × z_no_baf_scale × depth] × [1 − s × (1 − agree)] × sample_baf × depth_fit` (see the `CN reliability` section of `?hmm_estimate_CN`), and each term is a column of `by_window`:
- `rel_baf_support` (`s`): `min(1, n_het / 30)`; `s × fit` is the share of the score resting on BAF.
- `rel_baf_agree`: 1 when the heterozygous BAFs fit the peaks of the called CN at least as well as any other CN; falls to 0.3 when another CN clearly fits better.
- `rel_baf_fit`: how well the heterozygous BAFs resolve the peaks expected for the called CN: 1 for tight peaks, 0 when no better than noise. Poorly resolved peaks (common at high CN) shift the score to depth instead of counting against the call.
- `rel_depth`: posterior of the called CN from the window's own z, with a prior of 0.9 on the sample's most common CN.
- `rel_sample_baf`: whether the sample's BAF peaks sit at the positions expected for its baseline CN (`1/CN, 2/CN, ...`), whatever their width. Close to 0 when the BAF shows no peaks or peaks elsewhere (messy data or a wrong baseline ploidy). It multiplies every window of the sample.
- `rel_depth_fit`: 1 when the window z is within 2.5 SD of the called state's mean; decays beyond.

What to expect: calls backed by BAF and depth score close to 1; depth-only calls (no heterozygous markers) score at most `z_no_baf_scale` (default 0.9) and need a clear depth shift when they depart from the baseline CN; calls contradicted by BAF score 0.3 or less; calls whose BAF peaks are too wide to resolve (common at high ploidy) score like depth-only calls; samples whose BAF shows no peaks at the positions of their baseline ploidy (messy data or wrong baseline) score close to 0 in every window. The scale does not depend on ploidy, so one threshold (0.5) works across ploidies. `post_max` alone is near 1 for most windows, including wrong calls. See the [CN reliability tutorial](https://Breeding-Insight.github.io/Qploidy2/CN_reliability_tutorial.html).

Results from older versions use other definitions: ≤ 1.25.1 gave much lower values (most below 0.3), and 1.26.0 dropped with ploidy. Re-run `hmm_estimate_CN()` with ≥ 1.26.1 before applying current thresholds.

Reading the terms:
- Low `rel_sample_baf` in every window → the sample's BAF does not support its baseline ploidy (wrong baseline or messy BAF): check raw data (1) and standardization (3), and the baseline with BAF model selection (4).
- Low `rel_baf_agree` in a few windows → BAF contradicts the call there; inspect with `plot_cn_track()` (`references/plots.md`).
- Low reliability concentrated in one group of samples → likely a batch effect (2).

Summarize before plotting (cheap):

```r
low <- subset(multi_esti$by_window, CN_reliability < 0.5)
aggregate(cbind(rel_baf_agree, rel_baf_fit, rel_sample_baf, rel_depth) ~ Sample,
          data = low, FUN = median)
```

## 1. Raw data quality check

Inspect raw allele intensities and heterozygosity:

```r
plot_raw(data = data, geno.pos = geno.pos, sample = samples[1])
```

The `plot_raw` output shows (top to bottom):
- Heterozygosity per genomic window
- Allele ratio (B/(A+B)) vs. genomic position
- Per-chromosome ratio histograms
- Overall ratio histogram
- Total read depth / intensities

**If raw histograms show clear peaks but the standardized BAF does not** → the standardization settings or reference samples are the problem (step 3).
**If raw peaks are unclear** → standardization is needed; also check batch effects (step 2).

**Check heterozygosity:** Samples with < 5% heterozygosity are treated as haploid (CN = 1) and cannot be distinguished from inbred lines.

For sex chromosomes, check `plot_raw()` on the sex-chromosome markers to confirm the X (or Z) dosage difference between sexes is visible (see `references/hmm-options.md`).

## 2. Check for batch effects

Batch effects arise from different DNA extraction dates, plate runs, or library preparation protocols. A common sign is low reliability concentrated in one group of samples.

```r
# Build or load a passport file with a batch-identifying column
passport_file <- data.frame(
  SampleName = unique(data$SampleName),
  batch       = c(...)  # e.g., plate number, extraction year
)

p <- pca_plot(
  input           = data,
  geno.pos        = geno.pos,
  passport_file   = passport_file,
  group_column    = "batch",
  sampleID_column = "SampleName",
  col2use         = "R"
)
p$PC1xPC2
```

Also inspect a single marker across all samples:

```r
plot_xy_with_ploidy_guides(data, ploidy = 4, marker = 1, samples = passport_file, palette = "auto")
```

**If samples cluster by batch** → run `standardize()` separately for each batch, then merge with `merge_qploidy_datas()`.

## 3. Inspect and tune standardization

Check the total depth distribution to set depth filters (`min.depth` / `max.depth`):

```r
hist(data$R)
summary(data$R)
```

Visually inspect standardization quality:

```r
plot_geno_by_marker(qploidy_std, alpha = 0.1, marker = c(1, 10, 20, 30))
```

If clusters are poorly separated, too few markers pass, or the reference samples in `genos` include samples of other ploidies or aneuploids, adjust the `standardize()` parameters (`threshold.n.clusters`, depth filters, reference samples). After a first HMM run, `re_standardize()` (step 5) can rebuild the reference from samples called euploid.

### Visualize standardization effect per sample

```r
plot_qploidy_standardization(x = qploidy_std, sample = "SampleName",
                             type = c("Ratio_hist_overall", "BAF_hist_overall"))
plot_qploidy_standardization(x = qploidy_std, sample = "SampleName",
                             type = c("zscore", "R"))
```

### Optional: Chromosome-level Z-score screen

```r
chromosome_level_test_plot_qploidy(input = qploidy_std,
                                   selected_samples = samples[1:12],
                                   col2test = "z")
```

## 4. BAF model selection

Check which copy number and bandwidth best describe the BAF of one reference sample — useful when the baseline ploidy of low-reliability samples is in doubt (low `rel_sample_baf`):

```r
selected_model <- select_best_baf_model(
  qploidy_standardization = qploidy_std,
  sample                  = "SampleName",
  cn_grid                 = c(2, 3, 4, 5, 6),  # candidate copy numbers
  bw                      = c(0.02, 0.04, 0.06, 0.08, 0.1),  # bandwidth grid
  plot                    = TRUE
)
selected_model$plot
head(selected_model$grid_results)
```

Use a sample with known ploidy to validate model selection.

After changing settings, re-run the quick first pass and check reliability again.

## 5. Re-standardization

After identifying euploid samples via HMM, re-standardize using them as the reference for improved BAF resolution:

```r
re_std <- re_standardize(
  data                   = data,
  geno.pos               = geno.pos,
  hmm_CN_multi           = multi_esti_filtered,
  use_estimated_dosages  = TRUE,
  ploidy.standardization = 4,
  threshold.n.clusters   = 4,
  threshold.missing.geno = 0.9,
  min.depth              = 30, max.depth = 600,
  n.cores                = 2,
  out_filename           = "re_standardization.tsv.gz"
)

# Re-run HMM with new standardization
re_multi <- hmm_estimate_CN_multi(qploidy_standarize_result = re_std, sample_ids = "all",
                                  n_cores = 2, cn_grid = c(2,3,4,5,6))
re_multi_filtered <- filter_hmm_CN(re_multi, min_CN_reliability = 0.5, min_post_max = 0.6)
```

## 6. Refine a single sample

```r
res_tweak <- hmm_estimate_CN(
  qploidy_standarize_result = re_std,
  sample_id                 = "SampleName",
  min_snps_per_window       = 40,  # increase for more smoothing; or a named vector per chromosome
  cn_grid                   = c(2, 3, 4, 5, 6)
)

# Update the multi-sample object
final_res <- update_hmm_CN_multi(re_multi_filtered, res_tweak, rm_sample = FALSE)
# Set rm_sample = TRUE to remove inconclusive samples
```
