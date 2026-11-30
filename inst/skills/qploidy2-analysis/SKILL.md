---
name: qploidy2-analysis
description: "Step-by-step workflow for running Qploidy2: quick standardization + HMM copy number estimation, CN reliability check (cutoff 0.5), filtering, population summary, dosage calling, and export. Reference files cover diagnostics when reliability is low, plots and their interpretation, HMM options (cn_grid, mixed ploidy, sex chromosomes, nQuack), and export details."
---

# Qploidy2 Analysis Workflow

This skill covers the analysis after input preparation (see `qploidy2-input-prep` for creating `data`, `genos`, and `genos.pos`). The same basic workflow runs offline in `vignette("Qploidy2_workflow", package = "Qploidy2")`. Full tutorials (online, real data): [alfalfa tutorial](https://Breeding-Insight.github.io/Qploidy2/Qploidy_alfalfa_tutorial.html) (grid route) and [nQuack tutorial](https://Breeding-Insight.github.io/Qploidy2/Qploidy2_nQuack_tutorial.html) (sequencing data only).

## Workflow strategy: run first, diagnose if needed

Standardization and the HMM are fast for most datasets, so **run them first with reasonable defaults** (Section 1) and use `CN_reliability` to decide whether the results can be trusted (Section 2). Only when reliability is low, load `references/diagnostics.md`, fix the cause, and re-run.

```
standardize() → hmm_estimate_CN_multi() → check CN_reliability
   ├─ mean CN_reliability ≥ 0.5 for most samples → filter, summarize, export (Sections 3–6)
   └─ low CN_reliability → references/diagnostics.md → re-run Section 1
```

**Exception — large datasets.** With many samples and markers, standardization and the HMM can take long, and repeated runs become frustrating. In that case either:
- do the first pass on a subset (e.g. 20–50 samples, including some of known ploidy; subset `data` before `standardize()`, or pass a vector to `sample_ids` in `hmm_estimate_CN_multi()`), then run everything once the settings look good; or
- go through `references/diagnostics.md` before the full run.

## Reference files (load only when needed)

| File | Load when |
|---|---|
| `references/diagnostics.md` | Mean `CN_reliability` < 0.5 for many samples, or low samples need explaining: meaning of the `rel_*` columns, raw data QC, batch effects, standardization tuning, BAF model selection, re-standardization, refining a single sample |
| `references/plots.md` | The user asks for figures, legends, or visual inspection of samples: `plot_karyotype()`, `plot_cn_track()`, `compare_cn_track()`, `compare_cn_track_summary()` and how to interpret them |
| `references/hmm-options.md` | Copy numbers outside the expected ploidy (CN 0/1), mixed-ploidy populations (`max_cn_dev`), sex chromosomes (`sex_system`, `sex_chr`), small contigs (`min_snps_per_window`), or the nQuack route for sequencing data |
| `references/export.md` | Splitting large outputs into batches, karyotype notation, full tables, MAPpoly export |

## Keep the output small

A standard run needs only summaries, not logs or plots:
- Write the analysis as an R script and run it with `Rscript`; print only summaries (`print(qploidy_std)`, `summary(mean_rel)`, `count_types()` printout, `head()` of small tables). Never print `by_window`, `by_marker`, or `data` in full.
- Use `verbose = FALSE` in `standardize()` when its progress log is not needed; the filtering summary is still available with `print(qploidy_std)`.
- Save objects (`saveRDS()`, `write_hmm_CN()`) so later steps don't re-run earlier ones.
- Don't make or view plots in a standard run. If the user wants them, save them to files (`ggsave()`) and view only the few that are needed.

## 1. Quick First Pass: Standardization + HMM

```r
library(Qploidy2)

samples <- unique(data$SampleName)

qploidy_std <- standardize(
  data                   = data,
  genos                  = genos,         # reference samples (known ploidy or all)
  geno.pos               = geno.pos,
  ploidy.standardization = 4,             # known or predominant ploidy
  threshold.n.clusters   = 4,             # min dosage clusters per marker (max = ploidy+1)
  threshold.missing.geno = 0.9,           # max missing fraction per marker
  min.depth              = 30,            # for sequencing data
  max.depth              = 600,
  n.cores                = 2,
  out_filename           = "standardization.tsv.gz",
  verbose                = FALSE
)
print(qploidy_std)  # filtering summary

multi_esti <- hmm_estimate_CN_multi(
  qploidy_standarize_result = qploidy_std,
  sample_ids                = "all",
  n_cores                   = 2,
  cn_grid                   = c(2, 3, 4, 5, 6)   # narrowest range you expect
)
saveRDS(multi_esti, "multi_esti.rds")
```

**Key standardization parameters:**

| Argument | Guidance |
|----------|----------|
| `ploidy.standardization` | Set to known or most frequent ploidy |
| `threshold.n.clusters` | Start with `ploidy+1`; relax (e.g. 4) if too many markers drop |

**Reference samples:** only samples present in `genos` (after filtering) are used as reference — for BAF cluster centers and for the per-marker mean/SD of `R` behind the z-score. Every sample is then transformed against that reference, so z-scores are relative to the known-ploidy samples.

**`cn_grid`:** use the narrowest range that covers the copy numbers you expect; every extra state adds false positives. Include `0` (arrays only) or `1` only when nullisomy, haploids or LOH are expected. For a mixed-ploidy population, sex chromosomes, or the nQuack route, see `references/hmm-options.md`.

**Known batches** (plates, extraction dates, library protocols): standardize each batch separately and merge with `merge_qploidy_datas()`.

Reload a saved standardization in a new session:

```r
qploidy_std <- read_qploidy_standardization("standardization.tsv.gz")
```

## 2. Check CN Reliability

`CN_reliability` (column of `multi_esti$by_window`, 0–1) reads as the probability that a window's CN call is correct. **Suggested cutoff: 0.5** — for windows and for the per-sample mean. The scale does not depend on ploidy, so the same cutoff works across ploidies.

```r
bw <- multi_esti$by_window
mean_rel <- tapply(bw$CN_reliability, bw$Sample, mean, na.rm = TRUE)
summary(mean_rel)
head(sort(mean_rel), 10)             # least reliable samples
names(mean_rel)[mean_rel < 0.5]      # samples to inspect

types_df <- count_types(multi_esti)  # min_mean_reliability = 0.5 by default
types_df$low_reliability             # same samples, as listed by count_types()
```

How to proceed:
- **Most samples ≥ 0.5** → continue with Section 3. The few low samples can be masked with `filter_hmm_CN(min_mean_reliability = 0.5)`, or inspected with `plot_cn_track()` if the user wants (`references/plots.md`).
- **Many samples < 0.5, or mean reliability close to 0** → the problem is usually upstream (messy BAF, batch effect, wrong baseline ploidy, poor standardization settings). Load `references/diagnostics.md`.

## 3. Filter by Quality Metrics

```r
multi_esti_filtered <- filter_hmm_CN(
  multi_esti,
  min_CN_reliability   = 0.5,   # suggested cutoff (default): probability-like score that the call is correct
  min_post_max         = 0.6,   # raw HMM posterior threshold
  min_mean_reliability = 0.5    # optional: mask whole samples with mean CN_reliability < 0.5
)
```

- `min_CN_reliability = 0`: no filter. `0.5` (default, suggested) removes calls contradicted by BAF and failed samples. Above `0.9` (e.g. `0.95`) also removes depth-only calls, keeping only BAF-supported ones
- `min_post_max`: useful when keeping z-score-only calls but filtering poor HMM fits
- `min_mean_reliability` (default `NULL`): masks every window of samples whose mean `CN_reliability` (computed before this call's masking) is below the value, e.g. `0.5` to drop samples with a wrong baseline ploidy or messy BAF as a whole. `count_types()$low_reliability` lists the same samples without masking them

## 4. Population Summary

```r
types_df <- count_types(multi_esti_filtered)
types_df              # printout: counts of euploid / aneuploid / segmental samples
types_df$aneuploid    # sample IDs per category; also $euploid, $segmental
types_df$low_reliability
```

- Chromosomes with < `min_called_fraction` (default 0.5) of their span called (mostly masked by `filter_hmm_CN()`) are left unclassified, so a small kept segment doesn't make the whole chromosome aneuploid.
- `types_df$by_cn` groups sample IDs by sample-level CN and category (e.g. `types_df$by_cn$\`4x\`$euploid`). With `sex_system`, `types_df$sex` lists `Sample`, `Sex`, `SexChr`.
- Population plots (`compare_cn_track_summary()`, `compare_cn_track()`) are in `references/plots.md`.

## 5. Dosage Calling

```r
final_res <- multi_esti_filtered
dosages <- call_hmm_dosages(hmm_CN = final_res, n.cores = 2)
```

## 6. Export Results

```r
write_hmm_CN(final_res, prefix = "my_project")
# Creates: my_project_by_marker.csv.gz, my_project_by_window.csv.gz, my_project_params.rds
# Large datasets: max_samples_per_batch / batches (see references/export.md)

final_res <- read_hmm_CN(
  by_marker_file = "my_project_by_marker.csv.gz",
  by_window_file = "my_project_by_window.csv.gz",
  params_file    = "my_project_params.rds"
)

summ_chr    <- summarize_cn_mode(final_res, level = "chromosome")
summ_sample <- summarize_cn_mode(final_res, level = "sample")
# CN_mode is NA when less than min_called_fraction (default 0.5) of the
# chromosome/sample span has a call; see the called_fraction column.
write.csv(summ_chr,    "CN_by_chromosome.csv")
write.csv(summ_sample, "CN_by_sample.csv")

export_VCF(dosages, file = "output_CN_dosages.vcf")  # GT = dosage genotype, PMD = its probability
```

Karyotype notation, MAPpoly export and full tables: `references/export.md`. Interactive curation in GenoBrew: `references/plots.md`.

## Quick Reference: Key Function Sequence

```
standardize()                       # standardize intensities (quick first pass)
hmm_estimate_CN_multi()             # run HMM for all samples (narrow cn_grid)
count_types()$low_reliability       # check CN_reliability: samples with mean < 0.5
  -- only if reliability is low: references/diagnostics.md --
  plot_raw(), pca_plot(), plot_geno_by_marker(), select_best_baf_model()
  -> adjust settings, re-run standardize() + hmm_estimate_CN_multi()
filter_hmm_CN()                     # quality filter (min_CN_reliability = 0.5)
count_types()                       # summarize euploid/aneuploid/segmental
call_hmm_dosages()                  # call per-locus dosages
write_hmm_CN() / summarize_cn_mode() / export_VCF()   # export results
plots on request: references/plots.md
```
