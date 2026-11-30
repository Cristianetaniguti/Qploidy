# Qploidy2 1.27.0

* Add tutorial explaining sex determination features
* Polish other tutorials
* Remove redundant vignettes, keep link to full tutorials
* Organize skills to optmize token usage
* Add percentage of removed datapoints by depth filtering in print.standardization
* Add Qploidy2 version to generated VCF header by export_VCF

# Qploidy2 1.26.1

* The `qploidy2-analysis` agent skill now runs standardization and the HMM first and checks `CN_reliability` (suggested cutoff 0.5) before any diagnostics; raw data, batch-effect and standardization checks are needed only when reliability is low. To save agent tokens, the skill is split into a short `SKILL.md` and `references/` files (diagnostics, plots, HMM options, export) that are loaded only when needed. Installations made with earlier versions have only `SKILL.md`; reinstall with `install_claude_skills(overwrite = TRUE)`.
* The agent skills now ship with the package, in `system.file("skills", package = "Qploidy2")`, and work with other AI agents (Codex, Cursor, GitHub Copilot, Gemini CLI, ...) as well as Claude Code, since they follow the open Agent Skills format.
  * `install_claude_skills()` now copies the skills from the installed package, so they match the package version and no internet connection is needed. Before, it downloaded the latest `SKILL.md` files from GitHub. Arguments and defaults are unchanged; set `dest_dir` to install for another agent, e.g. `file.path(getwd(), ".agents", "skills")`.
  * The skills can also be installed with `npx skills add Breeding-Insight/Qploidy2` (see the README).
  * Earlier versions of `install_claude_skills()` download from `.claude/skills/` on GitHub, which now only links to `inst/skills/`; they will fail to download, so update the package to install the skills.
* Vignettes: only `vignette("Qploidy2_workflow")` remains, now a short run of the basic workflow (standardization, HMM, CN reliability check, filtering, export) on the simulated dataset, with links to the online tutorials for plots, diagnostics, other exports and explanations. `vignette("Prepare_inputs_Qploidy")`, `vignette("CN_reliability_tutorial")` and `vignette("Qploidy2_nQuack_tutorial")` are removed; they duplicated the online tutorials ([Prepare input files](https://Breeding-Insight.github.io/Qploidy2/Prepare_inputs_Qploidy.html), [Understanding CN reliability](https://Breeding-Insight.github.io/Qploidy2/CN_reliability_tutorial.html), [Qploidy2 and nQuack integration](https://Breeding-Insight.github.io/Qploidy2/Qploidy2_nQuack_tutorial.html)), which are kept.

* `CN_reliability` in `hmm_estimate_CN()`, `hmm_estimate_CN_nQuack()` and `hmm_estimate_CN_multi()` no longer drops with ploidy. Before, BAF peaks too close together to resolve counted against the call, so with the same BAF noise correct calls scored lower the higher the ploidy. On an empirical hemp panel the median was 0.95 at 2x, 0.38 at 4x and 0.06 at 5x. **Scores change, so thresholds chosen with 1.26.0 need to be revisited**; CN calls, `post_max` and the `post_CN*` columns are unchanged.
  * `rel_baf_fit` now sets how much of the score rests on BAF (`rel_baf_support × rel_baf_fit`). Poorly resolved peaks shift the score to depth instead of lowering it. BAF that fits another CN better (`rel_baf_agree`) still lowers the score, whatever the fit.
  * `rel_sample_baf` now checks whether the sample's BAF peaks sit at the positions expected for its baseline CN (1/CN, 2/CN, ...), whatever their width, using the new internal `baf_peak_position_z()`. It is close to 1 for samples with clear peaks, including wide peaks at high ploidy, and close to 0 for samples whose BAF shows no peaks or peaks at other positions (messy data or a wrong baseline ploidy). It now multiplies every window of the sample, not only depth-only windows.
  * New formula: `post_max × [s × fit + (1 − s × fit) × z_no_baf_scale × depth] × [1 − s × (1 − agree)] × sample_baf × depth_fit`, with `s = rel_baf_support`.
  * On the hemp panel, correct calls now score 0.80–0.97 from 1x to 5x. On an alfalfa F1 (4x), correct calls score around 0.90 (0.60 before), and samples whose BAF failed score 0. With `filter_hmm_CN(min_CN_reliability = 0.5, min_mean_reliability = 0.5)`, both datasets kept every correct ploidy and had no false aneuploid chromosome.

# Qploidy2 1.26.0

* The package now ships vignettes, built with `knitr` as `rmarkdown::html_vignette`. They are lighter versions of the online tutorials in `docs/` that run offline, in under a minute, on the simulated VCF shipped with the package (`inst/vcf_example_simulated.vcf.gz`). No function changes.
  * `vignette("Qploidy2_workflow")`: the full workflow (input, checks, standardization, BAF model selection, HMM, filtering, summaries, dosage calling and export). It replaces the alfalfa tutorial inside the package; the alfalfa tutorial, which downloads a real dataset, stays online.
  * `vignette("Prepare_inputs_Qploidy")`, `vignette("Qploidy2_nQuack_tutorial")` and `vignette("CN_reliability_tutorial")`: same content as the online tutorials, with slow steps (dosage calling with `updog`, the 120-sample comparison of `CN_reliability` with the truth) shown as code that is not run.

* `CN_reliability` in `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()` (and `hmm_estimate_CN_multi()`) is redefined so that it can be read as the probability that the window's CN call is correct. The previous score (`post_max × baf_info × zbaf_agree × w_baf_norm`) was low even for well-supported calls: three of its four terms stayed far below 1 on clean data, and windows without heterozygous markers were capped at 0.0625. **This changes the scale of the score: values are not comparable with those of earlier versions, and thresholds need to be revisited.**
  * New definition: `post_max × [s × agree × fit + (1 − s) × z_no_baf_scale × depth × sample_baf] × depth_fit`. Calls backed by BAF and depth score close to 1; calls supported by depth only score at most `z_no_baf_scale` and need a clear depth shift when they depart from the sample's baseline CN; calls that the BAF contradicts score 0.3 or less; samples or segments with dispersed BAF, or a baseline ploidy not backed by the BAF, score low. See the `CN reliability` section of `?hmm_estimate_CN`.
  * `by_window` gains one column per term, placed after `CN_reliability`: `rel_baf_support`, `rel_baf_agree`, `rel_baf_fit`, `rel_depth`, `rel_sample_baf` and `rel_depth_fit`. They show which check lowered a score. Objects written by earlier versions do not have them and can still be read and merged (the columns are filled with `NA`).
  * `z_no_baf_scale` now means the maximum `CN_reliability` of a depth-only call, and its default changes from `0.25` to `0.9`. It still does not affect CN calling.
  * `filter_hmm_CN()`: the default `min_CN_reliability` changes from `0.15` to `0.5` to match the new scale, and the `rel_*` columns of masked windows are set to `NA`. A threshold above `z_no_baf_scale` (e.g. `0.95`) keeps only BAF-supported calls.
  * CN calls, `post_max` and the `post_CN*` columns are unchanged.
  * New tutorial `docs/CN_reliability_tutorial.Rmd` explains the score with simulated samples: low and high BAF weight along the genome, disagreement between depth and BAF, and different ploidies and BAF dispersion, plus a comparison of the score with the fraction of correct calls.
  * The QuickStart and alfalfa tutorials and the `qploidy2-analysis` Claude skill describe the new score and thresholds.
* `summarize_cn_mode()` now returns `mean_CN_reliability` and `min_CN_reliability` (the mean and the lowest `CN_reliability` of the windows in each sample, chromosome or arm) instead of `mean_max_prob`. **This changes the output columns**: code that reads `mean_max_prob` needs to be updated.
  * New argument `rel_col` (default `"CN_reliability"`) names the column to summarize. Windows with missing reliability, such as those masked by `filter_hmm_CN()`, are ignored; both columns are `NA` when the column is absent or every value in the group is missing.
  * `post_col` is deprecated: it is ignored and gives a warning when supplied.
  * `merge_cn_summary_with_estimates()` follows the change: its `HMM_max_prob` column is replaced by `HMM_mean_CN_reliability` and `HMM_min_CN_reliability`.
* `count_types()` gains a `$low_reliability` element with the IDs of the samples whose mean `CN_reliability` is below the new argument `min_mean_reliability` (default `0.5`), and its print reports how many there are (`Low CN reliability samples: n`). The samples stay in their euploid, aneuploid or segmental group; the flag marks them as ones to inspect. The mean uses the windows left after the `chromosomes` and `samplesID` filters and ignores windows with missing reliability. The element is empty for objects without a `CN_reliability` column. Existing elements and the classification are unchanged.
* `karyotype_notation()` gains `ignore_na` (default `TRUE`). Markers with a missing `CN_call`, such as windows masked by `filter_hmm_CN()`, are now skipped when segments are built: a run of the same copy number interrupted only by missing calls is reported as one segment, and segment start and end come from called markers. **This changes the default `Segment` output on filtered objects**; set `ignore_na = FALSE` for the previous behaviour, where missing calls split segments. Chromosomes with no calls at all still get a row (with `ChrCN` and `Segment` set to `NA`). The notation shown by `plot_karyotype()` follows the new default.
* `summarize_cn_mode()` no longer gives a chromosome (or arm, or sample) the CN of the small part of it left after `filter_hmm_CN()`. Before, `CN_mode` was the mode of the calls that remained, so a chromosome whose CN 4 windows were masked and whose one small CN 6 window passed the filter was reported as CN 6.
  * New argument `min_called_fraction` (default `0.5`): `CN_mode` is `NA` when less than this fraction of the group's span (sum of `End - Start + 1` over its windows) has a CN call. **This changes `CN_mode` on filtered objects** where more than half of a chromosome was masked; set `min_called_fraction = 0` for the previous behaviour. Unfiltered objects, where every window has a call, are unchanged.
  * New output column `called_fraction`, after `n_windows`, with the fraction of the span that has a call.
  * `export_mappoly()` gains the same `min_called_fraction` argument (default `0.5`) and returns `NA` for those chromosomes.
  * `merge_cn_summary_with_estimates()` gains an `HMM_called_fraction` column at the end (`NA` for summaries made without it).
* `count_types()` and `karyotype_notation()` gain the same `min_called_fraction` argument (default `0.5`), so a chromosome mostly masked by `filter_hmm_CN()` is left without a classification instead of taking the CN of its remaining calls. **This changes the default output on filtered objects**; set `min_called_fraction = 0` for the previous behaviour. Unfiltered objects are unchanged.
  * `count_types()`: chromosomes with less than this fraction of their span called don't count toward the euploid, aneuploid or segmental class; the sample is classified from its other chromosomes, and is left out when none has enough calls. Before, a chromosome whose only remaining call was a small CN 6 window in a tetraploid made the sample aneuploid. The sample-level CN is unchanged.
  * `karyotype_notation()`: `ChrCN` is `NA` when less than this fraction of the chromosome's markers have a call. Deviating segments among the remaining calls are still reported in `Segment`, and `Ploidy` is unchanged. `plot_karyotype()` follows the new default.
* `filter_hmm_CN()` gains `min_mean_reliability` (default `NULL`, no filter, the previous behaviour). Samples whose mean `CN_reliability` is below this value have all their windows masked, including those that pass the other thresholds, so samples with a wrong baseline ploidy or messy BAF are dropped as a whole. The mean is taken over the input windows before the masking done by the same call, ignoring missing values, and the number of masked samples is reported in a message. It matches the `min_mean_reliability` flag of `count_types()`.
* `compare_cn_track_summary()` gains `show_sex_caption` (default `TRUE`, the previous behaviour). Set it to `FALSE` to omit the caption that explains the red Sex labels of samples whose sex-chromosome evidence disagrees; the labels themselves stay red and bold.

# Qploidy2 1.25.1

* `write_hmm_CN()` can split its output into sample batches, so large datasets don't produce very large files. Each batch is written as its own three files with a batch suffix: `<prefix>_<batch>_by_window.csv.gz`, `<prefix>_<batch>_by_marker.csv.gz` and `<prefix>_<batch>_params.rds`. Each params file keeps only that batch's samples. Each set can be read back with `read_hmm_CN()` and recombined with `merge_qploidy_data()`. Without the new arguments, output is unchanged.
  * `max_samples_per_batch` splits the samples, in the order they appear, into consecutive batches of at most that size. The suffixes are `batch1`, `batch2`, and so on.
  * `batches` takes a list in which each element holds the sample names of one batch. List names become the suffixes; an unnamed list gets `batch1`, `batch2`, and so on. A sample listed in more than one batch is an error. Samples not listed in any batch are not written, and listed samples missing from the object are ignored; both give a warning. If both arguments are given, `batches` is used.
  * `write_hmm_CN()` now invisibly returns a data.frame with one row per written batch: `batch`, `n_samples`, and the paths in `by_window_file`, `by_marker_file` and `params_file`.
  * The `qploidy2-analysis` Claude skill documents the new options.

* Update tutorials with new version

# Qploidy2 1.25.0

* For `sex_system = "XY"` or `"ZW"`, the presence of Y (or W) is now scored from read depth instead of from Y/W copy-number calls. Y/W-specific markers have no reference clusters when the standardization uses a single sex, so they are removed before the HMM and their CN is never called.
  * `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()` (and `hmm_estimate_CN_multi()` through `...`) gain `sex_min_depth` (default `6`) and `sex_min_markers` (default `2`). A Y/W-specific marker in `sex_chr$Y` (or `sex_chr$W`) counts as covered when its depth `R` is above `sex_min_depth`, and Y/W is present when at least `sex_min_markers` markers are covered. Depth is read from all markers of the sample before any filtering, including `chr`.
  * The result is stored in `params$sex_het_depth` with the score as covered over total markers (e.g. `"5/9"`).
  * `karyotype_notation()`, `plot_karyotype()`, `count_types()`, and `compare_cn_track_summary()` use it to decide sex. The number of Y/W copies still comes from CN: the called Y/W CN, else PAR minus X, else ploidy minus X, else 1. When Y/W is present but neither X/Z nor Y/W has a CN call, the split of PAR is unknown, so `SexChr` is `"?"` and the copy number `NA`. Samples without a score keep the CN-based inference. The score is only used when `sex_chr` defines `Y` (or `W`). If `sex_chr` is overridden without it, the score is ignored and sex comes from CN calls alone. An explicitly supplied `sex_het_depth` then gives a warning.
  * With a depth score, `SexChrConsistent` checks that Y/W presence agrees with the PAR and X/Z copy numbers: present requires PAR > X, absent requires PAR == X. Anything else is `FALSE` and `SexChr` is `"?"`, so the sample gets investigated: Y/W present with PAR == X (likely contamination), Y/W absent with PAR > X, or PAR < X (impossible). Y/W copies and expected CNs are still estimated in these cases, so `karyotype_notation()` still reports deviating X segments. `count_types()` does not compare the sex chromosomes of these samples with an expected CN: they are flagged only in `$sex`, and the sample is classified by its autosomes and by any mixed CN within a chromosome (segmental). Without a score the previous X + Y = PAR check is kept.
  * `karyotype_notation()` and the `$sex` table of `count_types()` gain `SexHetCN`, the estimated number of Y/W copies. It is 0 when Y/W is absent by depth and PAR - X when present, so a tetraploid with PAR 4 and X 2 is `XXYY` and one with X 3 is `XXXY`.
  * `SexChr` marks copies missing relative to the ploidy with `0`, for example `XXX0` for a tetraploid with PAR = X = 3 and no Y. It is `"?"` whenever `SexChrConsistent` is `FALSE`, or when Y/W is present but X/Z has no CN call, because PAR cannot then be split between X/Z and Y/W. `Sex` is then `"?"` too, and `print()` of `count_types()` counts these samples separately (`Sex: female | male | ? | unknown`).
  * `count_types()`, and so the Sex column of `compare_cn_track_summary()`, now infer sex from the same marker-level calls as `karyotype_notation()` (`by_marker`, or windows weighted by `n_snps` when it is missing). Before, each window counted once, so a few short windows could change the modal PAR or X/Z copy number and give a different complement (e.g. `XYY` instead of `XY`).
  * Segmental X/Z is resolved with the depth evidence. When the most common X/Z copy number contradicts it but another X/Z segment agrees, that segment sets the complement and the rest is reported in `Segment` as a partial gain or loss. For example, Y absent with PAR 2 and X at 2 on one arm and 1 on the larger rest is now `XX` (a female with a partial X deletion) instead of `"?"`. Y present with PAR 2 and X mostly 2 is `XY` with a partial X duplication. In `count_types()` such samples are segmental aneuploids.
  * `karyotype_notation()` and the `$sex` table of `count_types()` gain a `SexHetScore` column. `karyotype_notation()` gains `sex_het_depth` to supply presence calls directly, for example with data-frame input.
  * Samples to investigate (`SexChr` `"?"` or `SexChrConsistent` `FALSE`) are now surfaced. The `$sex` table of `count_types()` gains `SexChrConsistent`, and its print reports how many samples to check. The `plot_karyotype()` subtitle shows the Y/W depth score (e.g. `Sex: male (XXYY), Y markers covered 5/9`) and appends `[check sex chromosomes]`, which replaces `[PAR mismatch]`. In `compare_cn_track_summary()`, these samples' Sex labels are red and bold, and a caption explains why.

* `max_cn_dev` now defaults to `2` in `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()` (and `hmm_estimate_CN_multi()` through `...`), so `cn_grid` is restricted to states within 2 copies of `exp_ploidy` (CN 0 is still kept in `hmm_estimate_CN()`). This can drop states from the default grids: a 4x sample on `1:4` no longer tests CN 1, and a 2x sample on `2:6` no longer tests CN 5 and 6. Set `max_cn_dev = NULL` to keep the full grid.

* `plot_karyotype()` gains `show_segments` (default `FALSE`). The genomic ranges of deviating segments are no longer added to the chromosome strips by default, because they were usually cut off by the strip width. Set `show_segments = TRUE` to show them, or get them from the `Segment` column of `karyotype_notation()`.

* The Claude Code skills moved from `.claude/agents/` to the skill layout Claude Code loads, `.claude/skills/<skill>/SKILL.md`, and gained the required `name` field. `install_claude_skills()` now installs them there by default.

* `citation("Qploidy2")` now cites the Qploidy2 software, with its RRID (SCR_028622) and the installed version, followed by the Qploidy paper. The README has a function overview, a quick-start example, updated badges, and a statement on the use of AI tools.

* `print.hmm_CN()` shows the Y/W depth score (e.g. `Y depth score: 5/9 (present; depth > 6 in >= 2 markers)`). It no longer errors when `params` fields such as `pi0`, `mu`, or `sigma` are missing, as in hand-built or partially read objects; they print as `NA`.

* Fixed `import_penncnv_results()` setting the chromosome of chrX, chrY, and other non-numeric PennCNV segments and markers to `NA`. Because missing chromosomes matched each other in the marker join, markers from one sex chromosome could be assigned to a segment on the other when their coordinates overlapped. Chromosome IDs are now kept as text and normalized the same way on both sides (`"chr01"`, `"Chr1"`, and `"1"` all become `"1"`; `"chrX"` becomes `"X"`), and missing IDs never match. `Chr` in `by_marker` is now character instead of integer.

* Fixed the internal `mode()` counting `NA` as a value, so groups such as `c(NA, NA, 2)` returned `NA`. Missing values are now ignored, and `NA` is returned only when every value is missing. This affects `summarize_cn_mode()` and `export_mappoly()`, which no longer report a missing CN for a chromosome that has some calls. It also affects the rerun marker check in `hmm_estimate_CN()` and the choice of `ploidy.standardization` in `re_standardize()`.

* Fixed BAF emissions in `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()` turning a failed CN-specific nQuack fit (log-likelihood `-Inf`) into 0, which scored that state better than every successful fit. Windows with no BAF are still neutral, but a failed state in a window with BAF is now heavily penalized. This applies to both the BAF-only and the combined emission, in the EM fit and in decoding, and also removes `NaN` emissions when a window's BAF weight is 0.

# Qploidy2 1.24.0

* `hmm_estimate_CN_nQuack()` now accepts CN 1 in `cn_grid` (any subset of `1:6`):
  * CN 1 has no nQuack model. In windows whose heterozygous fraction reaches `min_het_frac`, its BAF log-likelihood is set to the lowest of the other states. Otherwise BAF is neutral and z decides.
  * When the sample-wide heterozygous fraction is at most `min_het_frac` and `exp_ploidy` is not given, the sample is treated as haploid (`exp_ploidy = 1`) and the nQuack global fit is skipped.
  * Windows called CN 1 get homozygous-only dosages.
  * CN 0 remains unsupported on the nQuack route. It is only meaningful for array data, whose probes keep background signal without copies, and nQuack is for sequencing data only. Use `hmm_estimate_CN()` for CN 0.

* `hmm_estimate_CN()`, `hmm_estimate_CN_nQuack()`, and `hmm_estimate_CN_multi()` (through `...`) gain `max_cn_dev`.
  * After `exp_ploidy` is set (estimated on the full `cn_grid`, or given by the user), `cn_grid` is restricted to states within `max_cn_dev` of it. For example, `cn_grid = 1:6`, `exp_ploidy = 2`, `max_cn_dev = 2` tests `1:4`.
  * In `hmm_estimate_CN()`, CN 0 is kept whenever it is in `cn_grid`.
  * This avoids false calls in mixed-ploidy populations, where a wide grid compresses the z-score spacing between states. The default, `NULL`, keeps the full grid.

* Fixed "missing value where TRUE/FALSE needed" in `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()` when the post-decoding override met a chromosome whose windows were all `NA`. It now skips such chromosomes.

* `compare_cn_track_summary()` gains `sex_system` and `sex_chr` arguments. When not supplied, the values stored in the `hmm_CN` params are used; `sex_system = NULL` (or `"none"`) disables them, and other values override them. When enabled:
  * Samples are classified as in `count_types()`, so XY males are not counted as aneuploid.
  * A `Sex` column (e.g. `"M (XY)"`, `"F (XX)"`, `"M (XXXY)"`, or `"?"` when unknown) is added between the matrix and the block labels.

# Qploidy2 1.23.1

* `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()` no longer remove windows with fewer SNPs than `min_snps_per_window`. The argument now only sets the minimum segment length for z-score changepoint detection, so chromosomes with fewer markers than the minimum form a single window and stay in the results. The dropped-window message and warning added in 1.23.0 were removed.

* `count_types()` gains `sex_system` and `sex_chr` arguments (as in `karyotype_notation()`). When set, sex chromosomes are compared to the copy number expected for each sample's inferred sex complement, so a single X in an XY male is no longer counted as aneuploidy. Sex chromosomes are also excluded from the sample-level CN. The result gains a `$sex` table, and the printed summary shows how many samples are female, male, or unknown.

* Fixed an "Unknown or uninitialised column: `ChrType`" warning in `plot_karyotype()` when `sex_system = "none"`.

* `hmm_estimate_CN()`, `hmm_estimate_CN_nQuack()`, and `hmm_estimate_CN_multi()` (through `...`) gain `sex_system` and `sex_chr` arguments. They don't change the HMM; they are validated and stored in `params`. `karyotype_notation()`, `plot_karyotype()`, and `count_types()` now default to `sex_system = NULL` and `sex_chr = NULL`, which means they use the values stored in the `hmm_CN` object. Passing the arguments explicitly overrides the stored values, and objects without stored values keep the previous behaviour. `print.hmm_CN()` shows the sex system when set.

# Qploidy2 1.23.0

* Fixed `standardize()` computing z-scores with the mean and SD of `R` across all samples in `data`, even when `genos` held only a subset of reference samples. The per-marker mean and SD now come only from the samples in `genos` that remain after filtering, and every sample is transformed against them, matching how BAF uses the reference samples. This changes z-score values whenever `genos` is a subset of `data`.

* `get_zscore()` gains a `reference.samples` argument. Its default, `NULL`, uses all samples as before.

* `filter_R = TRUE` in `standardize()` now limits z-scores to markers that passed all BAF filters (missing data and number of clusters). Previously it applied only the missing-data filter.

* `karyotype_notation()` and `plot_karyotype()` gain `sex_system` (`"none"`, `"XY"`, `"ZW"`, `"X0"`, `"haplodiploid"`) and `sex_chr` (a named list of chromosome IDs for `X`/`Y`/`PAR` or `Z`/`W`/`PAR`) arguments. When set, `karyotype_notation()` adds `Sex`, `SexChr` (e.g. `"XY"`, `"XXXY"`, `"ZW"`, `"X0"`), `SexChrConsistent`, `ChrType`, and `ExpectedCN` columns:
  * In XY, Y present means male. In ZW, W present means female.
  * In X0, sex comes from X copy number relative to the ploidy. In haplodiploid systems, sex comes from the sample ploidy.
  * When X-specific or Y-specific markers are missing, their copy number is derived from the PAR (Y = PAR − X). When all three groups are present, X + Y = PAR is checked.
  * Sex chromosomes are excluded from the sample ploidy.
  * Segments on sex chromosomes are flagged against the expected sex-chromosome complement instead of the ploidy.
  
  `plot_karyotype()` uses the expected complement for ghost copies, labels sex-chromosome strips, and adds the sex to the subtitle.

* `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()` now report how many windows `min_snps_per_window` removes. If every window of a chromosome is removed, they warn and name the chromosome and its marker count. Previously, small chromosomes such as sex-specific contigs disappeared from the results silently. When `min_snps_per_window` is left at its default (`NULL`), the value chosen automatically is now printed.

* `min_snps_per_window` in `hmm_estimate_CN()`, `hmm_estimate_CN_nQuack()`, and `hmm_estimate_CN_multi()` can now be set per chromosome with a vector named by chromosome ID, e.g. `c(Chr01 = 300, Xspecific = 20)`. Chromosomes left out of the vector use the automatic default. The per-chromosome value applies both to the minimum segment length in z-score changepoint detection and to the window filter. `add_changepoint_windows()` accepts the same named form for `minseglen`. The `plot_cn_track()` parameter panel shows a per-chromosome value in short form: the most common value plus up to two exceptions, or the range when more chromosomes differ.

# Qploidy2 1.22.2

* `nQuack >= 1.0.5` is now available on CRAN, so installation/update instructions in error messages and documentation now point to `install.packages("nQuack")` instead of `remotes::install_github("mgaynor1/nQuack@updateGL")`. `DESCRIPTION` now requires `nQuack (>= 1.0.5)` and the `Remotes:` field was removed.

* Changed the default `nQuack_uniform` in `hmm_estimate_CN_nQuack()` (and `.nquack_estimate_ploidy()`) from `0` to `1`, so a uniform mixture component is included by default.

* Fixed mislabeled ploidy in `.nquack_estimate_ploidy()` caused by two issues in `nQuack::bestquack()` (nQuack 1.0.5): (1) passing a subset or reordered `mixtures` vector made it label output rows positionally against the caller's vector while fitting in its own canonical order; (2) its internal `mixturekey` has `"hexaploid"` and `"pentaploid"` swapped relative to their parameter sets. The full canonical mixture set is now always passed, the hexaploid/pentaploid labels are corrected, and filtering to `cn_grid` happens afterward.

* `nQuack_type` is now forwarded to the per-window nQuack likelihood and dosage-calling steps in `hmm_estimate_CN_nQuack()` (previously hardcoded to `"fixed"`). `call_BAF_nQuack_dosages()` gains a `type` argument (default `"fixed"`).

* Fixed `hmm_estimate_CN_nQuack()` ignoring `use_values` in the global ploidy fit: it re-picked the `baf` column even when `ratio` was requested. The global fit now uses the same resolved BAF column as the per-window likelihoods.

* `hmm_estimate_CN_nQuack()` now stops when `cn_grid` contains any value outside `2:6` (unless `z_only = TRUE`). Previously, values such as CN=1 were padded with a log-likelihood of `0`, which could win the per-window argmax and then crash `call_BAF_nQuack_dosages()`.

* Fixed a crash in `hmm_estimate_CN_nQuack()` when the global nQuack fit fails but `exp_ploidy` is supplied: per-window likelihoods now fall back to the requested `nQuack_dists`/`nQuack_uniform` combination instead of a `NULL` distribution.

* Fixed `min_snps_per_window` in both `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()`: windows below the threshold are now removed from `win_df`, the BAF/R lists, and `z` before EM and decoding. Previously, `hmm_estimate_CN_nQuack()` computed the filter but never applied it.

* `cn_grid` is now sorted and de-duplicated in both `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()`, since z-mean initialization and monotonicity pruning assume ascending CN order. Reordered grids now give the same calls as sorted ones.

* Fixed `baf_only = TRUE` in both `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()`: the post-EM collapsed-state pruning step used the z/depth-derived `mu`/`sig` (frozen at their initial values under `baf_only`, since the EM M-step skips updating them). With near-constant depth, state means could collapse to a gap of ~1e-6 while `sig` falls back to its `0.1` floor, causing valid CN states with real BAF support to be dropped. This pruning step is now skipped entirely when `baf_only = TRUE`.

* Fixed `baf_only = TRUE` in both functions: per-chromosome decoding still blended the z-score-derived prior (`logpi0_z`) into `logpi0_chr` with up to `(1 - baf_weight)` weight (at least 50% by default), so identical BAF evidence could produce different CN calls purely because z-scores changed. `logpi0_chr` now uses the BAF-derived prior (`logpi0_baf`) directly when `baf_only = TRUE`.

* Updated the `Qploidy2_nQuack_tutorial` vignette: the CRAN install command, sample `85-126` in the examples, explicit `nQuack_type`/`nQuack_uniform` arguments, guidance on choosing one combination, the platform-compatibility table, and removal of the filtering section. Also restyled inline code in `BIcolors_template.css`.

* Added tests that pin `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()` argument variants (`baf_only`, reordered `cn_grid`, `min_snps_per_window`, `use_values`, `nQuack_type`, fit-failure fallback, and hexaploid/pentaploid labels) to the simulated ploidy.

# Qploidy2 1.22.1

* Replaced the separate `nQuack::quackNormal()`/`quackBeta()`/`quackBetaBinom()` calls in `.nquack_estimate_ploidy()` with a single `nQuack::bestquack()` call, which fits exactly one `(distribution, type, uniform)` combination directly instead of fitting all three types and discarding `fixed_2`/`fixed_3` afterward.

* `hmm_estimate_CN_nQuack()` gains `nQuack_type` (default `"fixed"`) and `nQuack_uniform` (default `0`) arguments, forwarded to `nQuack::bestquack()`'s `type`/`uniform` parameters. As with `nQuack_dists`, only a single value is accepted for each, since nQuack's BIC/LL is not comparable across types or across uniform/non-uniform mixtures.

* Removed the unused `selected_model` and `nQuack_cores` arguments from `hmm_estimate_CN_nQuack()` and `.nquack_estimate_ploidy()`: `nQuack::bestquack()` has no parallelism option, and `selected_model` was never referenced on the nQuack code path. `hmm_estimate_CN_multi()`'s auto-dispatch to the nQuack route now keys off `nQuack_dists`, `nQuack_type`, or `nQuack_uniform` instead of `nQuack_cores`.

# Qploidy2 1.22.0

* Added `hmm_estimate_CN_nQuack()`, a self-contained analogue of `hmm_estimate_CN()` that uses the `nQuack` package for both whole-sample ploidy estimation and per-window BAF likelihoods/dosage calling. Requires `nQuack >= 1.0.5` (install with `remotes::install_github("mgaynor1/nQuack@updateGL")`). `cn_grid` must be a subset of `2:6` (nQuack's supported range); use `hmm_estimate_CN()` for CN=0/1/LOH detection.

*  `.nquack_estimate_ploidy()`'s model selection restricts to `type == "fixed"` (mixing proportions only; means/variance fixed at theoretical dosage positions) before comparing BIC across distributions and mixtures. The now-discarded `free/fixed_2`/`fixed_3` fits can still emit benign "NaNs produced" warnings from nQuack's internal EM steps for the degenerate solutions; these are suppressed since they don't affect the selected result.

* Added `from_standardized_baf` parameter (default `TRUE`) to `convert2nQuack()`, deriving allele counts from the standardization-corrected `baf` column instead of raw `X`/`Y` counts.

* Added the `Qploidy2_nQuack_tutorial.Rmd` vignette, covering the nQuack EM-based BAF model selection route and exporting standardized BAF data via `convert2nQuack()`.

* Fixed `em_hmm_cn()` (used by both `hmm_estimate_CN()` and `hmm_estimate_CN_nQuack()`): chromosomes that collapse to a single window no longer crash with `subscript out of bounds`.

# Qploidy2 1.21.0

* Added two-signal consistency gating to `hmm_estimate_CN()`: for each chromosome, the chromosome-level z-score consensus (sum of per-window z log-likelihoods) is compared to the chromosome-level BAF consensus. Gating operates at the chromosome level — not per window — because individual window z-scores are too noisy to reliably indicate disagreement, especially with wide CN grids. When the chromosome mean BAF weight is meaningful (>= 0.1) and the two signals disagree on the best CN state, the BAF contribution is suppressed for all windows on that chromosome and emissions are set to z-score only. When they agree, a reinforcement bonus (`log(3) × mean_w_baf`) is added to the agreed state. Chromosomes with sparse BAF (mean weight < 0.1) are unaffected.

* Added post-EM collapsed-state pruning to `hmm_estimate_CN()`: after EM convergence, adjacent CN states whose means differ by less than 10% of sigma are removed before decoding. This prevents arbitrary HMM state-flipping when the data spread is small relative to the CN grid spacing (e.g. a diploid sample tested with `cn_grid=1:6`), where EM can collapse two CN means to virtually identical values. The `exp_ploidy` state is never dropped regardless of gap. Only truly degenerate pairs (gap < 0.10σ) are removed; genuine low-z_range separations are preserved.

* Added post-decoding z-weakness override to `hmm_estimate_CN()`: after HMM decoding, chromosomes whose called CN differs from the sample-mode CN are overridden back to the sample mode when the chromosome mean z is within `hom_z_sigma_inflate × sigma` of the expected-ploidy z mean. This fires regardless of BAF weight — when the depth signal is too weak to support a non-modal CN call, a marginal BAF signal is also insufficient to sustain it. Prevents small z fluctuations (with or without low-weight BAF) from driving spurious aneuploid calls.

* Redesigned `CN_reliability` in `hmm_estimate_CN()` as a product of four independent evidence components: (1) `post_max` — HMM posterior certainty for the called state; (2) `baf_info` — BAF informativeness computed as 1 minus the normalised Shannon entropy of a 10-bin BAF histogram on [0,1] per window. Measures how structured/peaked the BAF distribution is within a window — a dispersed or uniform BAF (high background noise, impossible to assign to copy-number peaks) yields a low score even when many heterozygous SNPs are present, while BAF clearly clustered at expected heterozygous positions (e.g. 0, 1/3, 1/2, 2/3, 1) yields a high score. BAF values are clipped to [0,1] before binning so `ratio` input columns are handled safely. No-BAF windows use `z_no_baf_scale` as the floor; (3) `zbaf_agree` — per-window z vs BAF agreement computed as 1 minus the total variation distance between the softmax of the per-window z log-likelihood vector and the softmax of the per-window BAF log-likelihood vector. 1 = z and BAF posterior distributions are identical; 0 = completely opposite. Windows with no BAF data default to 1 (no penalty). Degrades gracefully to 1 when gating is skipped (`z_only`, `baf_only`, or `K==1`); (4) `w_baf_norm` — existing BAF-weight scaling (unchanged). `CN_reliability` is now low for calls where BAF is dispersed/uninformative (even when `post_max` is high) and for calls where z and BAF favour different CN states.

# Qploidy2 1.20.0

* Add Claude AI Qploidy2 skills 
* Display number of individuals for print standardization object
* Fixed `hmm_estimate_CN()`: windows with no valid BAF values were assigned a BAF log-likelihood of `0` (i.e. likelihood of 1.0) via `is.nan()` replacement, which could mask non-finite values. These windows are now explicitly excluded from BAF scoring (`w_baf` forced to `0`) instead of relying on incidental cancellation.
* Fixed a bug in `hmm_estimate_CN()` where the `for (chr in unique(win_df$Chr))` loop variable used in the `baf_only` per-chromosome refit and in per-chromosome decoding silently overwrote the `chr` function argument (used for chromosome subsetting), causing the `rerun_overall_ploidy` recursive call to receive the wrong chromosome(s). Loop variables renamed to `chr_i`.
* Fixed `pi0 <- rep((1 - initial_prob) / (K - 1), K)` in `hmm_estimate_CN()` producing `NaN` when only one CN state (`K == 1`) is tested; `pi0` is now set to `1` in that case.
* Fixed the non-monotonic z-mean check in `hmm_estimate_CN()` (`while (any(mu != sort(mu)) ...)`), which used exact floating-point comparison and could spuriously trigger on near-equal `mu` values; it now uses a `1e-6` tolerance.
* Fixed `em_hmm_cn()`: dividing the BAF log-likelihood by `n_baf` could produce `Inf`/`-Inf` for windows with zero valid BAF markers, which the previous `is.nan()` guard did not catch. Now guarded with `ifelse(n_baf > 0, llb / n_baf, 0)` and `!is.finite()`.
* Changed the combined z/BAF emission in `hmm_estimate_CN()` and `em_hmm_cn()` from the heuristic weighted average `(1 - w_baf) * llz + w_baf * llb` to a tempered log-product `llz + w_baf * llb`, so the z-emission always contributes fully and BAF evidence is scaled by `w_baf` rather than both terms being down-weighted together. This changes some CN posterior probabilities relative to previous versions.
* Documented in `hmm_estimate_CN()` that a single `sigma` is shared across all CN states (not state-specific), and that the combined emission is a tempered log-product rather than a statistically derived mixture.
* Improved performance of `hmm_estimate_CN()`: window-level summary statistics are now computed with `dplyr::group_by()`/`summarize()` instead of `by()` + `do.call(rbind, ...)`, and per-window BAF values are extracted via a single `split()` keyed lookup instead of rescanning the full marker table for every window (O(N) instead of O(W x N)). Also simplified the `n_baf` computation.


# Qploidy2 1.19.0

* Added `min_samples_by_cluster` to `standardize()`, `re_standardize()`, and `get_centers()`. Default `1` keeps all clusters. When set higher, clusters with fewer non-NA samples are dropped before center estimation, preventing weak clusters from anchoring BAF standardization.
* Added `split_mk_type()` for segmental allopolyploid species analysis to separate sub-genome-specific markers from markers not specific to a sub-genome using reference diploid samples.
* Improved segmental aneuploidy detection in `hmm_estimate_CN()`: the per-chromosome forward pass in `fb_smooth()` is now initialized from a `pi0` derived from the summed BAF log-likelihoods across windows on the chromosome, rather than a uniform prior. This prevents a high z-score in the first window from anchoring the whole chromosome in the wrong CN state.
* Fixed the raw-data input handling in `hmm_estimate_CN()`: when `qploidy_standarize_result = NULL`, the BAF/z signal columns are resolved from `use_values` using the correct `ratio`/`R` and `BAF`/`z` mappings, and the function now rejects invalid or missing column names with clearer checks.
* Improved chromosome filtering and NA handling in `hmm_estimate_CN()`: explicit chromosome subsets now ignore missing/NA chromosome labels, invalid chromosome requests stop cleanly, and rows with `NA` chromosome values are dropped before analysis so uninformative markers cannot leak into downstream segmentation or HMM fitting.
* Fixed asymmetric copy-number gain/loss detection in `define_z_limits()`. The initial directional steps now calibrate the mean for CN states below and above `exp_ploidy` separately, avoiding misplacement when gains and losses are unequal.
* Added `cn0_background_frac` to `hmm_estimate_CN()` (default `0`). When `0` is included in `cn_grid`, this parameter shifts the CN=0 emission mean upward by the expected background fraction so array probes with residual signal at CN=0 are modeled correctly. `CN = 0` is also now allowed in `cn_grid`.
* Fixed a bug in `re_standardize()`: markers in windows called as CN=0 were not being masked when `CN_call` was `NA`, because `NA != ploidy.standardization` evaluates to `NA` instead of `TRUE`. Both code paths now explicitly exclude `is.na(CN_call)` before cluster standardization.
* Update `transition_jump` default value to 0.9 (before was 0.995)

# Qploidy2 1.18.3

* Reverted the unconditional mu update in `em_hmm_cn` back to the conditional guard, as the unconditional change introduced downstream bugs.
* Changed default `min_het_frac` from `0.05` to `0.01` and default `het_range` from `c(0.2, 0.8)` to `c(0.05, 0.95)` in `compute_baf_likelihoods`, `select_best_baf_model`, `hmm_estimate_CN`, `call_hmm_dosages`, `select_best_raw_model`, and `re_standardize`. The wider interval and lower threshold are more appropriate for high-ploidy species where inner heterozygous peaks sit close to the boundaries, and produce fewer spurious CN=1 exclusions.
* Allelic ratio plots now use the symbol `θ` (rendered via `expression(theta)`) instead of "Ratio" as the y-axis / x-axis label in `plot_raw` and `plot_standardization`, with facet strip labels parsed via `label_parsed`.
* Bugfix in `re_standardize`: when `ploidy.standardization` is provided but differs from the mode CN call in `hmm_CN_multi`, a warning is issued and `ploidy.standardization` is overridden to the mode CN to avoid unexpected standardization results.
* Fixed R CMD check NOTEs: added `CN_mode` to `globalVariables` in `export_results.R` and `CN_call_filled` to `globalVariables` in `karyotype_notation.R`.


# Qploidy2 1.18.2

* Revert mu stability guard introduced in 1.18.0: `em_hmm_cn` now always updates mu unconditionally (standard EM update with `pmax` denominator guard). The while-loop in `hmm_estimate_CN` already handles non-monotonic mu.
* Add `hom_z_sigma_inflate` parameter to `hmm_estimate_CN` (default `1.5`). Applies two corrections for all-homozygous windows (`w_baf == 0`): (1) sigma is inflated by this factor during decoding to reduce z-emission discriminability; (2) post-decoding, chromosomes where every window has `w_baf == 0` are overridden to the sample-mode CN if their mean z-score is within `hom_z_sigma_inflate * sigma` of the baseline — suppressing false positive CNV calls driven by reference-homozygous depth bias while preserving genuine CN changes with larger z-deviations.
* CN=1 samples are now labelled "1x or inbred" instead of "1x" in `compare_cn_track_summary` right-side block annotations, `count_types` printed summary, and `print.count_types` per-type rows.
* Bugfix on `re_standardize` - when `use_estimated_dosages = TRUE` and majority of CN estimated doesn't match `ploidy.standardization` defined, replace the value by the majority estimated and warn the user with message

# Qploidy2 1.18.1

* Bugfix on `fb_smooth` when there is only one window at the chromosome
* Adapt `plot_karyotype` to objects coming from `filter_hmm_cn`. Now, a gray bar is plotted on filtered regions
* Add color option by `CN_reliability` on `plot_karyotype`
* Add `CN_reliability` to results by window 
* Add generalized Rmd document to reproduce alfalfa tutorial with any `qploidy_standardized` initial file
* Update alfalfa tutorial adding new functions

# Qploidy2 1.18.0

## HMM stability improvements

### Issue 1 – First window of the first chromosome had higher CN variation

**Changes that remained in the EM (`em_hmm_cn.R`)**:

* `update_pi0 = FALSE` (default)
* Mu stability guard

**Changes in the decoder (`hmm_main.R`)**:

* Per-chromosome forward-backward decoding(`fb_smooth`)
* Prior transition matrix for decoding (`A_dec`)

### Issue 2 – Higher variation in all-homozygous chromosomes

* New output metric (`CN_reliability`): `hmm_estimate_CN` now returns a `CN_reliability` column in `by_window`
* hmm results plots updated with this new metric

### Issue 3 – CN estimation results differed based on chromosome ordering / naming

**Changes in `hmm_main.R`**:

* Sort windows by chromosome z-deviation before the EM
* Recompute `ll_em` in original window order after the EM

## New functions

* `compare_cn_track_summary` — karyotype-style matrix (samples × chromosomes),
  ordered by sample-level CN and ploidy category (euploid / aneuploid /
  segmental), with colour-coded tiles, separating lines, and right-side labels.
  Accepts `filter_type` and `filter_cn` arguments.
* `filter_hmm_CN` — masks CN calls (sets to `NA`) in windows that fail one or
  more quality thresholds: `min_CN_reliability`, `min_post_max`, `min_w_baf`,
  `min_n_snps`, `min_n_het`, `min_window_size`, `max_CN_call`.
* `count_types` — classifies every sample as euploid, aneuploid, or segmental
  aneuploidy; returns a `count_types` object (a named list of sample-ID vectors
  plus a `$by_cn` breakdown by sample-level CN) and auto-prints a summary table
  via `print.count_types`.  

## New tutorial template
 * QuickStart_template.Rmd was created to allow reprodutibility of the alfalfa tutorial
 with any initial standardized file input.


# Qploidy2 1.17.0

* Change `plot_cn_track` labels from `Est overall ploidy` to `Mean total depth/Z CN` and y-axis label `Copy Number` to `HMM-based CN`
* Add argument `threshold.missing.samples` to `standardize` and `re_standardize`. It filters samples with fraction of markers containig missing information higher than defined by the argument. Default set to `1` (filter not applied).
* Function `export_mappoly` to produce input file for `filter_aneuploidy` function in `MAPpoly`
* Alfalfa tutorial updates

# Qploidy2 1.16.2

* Add different VCF required fields for when `qploidy_read_vcf` is `geno = TRUE` or `FALSE`. When it is `FALSE`, `GT` is not required

# Qploidy2 1.16.1

* Fix README link to new tutorial
* Adapt Alfalfa tutorial 
* Add cn_grid limits 1-10

# Qploidy2 1.16.0

* Modify `call_hmm_dosages` and `call_BAF_dosages` to output the BAF weights and likelihood of each CN and dosage called
* Adapt `export_VCF` to export likelihoods information
* Add functions `plot_karyotype` and `karyotype_notation`
* Update alfalfa tutorial

# Qploidy2 1.15.0

* Create arguments `rerun_overall_ploidy` and `recycled_obj_rerun_overall_ploidy` in `hmm_estimate_CN`. When `rerun_overall_ploidy` is set to TRUE it re-run the model selection and HMM removing markers estimated having CN difference than the mode. This improves overall ploidy estimation and corrects the variation of total depth. `recycled_obj_rerun_overall_ploidy` is of exclusve use of internal process
* Fix and update `hmm_estimate_CN` documentation
* Add more tests to `hmm_estimage_CN` function
* Reduce RAM consumption of parallel dosage call
* Create convert2nQuack function based on Michelle Gaynor tutorial (added as author)
* Modify defaults after testing in different scenarios (selecting values that work best in majority): 
  - remove beta distribution default testing
  - add higher variances to be tested in the grid
  - `rerun_overall_ploidy` is set to TRUE
* `re_standardize` new `use_estimated_dosages` parameter — added with default FALSE (uses original dosages for non-circular re-standardization); replaces the previous genos argument approach
* hmm_estimate_CN bug fixes:
    - z_only = TRUE caused a crash (n_baf was never defined)
    - pi0 didn't sum to 1 — best CN state was hardcoded to 0.85 instead of using initial_prob
    - Loop counter idx was overwritten by inner for (idx in keep_lower/higher) loops, breaking the non-monotonic correction guard
* Add `plot_xy_with_ploidy_guides` to tutorial and add arguments to be able to use standardization object as input
* Make available Prepare Inputs tutorial
* Update Alfalfa tutorial
* **warning**: this version change functions default values. Therefore, results may differ from previous versions  

# Qploidy2 1.14.0

* Parallelize dosage call in `call_hmm_dosages`
* Change error by warning in read_hmm_CN when one or more samples in multi sample hmm object failed to be estimated and lack parameters information
* Fix conflict of out_filename while merging qploidy_standardization objects in `merge_qploidy_data`
* Function `rename_samples` to rename sample names in qploidy_standardization and hmm_CN objects

# Qploidy2 1.13.0

* Improve dosage call. Now mixed model parameters are defined by sample and copy number. Parameters carried by the hmm object is passed to `call_hmm_dosage`
* The change above remove the selected_model requirement from `re-standardize` function once the models parameters are being used from the hmm object o, if absent (rare), estimated by sample again via grid and select_baf_model
* Add tests for `re_standardize`
* Updates vignette

# Qploidy2 1.12.0

* Report on print.standardization object the number of markers containing z-score metric
* add function merge_qploidy_datas

# Qploidy2 1.11.0

* Add count breakpoints functions
* Fix notes in CMD checks

# Qploidy2 1.10.0

* Changing default value of `add_uniform_grid` in `hmm_estimate_CN` to FALSE for better performance
* Add option to filter min and max total depth (R) on `standardize` function

# Qploidy2 1.9.2

* Specific error messages for standardization when required inputs are not provided
* threshold.n.clusters made as optional. Default is ploidy.standardization + 1

# Qploidy2 1.9.1

* Add `GenoBrew` links 

# Qploidy2 1.9.0

* Fork from Cristianetaniguti/Qploidy@development
* Re-branding with Qploidy2
* Adding updated vignettes 
* Allow `hmm_estimate_CN_multi` to run with raw data (not standardized)

# Qploidy 1.8.7

* Adding input checks for read_hmm_CN function
* bugfix update_hmm_CN_multi

# Qploidy 1.8.6

* Order columns of hmm_CN$by_window object when results from different samples are merged
* Add update_hmm_CN to drop a specific sample results from a multi sample hmm_CN and/or replace by the results in a single sample hmm_CN
* R CMD checks okay

# Qploidy 1.8.5

* Remove defunct code for Shiny interface - migrating the Breeding-Insight/QploidyApp
* remove NonASCII characters
* Better address results when number of windows is 1
* Removing old vignette

# Qploidy 1.8.4

* Bugfix in `pca_plot()`: markers where `sd(na.rm = TRUE)` returns `NA` (e.g. only one non-NA sample) were silently retained as all-NA columns due to R's `NA > 0 = NA` subsetting behaviour; these are now correctly excluded before PCA.
* Bugfix in `pca_plot()`: `NaN`/`Inf` values introduced when imputing columns that are entirely `NA` are now replaced and removed, preventing the `prcomp()` error "cannot rescale a constant/zero column to unit variance".


# Qploidy 1.8.3

* `hmm_estimate_CN()` gains a `use_values` argument supporting all combinations of BAF/ratio and z/R as input signals.
* `plot_cn_track()` now accepts raw `data` + `geno.pos` as an alternative to a `qploidy_standardization` object, enabling visualization of non-standardized ratio/R data directly.
* Y-axis labels in `plot_cn_track()` now adapt to the input type: "BAF" or "Ratio" for the BAF panel, and "z" or "R" for the z-score panel.
* BAF density polygon in `plot_cn_track()` is now normalized per chromosome, ensuring consistent visibility across chromosomes with varying marker densities.
* `plot_cn_track()` with `summarized = TRUE` now renders the BAF density polygon in black for improved contrast, and correctly scales the polygon per chromosome.
* The distribution summary panel in `plot_cn_track()` now uses the correct x-axis limits and label based on the input data type (BAF or Ratio).
* `compare_cn_track()` gains an `add_het` argument (with `hmm_dosage_calls`) to display a per-sample heterozygosity sidebar alongside the CN track.
* `compare_cn_track()` gains an `interactive` argument to produce a plotly figure with per-segment tooltips.
* `compare_cn_track()` gains a `gray_CN` argument to manually specify the baseline copy-number value for color scaling.
* `compare_cn_track()` gains a `facet_nrow` argument for controlling facet layout.
* New function `plot_heterozygosity()` for visualizing per-sample heterozygosity as a heatmap grid, with optional plotly interactivity.
* `pca_plot()` gains `samples` and `palette` arguments for subsetting samples and customizing colors.

# Qploidy 1.8.2

* BUGfix on read vcf functions when there are duplicated markers and lack of marker ID
* Adjustments in the plot_standardization

# Qploidy 1.8.1

* Added cross-parameter validation in `standardize()`: `threshold.n.clusters` is now checked to not exceed `ploidy.standardization + 1`, with an informative error message.
* `select_best_baf_model()` now supports dual-input mode: BAF values can be supplied directly via `baf_vec` (with an optional `chr_vec`) or extracted from a `qploidy_standardization` object and a sample name. Both paths are mutually exclusive and validated.
* Added diagnostic warning in `hmm_estimate_CN()` when all heterozygous markers in one or more windows are discarded by the `dosage_threshold` filter, reporting the affected windows by chromosome and window ID.
* Added `parallel_type` argument to `hmm_estimate_CN_multi()` (default `"auto"`): automatically selects `"FORK"` on Unix/macOS (faster, no symbol re-export needed) and `"PSOCK"` on Windows. Can be set explicitly to `"FORK"` or `"PSOCK"`.
* Warnings emitted inside parallel workers are now captured and re-issued on the main R session after `parLapply`, preventing diagnostic messages from being silently lost in PSOCK clusters.
* `select_best_baf_model()` now emits a warning when the top three BIC-ranked models disagree on the best CN estimate, alerting users to ambiguous model selection.
* `hmm_estimate_CN()` now excludes CN = 1 as a candidate state for windows that contain BAF values within `het_range` (default `c(0.2, 0.8)`), preventing spurious CN = 1 calls driven by a low heterozygous-to-homozygous ratio.

# Qploidy 1.8.0

* Enhanced console messages for standardization and HMM steps, improving clarity and user feedback.
* Improved CN grid selection: unlike CN values are now removed after the EM loop by checking z-score means. The CN grid is reordered from lower to higher ploidy, and EM is rerun if disruptive CN values are detected.
* The min_snp_per_window argument now defaults to 10% of the smallest chromosome size, with a minimum of 5 SNPs, for more adaptive windowing.
* Added an argument to define z-score intervals by subtracting z_range (instead of adding), resulting in smaller intervals.
* Refactored EM loop into a dedicated function for better modularity and maintainability.
* Updated dosage call plot colors for improved visual distinction and interpretability.
* Exception created in HMM when expected ploidy = 1. In this case, heterozygous are not expected so the BAF weight is set to 0.5 regardless if heterozygous are present or not. Parameter can still be controled by baf_weight argument (default 1).

# Qploidy 1.7.1

* New function depth_pca_plot to check for batch effects using a pca based on total depth
* Allow input data for function chrom_ttest, window_ttest and depth_pca_plot to have only MarkerName, SampleName, and R columns if geno.pos data.frame is provided with Chromosome and Position information.
* Bugfix on DESCRIPTION authors 
* Improve documentation for new functions

# Qploidy 1.7.0

* New functions chrom_ttest and window_ttest
* Adding to plot_geno_by_marker:
  - transparency argument alpha
  - identify decreasing ratios by dosage for expected dot plot

# Qploidy 1.6.9

* Add filter_R argument on standardize. If FALSE (default) filters defined are not applied for z score calculation
* Add depth_zero_as_x to plot_cn_track. Total counts (R) of missing genotypes are counted as 0 and converted to z score. depth_zero_as_x = TRUE mark on the graphic which z values refer to the 0 total counts

# Qploidy 1.6.8

* Increase speed to export VCF
* Add re_standardize function to run standardization based on HMM results
* Reduce text on plot_cn_track

# Qploidy 1.6.7

* Make initial probability 0.95 for the expected ploidy
* Bugfix plot_cn_track

# Qploidy 1.6.6

* Add correction factor for Z and BAF likelihood to have same weight if BAF_weight = 0.5 (new default)
* Filter low probability heterozygous for counts on determining the BAF_weight
* If correct_scale = TRUE (default) BAF likelihood is corrected by the number of markers (with BAF values) used for the distribution
* plot_cn_track now contains the sample-level BAF histogram and parameters descriptions written on the figure

# Qploidy 1.6.5

* Number of heterozygous to define the BAF weight now is counted using dosage call based only on BAF
* Dosage call functions added based only on BAF and based on BAF according to HMM CN call result
* Export called dosages in a VCF format
* Add co-pilot-instructions to the repository

# Qploidy 1.6.2

* Avoid markers without chromosome information in the standardized dataset
* Add plot to compare ratios and standardazed ratios (BAF) in a geno vs value format
* Add new type of plot for plot_qploidy_standardized for raw total depth (R)
* Add checks for standardize input files. It now requires specific column names and ordering.


# Qploidy 1.6.1

* write and read function for hmm_CN object
* print function summarizing estimated paramters in hmm_CN object
* hmm now return two data.frames, one with information by window and another by marker
* hmm returns list of parameters defined by user and estimated by function for reproducibility

# Qploidy 1.6.0 

* Major refactor and improvements to BAF likelihood/model selection workflow and plotting 
* Added support for testing different emission distributions for BAF (nQuack idea), including negative binomial, with automated model selection via BIC
* Refactoring of BAF template generation and likelihood computation into dedicated functions
* Improved plotting functions:
    - plot_cn_track has now a fallback to hmm_CN$updated_data if qploidy_standarize_result is NULL
    - function compare_cn_track added
    - Improved color palette for CN plots
    - Chromosome sorting and x-axis labeling improved for clarity
    - Legends and color mapping clarified and improved
    - Subsetting chromosomes on plot - not only on hmm
* HMM segmentation and CN calling:
    - Implementation of changepoint-based z-score segmentation as an alternative to fixed-window approaches
    - Single HMM across all chromosomes (not per-chromosome)
    - Robust outlier handling for z-scores (rm_outlier supports z argument and outlier column)
    - Exception handling for single-window case (assigns CN by BAF likelihood only)
    - exp_ploidy argument added and integrated throughout (including Shiny UI)
    - Improved verbose output and summary messages
    - By default, z_range is now automatically calculated based on the inter-quantile range of z-scores and the number of CN states tested, for more robust and adaptive HMM initialization
* User experience and error handling:
    - Improved error messages and fallback logic in plotting and HMM functions
    - Documentation expanded and clarified for all major functions
* Shiny UI:
    - Sample-level BAF distributions plot added 
    - exp_ploidy is now an advanced option for z_only=TRUE
    - Argument passing and advanced options printing improved

# Qploidy 1.5.2

* Z-score calculation is now only applied to markers not filtered by genotype probabilities and missing data
* Markers filtered out during standardization are not considered to define the window boundaries for HMM CNV estimation 
* Last window of each chromosome are never smaller than the defined window size
* CN HMM plots follow same scale for easier comparison between metrics by window

# Qploidy 1.5.1

* Fix HMM CNV estimation when some of the windows don't have heterozygous genotypes (use only z-score for them)
* Improve Shiny interface for HMM CNV estimation

# Qploidy 1.5.0

* Add HMM to estimate CN (beta version)
* Shiny interface improvements
* Add CSV or TSV as possible input files

# Qploidy 1.1.0

* Beta version of Qploidy + BIGapp interface
* Fix Bioconductor dependency call
* Fix %>% call

# Qploidy 1.0.0

* First release
* Functions improvements including comprehensive documentation
* Vignette with functional simulated example
* Testthat tests included
* CRAN submission

# Qploidy 0.0.0.9000

* This is a beta version
* Initial addition of functions
* First version of the vignette



