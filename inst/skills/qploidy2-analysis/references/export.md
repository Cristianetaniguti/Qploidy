# Export details

Load this for large outputs that need splitting, karyotype notation, or MAPpoly export. The basic `write_hmm_CN()` / `summarize_cn_mode()` / `export_VCF()` calls are in `SKILL.md`.

## Splitting large outputs into sample batches

With many samples × markers the output files can get very large. `write_hmm_CN()` can split them into sample batches; each batch gets its own three files with a batch suffix (`<prefix>_<batch>_by_window.csv.gz`, `<prefix>_<batch>_by_marker.csv.gz`, `<prefix>_<batch>_params.rds`). The params file of each batch keeps only that batch's samples.

```r
# Option 1: at most N samples per batch (in order of appearance) -> suffixes batch1, batch2, ...
written <- write_hmm_CN(final_res, prefix = "my_project", max_samples_per_batch = 200)

# Option 2: user-defined batches (list of sample-name vectors).
# A named list uses the names as suffixes; unnamed -> batch1, batch2, ...
written <- write_hmm_CN(final_res, prefix = "my_project",
                        batches = list(fieldA = samples_A, fieldB = samples_B))

written  # invisible data.frame: batch, n_samples, by_window_file, by_marker_file, params_file

# Read back one batch
b1 <- read_hmm_CN(written$by_marker_file[1], written$by_window_file[1], written$params_file[1])
```

Rules for `batches`: a sample in more than one batch is an error; object samples not listed in any batch are **not written** (warning); listed samples absent from the object are ignored (warning). If both arguments are given, `batches` wins. Batches read back separately can be recombined with `merge_qploidy_data()`.

## Full tables

```r
write.csv(final_res$by_window, "CN_by_window.csv")
write.csv(final_res$by_marker, "CN_by_marker.csv")
```

## Karyotype notation

```r
k_not <- karyotype_notation(dosages)
head(k_not)
# Columns: SampleName, Ploidy, ChrID, ChrCN, Segment (ISCN-inspired notation)
# With sex_system set (stored in the HMM params or passed here): Sex, SexChr,
# SexChrConsistent, ChrType, ExpectedCN
```

Chromosomes with < `min_called_fraction` (default 0.5) of their span called get `ChrCN = NA`, but the segment is still in `Segment`.

## VCF fields

`export_VCF()` GT field: e.g. `0/0/1/1` = dosage 2 in a tetraploid. PMD field: probability of the most likely dosage call.

## MAPpoly export

```r
for_mappoly <- export_mappoly(final_res)  # min_called_fraction = 0.5: NA for mostly masked chromosomes
# Pass to MAPpoly::filter_aneuploidy() to remove aneuploid chromosomes before mapping
```
