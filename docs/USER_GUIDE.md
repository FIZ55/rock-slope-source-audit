# User guide

## 1. Audit your own table

### Input

A CSV file with one row per case:

| Column | Content |
|---|---|
| label | 1 = event (for example, unstable), 0 = no event |
| source | name or code of the study each case comes from |
| cluster (optional) | group of dependent cases, for example panels of one slope face |
| all other numerical columns | predictors |

A column named `id` is ignored. List other columns that are not predictors in `drop=`. Rows with missing values are removed.

### Command

```
Rscript examples/quick_audit.R mydata.csv label=unstable source=study cluster=site drop=year,fos
```

| Option | Default | Meaning |
|---|---|---|
| `label=` | `y` | label column |
| `source=` | `source` | source column |
| `cluster=` | none | rows of one cluster stay in one fold |
| `drop=` | none | numerical columns that are not predictors |
| `repeats=` | 10 | repeats of five-fold cross-validation |
| `perm=` | 99 | label permutations |
| `seed=` | 2026 | random seed |
| `out=` | `<file>_audit.csv` | output file |

### Output

A report on the screen and a CSV file with one row per check. Steps 1 to 3 of the checklist (row, label, and field identity) cannot be automated: they need the original source documents.

| Step | Check | A warning means |
|---|---|---|
| 4 | Predictors that are constant within a source | missing values may have been filled with a constant |
| 5 | Repeated predictor vectors, also with both labels | possible duplicates, or predictors too coarse to separate cases |
| 6 | ROC-AUC for predicting the source | near 1: the predictors identify the source |
| 7 | Balanced accuracy of the source label alone, and random forest against the source-only baseline | the accuracy can be explained by the source |
| 8 | Ranking within folds and sources, with a permutation test | no significant evidence of ranking within sources |

### Reading the result

- A warning asks for an explanation. It does not prove an error.
- A non-significant result does not prove that a signal is absent. In the simulations of the article, several hundred cases were needed for reliable detection.
- Folds are random. p-values near 0.05 change with `seed=`. For `example_inherited.csv`, step 8 gives p = 0.02 with the default seed, and 0.02 to 0.16 with eight other seeds (`results/within_source_test_seed_check.csv`). Use several seeds and adjust for multiple tests.

### Error messages

| Message | Remedy |
|---|---|
| `no partition with both classes in every fold` | too few events or clusters; at least five clusters must hold an event |
| `at least two sources are needed` | the source column has one value |
| `the label must be 0/1 and hold both classes` | recode the label |

### Examples

| Table | Content | Expected result |
|---|---|---|
| `example_inherited.csv` | inherited matrix, known to be wrong | warnings at steps 4 to 7 |
| `example_corrected.csv` | corrected labels, two harmonized predictors | source hard to predict; model worse than the source-only baseline |
| `example_simulated_clean.csv` | simulated: real signal, two similar sources | no warnings; significant ranking within sources |

`Rscript examples/make_examples.R` writes the three tables again.

## 2. Reproduce the article

1. Work on a copy: the run overwrites `data/`, `tables/`, and `CHECKSUMS_md5.csv`.
2. `Rscript install_packages.R`
3. `Rscript run_all.R` (several hours; the environment variable `NW` sets the number of parallel workers).
4. In MATLAB, open the folder `matlab/` and run `make_colorful_figures([1:14 16:18])`. The tables are already in place, so step 3 is not needed for this. Number 15 (main Fig. 7) needs the Q-slope file described in `external/README.txt`; with that file in `external/`, run `make_colorful_figures` without arguments. Fig. S4 is drawn by `scripts/05_figures.R`.

File names of the figures follow the full version of the study:

| Script number in MATLAB | Article |
|---|---|
| Fig. 1, 2, 5, 7, 9, 11, 12, 13 | main Figs. 1, 2, 3, 4, 5, 6, 7, 8 |
| Fig. 3, 4, 6, 8, 10 | Figs. SM1, SM2, SM3, SM4, SM5 |

| Script | Task |
|---|---|
| `01_rebuild_data.R`, `01b_ledgers.R` | rebuild the data and the ledgers from the source tables |
| `02_analysis.R`, `02b_sensitivity.R`, `02c_inner_folds.R` | cross-validation, ablation, permutation tests, SHAP |
| `03_simulation.R`, `12_sim_permutation.R` | simulations |
| `04_summaries.R`, `08_R2_from_saved.R` | summary tables |
| `05_figures.R`, `06_export_for_matlab.R` | R figure and input for MATLAB |
| `07_external.R` | two published databases |
| `09_R2_models.R`, `11_R3_checks.R` | matched comparisons, sensitivity, additional checks |
| `10_compare_with_R1.R` | comparison with an earlier run; for information only, not run by `run_all.R` |
| `lib_models.R` | shared functions: metrics, grouped partitions, models, tests |

`run_all.R` was run once from start to end in a new folder. Its tables agreed with the reported ones within 0.0001 (`results/clean_run_comparison.csv`). The author did this check; it is not an independent reproduction.