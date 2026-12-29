# rock-slope-source-audit

Data, code, and results for the article **"Evaluation of Source Confounding in Explainable Machine Learning Models for Rock Slope Stability Prediction"** by Md Mostafizur Rahman (University of Utah, ORCID 0009-0003-4308-0098).

When a machine learning database pools cases from several studies, a model can learn which study a case comes from instead of how slopes behave. This repository contains:

1. **A quick audit script** (`examples/quick_audit.R`) that applies the source-confounding checks to any pooled table.
2. **The full analysis of the article**: 109 compiled rock slope records, their reconstruction from the source tables, six classifiers, permutation tests, SHAP, and simulations.

An archived copy of the data, code, and results is on Zenodo: https://doi.org/10.5281/zenodo.25734470. The quick audit, its examples, and this guide were added after that copy was made.

## Requirements

| Task | Software | Time |
|---|---|---|
| Quick audit | R 4.6 and the package `randomForest` | about 10 s to 1 min per example on a laptop |
| Full analysis | R 4.6 and the packages in `package_versions.csv` | several hours with parallel workers |
| Figures | MATLAB R2026a (Fig. S4 of the repository: R) | minutes |

No special hardware is needed. The reported run used R 4.6.2 under Ubuntu 24.04. A full check run used R 4.6.1 under Windows 11.

## Installation

Download or clone the repository, open a terminal in its folder, and run one of these:

```
Rscript -e "install.packages('randomForest')"     # quick audit only
Rscript install_packages.R                        # full analysis, exact package versions
```

## Quick start

```
Rscript examples/quick_audit.R examples/example_inherited.csv cluster=cluster
```

Main lines of the expected output:

```
ROC-AUC for the source                                         1.00     WARNING: predictors identify the source
BA of the source label alone, from label counts (Eq. 1)        0.875    WARNING: the source predicts the label
BA of the random forest, mean over folds                       0.873
BA of the source-only baseline, mean over folds                0.866
```

The random forest looks accurate, but a rule that knows only the source study is equally accurate.
The files `examples/*_audit.csv` hold the full expected output of the three examples. See [docs/USER_GUIDE.md](docs/USER_GUIDE.md) for using your own data and for reading the results.

## Contents

| Folder or file | Content |
|---|---|
| `examples/` | Quick audit script, three example tables, and their expected output |
| `docs/USER_GUIDE.md` | Inputs, options, outputs, interpretation, and steps to reproduce the article |
| `data/` | Corrected dataset, transcribed source tables, inherited matrix, ledgers, data dictionary |
| `scripts/` | R scripts 01 to 12 and the shared functions `lib_models.R` |
| `run_all.R` | Runs the full analysis |
| `tables/` | All result tables (S0-S42, T3-T10, TA1); see `tables/README_tables.txt` |
| `matlab/`, `matlab_input/` | MATLAB script for the figures and its input |
| `supplementary_figures/` | Figs. S1-S6 |
| `inputs/`, `external/` | Inherited data; published circular-failure database and notes on the Q-slope database |
| `results/` | Session information, comparison of a full rerun with the reported tables, seed check |
| `CHECKSUMS_md5.csv` | MD5 checksum of every other file |

**Which data file to use:** `data/analysis_units_reconstructed.csv` is the corrected dataset (99 units). `data/contaminated_matrix_negative_control.csv` and the files in `inputs/` are known to be wrong and are included only as a negative control and to repeat the reconstruction.

## Not included

The Q-slope database of Bar and Barton (2025) is not included because its reuse terms were not confirmed. `external/README.txt` explains how to obtain and prepare it.

## Sources of the data

Please cite these when you reuse the data.

- Ismail et al. (2025), China Geol. 8 (4), 691-706. https://doi.org/10.31035/cg2023102
- Borja Bernal et al. (2023), Appl. Sci. 13 (13), 7399. https://doi.org/10.3390/app13137399
- Ma et al. (2022), Sensors 22 (23), 9166. https://doi.org/10.3390/s22239166
- The inherited compilation also contains records of Peralta et al. (2024), https://doi.org/10.3390/jimaging10050106, and Demisie et al. (2024), https://doi.org/10.3390/eng5020062

## License and contact

Code: MIT License (see `LICENSE`). Data and result tables compiled by the author: CC BY 4.0. Values taken from the articles above remain subject to the terms of those articles.

Md Mostafizur Rahman, Department of Civil & Environmental Engineering, University of Utah, m.rahman@utah.edu