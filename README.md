# Robust normality transformation and outlier detection in diverse distributions, with application to volume censoring in functional MRI

Code and data for Parlak, Saluja and Mejia, *Robust normality transformation and outlier detection in diverse distributions, with application to volume censoring in functional MRI* ([arXiv:2505.11806](https://arxiv.org/abs/2505.11806)).

The methods are implemented in the R package [rrobot](https://github.com/mandymejia/rrobot).

## Repository layout

```
R/                                 R Markdown notebooks, one per analysis (see the table below)
data/                              Simulated data and model fits used in the paper (Git LFS)
plots/                             Figures as produced by the notebooks
ABIDE_analysis/                    fMRI application (Figures 11-13), with its own README
run_simulations_and_benchmarks.R   Renders every notebook that produces a figure
SHASH-paper.Rproj                  Marks the project root; all paths are relative to it
```

## Getting the code and data

The files in `data/` (about 490 MB) are stored with [Git LFS](https://git-lfs.com). GitHub's "Download ZIP" only gives placeholder files, so clone the repository instead:

```bash
git lfs install
git clone https://github.com/statMINDlab/SHASH-paper.git
```

## Requirements

Install the CRAN packages:

```r
install.packages(c(
  "arrow", "cellWise", "cowplot", "dplyr", "gamlss", "gamlss.dist", "ggplot2", "ggpubr",
  "ggthemes", "goftest", "here", "knitr", "MASS", "purrr", "remotes", "rmarkdown",
  "robustbase", "robustHD", "rrcov", "tibble", "tidyr", "vsgoftest"
))
```

Then install rrobot from GitHub at the commit used for the paper:

```r
remotes::install_github("mandymejia/rrobot@9e7d516")
```

The code uses the degenerate-fit check in `rrobot::SHASH_out` (`max_abs_z`), which is on GitHub but not yet on CRAN. `run_simulations_and_benchmarks.R` installs rrobot from GitHub if the installed version lacks it.

`sessionInfo.txt` lists the R and package versions from our last full run.

## Reproducing the figures

Open `SHASH-paper.Rproj` in RStudio (or start R in the repository folder) and run:

```r
source("run_simulations_and_benchmarks.R")
```

This renders the six notebooks that produce figures, from the provided data. It takes about an hour. Figures are saved to `plots/`, and each notebook's HTML output is saved next to it in `R/`.

You can also open a single notebook and run all its chunks. Each notebook reads only from `data/`, so they can be run in any order.

| Notebook | Figures | Input |
|---|---|---|
| `1.1_SimulationCode.Rmd` | none; generates the simulated data | none |
| `1.1.1_SHASH_Demonstrations.Rmd` | 1–3 | none |
| `1.1.2_Simulation_Fitting.Rmd` | none; fits the outlier detection methods | `rawdata_simulations.parquet` |
| `1.2_Simulation_Analysis.Rmd` | 6, 7, S.1, S.4–S.9 | `simulation_results_metadata.parquet`, `simulation_diagnostics.parquet` |
| `1.3_New_Simulation_Comparison.Rmd` | S.10, S.13; response letter Figures 1–3 | `simulation_results_new_1000_thr1_3.parquet`, `simulation_diagnostics_new_thr1_3.parquet` |
| `02_RealDataAnalysis.Rmd` | 8–10, S.14 | `hbk` and `wood` (robustbase), `TopGear` (robustHD) |
| `03_Miscellaneous_Plots.Rmd` | S.11, S.12 | `rawdata_simulations.parquet` |
| `04_Robust_vs_NonRobust_SHASH_Recovery.Rmd` | 4, 5, S.2, S.3 | `shash_params_recovery_full_log.parquet` |
| `ABIDE_analysis/` | 11–13 | see [ABIDE_analysis/README.md](ABIDE_analysis/README.md) |

On their first run, `03` and `04` save intermediate estimates to `data/` (`robust_estimators_by_sim_n1000.parquet`, `rewml_w2_n*.parquet`) and reuse them on later runs. These files are not tracked.

## Regenerating the simulations

`run_simulations_and_benchmarks.R` does not regenerate the simulated data or the model fits, which take many hours. To regenerate them:

1. Run `1.1_SimulationCode.Rmd`, which writes `rawdata_simulations.parquet`.
2. Run `1.1.2_Simulation_Fitting.Rmd`, which writes `simulation_results_metadata.parquet` and `simulation_diagnostics.parquet`.
3. For the fits in `1.3`, set `run_fits <- TRUE`. For the simulation in `04`, set `run_sim <- TRUE`.

A full rerun overwrites the provided files. The provided files are the ones used in the paper; a new run of `1.1` may not reproduce them draw for draw.

### Toy runs

To check the pipeline quickly, set `toy <- TRUE` at the top of `1.1`, `1.1.2`, `1.3`, `03` or `04`. A toy run uses 2 simulated datasets per scenario (and, in `04`, fewer sample sizes and contamination levels). It writes to `*_toy` files in `data/` and to `plots_toy/`, so the provided data and figures are not changed.

## Citation

```bibtex
@article{parlak2025robust,
  title   = {Robust normality transformation and outlier detection in diverse distributions, with application to volume censoring in functional {MRI}},
  author  = {Parlak, Fatma and Saluja, Saranjeet Singh and Mejia, Amanda F.},
  journal = {arXiv preprint arXiv:2505.11806},
  year    = {2025}
}
```

## License

GPL-3. See [LICENSE](LICENSE).
