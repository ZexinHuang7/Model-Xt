# Model-Xt replication

This repository contains R code for the numerical experiments and the empirical study. Run commands from the repository root in a fresh R session. Each experiment entry point identifies the associated tables or figures and how to change its parameters.

| Manuscript output | R entry point | Generated output |
|---|---|---|
| Table 1 and Table E.1 | `simulate_arx_setarx.R` | `results/arx_setarx_asdp/table_ARX.csv` and `table_SETARX.csv` |
| Tables E.2–E.6 | `simulate_multiple_lag.R` | `results/multiple_lag/table_E.2.csv` through `table_E.6.csv` |
| Table E.7 | `simulate_third_order_markov.R` | Replicate-level simulation results (RDS) under `results/third_order_markov/` |
| Figure 3, Figures F.1–F.2, Tables F.1–F.2 | `analyze_macroeconomic_rolling_windows.R` | Three PDF figures and two CSV tables under `results/macroeconomic/` |

## Setup

The experiments use an adapted ISEE implementation and its scaled-Lasso native
routine. The adapted R source and a build script containing the C source are
included. See Fan and Lv (2016) and the [original ISEE distribution](https://faculty.marshall.usc.edu/jinchi-lv/publications/software/).

Install R and the packages below. The `knockoff` package and its SDP solver dependencies are needed for the ASDP simulations.

```r
install.packages(c(
  "knockoff", "glmnet", "MASS", "Matrix", "Rcpp", "RSpectra",
  "randomForest", "mnorm", "matrixcalc", "pracma", "cvCovEst", "here",
  "readxl", "dplyr", "tidyr", "zoo", "tseries",
  "ggplot2", "patchwork", "cowplot", "forcats"
))
```

Install a C toolchain compatible with your R installation (matching Rtools on
Windows), then build the native library from the repository root.

```text
Rscript build_rank_library.R
```

## Simulations

The simulation scripts generate their synthetic data internally. The commands below use 100 repetitions per design and set the base seed to 2026. Use a new output directory when changing the seed, simulation design, or solver settings.

Running the scripts generates results locally under `results/`. The repository tracks the experiment code and documentation.

```text
Rscript simulate_arx_setarx.R --reps 100 --seed 2026 --cores 1 --s-method asdp
Rscript simulate_multiple_lag.R 100 2026 1
Rscript simulate_third_order_markov.R --reps 100 --seed 2026 --cores 1
```

- **ARX and SETARX.** Use `--models`, `--n-grid`, and `--rho-grid` to select designs. The updated Model-Xt code supplies the MXt, MXt Oracle, and MXt-3G columns. The original simulation supplies [TSKI](https://doi.org/10.1080/01621459.2024.2431344) (q=0,1,2), MX and MX+, with its own simulated draws, from a separate per-repetition seed. The nominal FDR is fixed at 0.2 for all methods. The output includes means and standard deviations.
- **Multiple lags.** The positional arguments are `reps` (number of Monte Carlo replications per design), `seed` (base random seed), `cores` (number of workers), and `output-directory`, in that order. Their defaults are `100`, `2026`, `1`, and `results/multiple_lag`. The block near the top of `simulate_multiple_lag.R` sets the sample sizes, temporal dependence parameters, and ASDP option for the Student-`t` oracle. Tables E.2–E.6 use approximate semidefinite programming (ASDP) to choose the knockoff parameters via `knockoff::create.solve_asdp()`. See the [Model-X knockoff documentation](https://cran.r-project.org/web/packages/knockoff/vignettes/knockoff.html#approximate-vs-full-sdp-knockoffs).
- **Third-order Markov.** The AR(3) experiment uses the equicorrelated knockoff construction. Use `--n-grid`, `--rho-grid`, `--reps`, `--seed`, `--cores`, `--estimator`, and `--out-root` as needed. Table E.7 compares the bundling method (MXt-B), approximate Model-Xt (MXt-A), the 3-gapped construction (MXt-3G), and TSKI with q = 0 and q = 1.

## Empirical study

Download the **July 2024** vintage via **Data Archives** on the [Federal Reserve Bank of Atlanta's China's Macroeconomy data page](https://www.atlantafed.org/research-and-data/data/china-macroeconomy). Extract `2407Release/outdata2407_hz_quarterly.xlsx` and save it as `realdata/outdata2407_hz_quarterly.xlsx`.

```text
Rscript analyze_macroeconomic_rolling_windows.R
```

The two source files under `empirical_original/` are byte-for-byte copies. The entry point uses the original preprocessing, rolling-window analysis, TSKI baselines, seeds, and plotting statements. It passes the repetition count to both source files at runtime, with a default of 100. The entry point writes the original intermediate `experiment_results.RData` and exports the figures and tables. To run again from the same checkout, move the intermediate file first. Change `repetitions` or `output_directory` at the top of the entry point.
