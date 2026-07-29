# ladseir: Robust LAD and LSQ Calibration of Time-Varying SEIR Models

[![R CMD check](https://github.com/YisaAdeniyiAbolade/lad-seir-calibration/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/YisaAdeniyiAbolade/lad-seir-calibration/actions/workflows/R-CMD-check.yaml)
[![Launch live app](https://img.shields.io/badge/Launch-Live%20App-2ea44f?logo=posit&logoColor=white)](https://019fabd0-6dc7-b38d-7605-290af14e8ceb.share.connect.posit.cloud/)
[![Shiny source](https://img.shields.io/badge/Shiny-App%20Source-0969da?logo=github&logoColor=white)](https://github.com/YisaAdeniyiAbolade/ladseir-shiny)

## Interactive Shiny application

Explore the LAD-SEIR methodology through the hosted interactive application:

**[Launch the LAD-SEIR Interactive Calibration and Forecasting Laboratory](https://019fabd0-6dc7-b38d-7605-290af14e8ceb.share.connect.posit.cloud/)**

The application supports data exploration, LAD and LSQ calibration, paired sensitivity analysis, simulation, forecasting, predictive intervals, and reproducible downloads.

**[View the Shiny application source code](https://github.com/YisaAdeniyiAbolade/ladseir-shiny)**

`ladseir` is an R package and reproducibility repository for calibrating time-varying susceptible-exposed-infectious-removed (SEIR) models to reporting-interval incidence. The software supports least absolute deviations (LAD) and least squares (LSQ), constrained multistart optimization, simulation, forecasting, predictive intervals, and diagnostic analysis.

The repository provides two integrated components:

1. an installable R package for applying the LAD-SEIR methodology; and
2. the complete code, settings, data, summarized outputs, and cluster workflow used for the accompanying manuscript.

LAD is implemented as a robustness and sensitivity-analysis criterion. LAD and LSQ are evaluated under identical computational settings when paired comparisons are requested.

## Installation

Install the package directly from GitHub:

```r
install.packages("remotes")
remotes::install_github("YisaAdeniyiAbolade/lad-seir-calibration")
```

Load the package:

```r
library(ladseir)
```

## Example

The package includes the four released synthetic RAPIDD Ebola scenarios analyzed in the manuscript.

```r
library(ladseir)

data <- ladseir_example_data(1)
training <- data[1:20, ]

settings <- ladseir_settings(
  population = 4499621,
  starting_values = 3,
  maximum_iterations = 1000
)

fit <- fit_lad_seir(
  observed = training$cases,
  interval_end_times = training$interval_end_time,
  driver = "logistic_decline",
  loss = "LAD",
  settings = settings,
  seed = 20260627
)

fit
summary(fit)
forecast_lad_seir(fit, horizon = 3, draws = 500, seed = 20260627)
```

A paired LAD-LSQ comparison uses the same multistart values for both criteria:

```r
comparison <- compare_lad_lsq(
  observed = training$cases,
  interval_end_times = training$interval_end_time,
  driver = "logistic_decline",
  settings = settings,
  seed = 20260627
)

comparison
```

## Package interface

- `ladseir_settings()` configures population size, ODE tolerances, optimization starts, and iteration limits.
- `fit_lad_seir()` fits one LAD or LSQ model.
- `compare_lad_lsq()` fits LAD and LSQ using identical starting values.
- `forecast_lad_seir()` generates future mean incidence and predictive intervals.
- `simulate_ladseir()` simulates reporting-interval incidence.
- `ladseir_example_data()` loads one of the four bundled RAPIDD scenarios.

Supported transmission families are cosine turning-point, exponential, and logistic decline. Standard methods are provided for `print()`, `summary()`, `coef()`, `fitted()`, `residuals()`, `predict()`, and `plot()`.

## Reproducing the manuscript analyses

Install the analysis dependencies:

```bash
Rscript install_packages.R
```

Run the sequential workflow from the repository root:

```bash
Rscript run_analysis.R
```

The full analysis comprises 60 simulation conditions with 1,000 replications per condition, rolling-origin forecasting, bootstrap uncertainty analysis, identifiability diagnostics, and output aggregation. The Slurm workflow used for full-scale execution is:

```bash
bash cluster/submit_cluster.sh
```

Detailed execution instructions are provided in [REPRODUCIBILITY.md](REPRODUCIBILITY.md). The principal manuscript outputs are indexed in [RESULTS_GUIDE.md](RESULTS_GUIDE.md).

## Repository organization

- `R/` contains the package implementation and reusable statistical functions.
- `man/`, `tests/`, `vignettes/`, `DESCRIPTION`, and `NAMESPACE` define and validate the R package.
- `data/ebola_scenarios/` contains the released analysis datasets.
- `inst/extdata/` contains package-accessible copies of the RAPIDD scenarios.
- `analysis_settings.R`, `run_analysis.R`, and `cluster/` define the manuscript workflow.
- `output/` contains the manuscript tables, figures, diagnostics, task-level results, and execution records.
- `scripts/` contains package validation and smoke-test utilities.

## Validation

The repository includes automated unit tests, numerical smoke tests, and GitHub Actions checks for Windows, macOS, and Linux.

On Windows PowerShell:

```powershell
powershell -ExecutionPolicy Bypass -File .\scripts\validate_package_windows.ps1
```

On macOS or Linux:

```bash
Rscript install_packages.R --development
Rscript scripts/validate_package.R
```

The validator builds the source package, runs `R CMD check`, installs the package into an isolated temporary library, and executes synthetic and RAPIDD analyses spanning all three transmission families.

## Reproducibility records

The repository includes all summarized results reported in the manuscript and the complete code, settings, data, and deterministic seed scheme required to regenerate the full replication-level output. The replication-level simulation file is generated by the supplied simulation and aggregation workflow and is excluded from ordinary Git history because it exceeds GitHub's per-file size limit.

## Citation

Package citation information is available in R:

```r
citation("ladseir")
```

## License

This project is distributed under the GNU General Public License, version 3 or later.
