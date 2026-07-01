# LAD versus LSQ calibration of time-varying SEIR models

This repository contains the **R code, released RAPIDD scenario data, analysis settings, seed scheme, final tables, figures, and supporting results** for the manuscript on least absolute deviations (LAD) versus least squares (LSQ) calibration of time-varying SEIR models.

LAD is used here as a robustness and sensitivity-analysis option, not as a universal replacement for LSQ. The study evaluates when changing residual weighting materially affects SEIR calibration and short-horizon forecasts under controlled reporting anomalies and in four synthetic RAPIDD Ebola forecasting scenarios.

## Repository contents

- `R/` — SEIR model, calibration losses, optimization, baselines, bootstrap methods, diagnostics, simulations, applied analysis, figures, and aggregation.
- `cluster/` — Slurm array scripts used for the full Alliance cluster run.
- `data/ebola_scenarios/` — four released weekly synthetic RAPIDD Ebola scenarios.
- `analysis_settings.R` — all design parameters, bounds, seeds, bootstrap sizes, origins, horizons, and output paths.
- `run_analysis.R` — sequential or stage-specific analysis entry point.
- `output/tables/` — final summarized simulation, rolling-origin, uncertainty, identifiability, sensitivity, and reproducibility tables.
- `output/figures/` — all generated manuscript and supplementary figures.
- `output/task_results/` — task-level rolling-origin, bootstrap, and diagnostic outputs.
- `output/logs/` — completion status and representative session/settings records.
- `REPRODUCIBILITY.md` — exact instructions for local and Slurm execution.
- `RESULTS_GUIDE.md` — a guide to the principal output files.

## Full replication-level results

The complete Monte Carlo replication-level output is distributed as the GitHub Release asset **`LAD_SEIR_full_replication_results.zip`** because the concatenated CSV exceeds GitHub's 100 MB per-file limit. The main repository contains all summarized results used in the manuscript and the complete code needed to regenerate the raw files.

## Quick start

Requirements:

- R 4.5.0 or a compatible recent R release
- R package `deSolve`

Install the package:

```bash
Rscript install_packages.R
```

Run the complete analysis sequentially:

```bash
Rscript run_analysis.R
```

The full 60-condition, 1,000-replication analysis is computationally intensive. The Slurm workflow used for the manuscript is:

```bash
bash cluster/submit_cluster.sh
```

See [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) for stage-specific execution, output verification, and seed details.

## Main analysis components

1. Phase-aware Monte Carlo forecasts at early growth, near peak, early decline, and late decline, with horizons 1, 3, 5, and 10.
2. Five reporting mechanisms: clean negative-binomial observations, isolated positive spikes, backlog release, temporary underreporting with delayed release, and serially correlated reporting error.
3. Cosine turning-point, exponential, and logistic-decline transmission specifications.
4. Rolling-origin evaluation of four synthetic RAPIDD scenarios at endpoints 15–35 and horizons 1–5.
5. Naive and recent-window exponential-growth baselines.
6. IID residual, wild residual, moving-block residual, and negative-binomial parametric uncertainty procedures.
7. Sensitivity singular values, condition numbers, profile objectives, and fixed-rate sensitivity analyses.

## Reproducibility status

The archived cluster run completed all 60 simulation conditions and the rolling-origin, bootstrap, diagnostic, and aggregation stages successfully. The completion record is in `output/logs/run_status.txt`.

## Data and code availability

All released data and reproducible analysis code are provided in this repository. Complete replication-level Monte Carlo results are attached to the repository's Releases page. No confidential or individually identifiable data are used.

## Contact

Yisa Adeniyi Abolade
