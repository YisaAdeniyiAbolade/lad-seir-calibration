# Results guide

## Principal simulation files

- `simulation_design_conditions.csv` — the 60 combinations of transmission driver, epidemic phase, and reporting mechanism.
- `simulation_summary.csv` — aggregated performance across 1,000 replications per condition.
- `simulation_LAD_LSQ_paired_differences.csv` — paired LAD-minus-LSQ comparisons.
- `simulation_forecast_winner_map.csv` — method winners by condition, horizon, and metric.
- `simulation_parameter_recovery.csv` — parameter-recovery summaries.

The replication-level `simulation_replications.csv` and 60 condition-level CSVs are in the GitHub Release asset.

## RAPIDD applied forecasting

- `RAPIDD_scenario_summary.csv` — scenario metadata.
- `RAPIDD_fixed_origin_all_models.csv` — prespecified weeks 1–30 calibration and weeks 31–35 scoring example.
- `RAPIDD_rolling_origin_details.csv` — detailed forecasts and scores across endpoints 15–35.
- `RAPIDD_rolling_origin_summary.csv` and `RAPIDD_rolling_origin_summary_long.csv` — scenario/horizon summaries.

## Uncertainty and calibration diagnostics

- `RAPIDD_bootstrap_method_comparison.csv` — coverage, width, WIS, and PIT summaries for four uncertainty methods.
- `RAPIDD_bootstrap_parameter_intervals.csv` — parameter intervals.
- `RAPIDD_bootstrap_computational_diagnostics.csv` — convergence and computational diagnostics.
- `RAPIDD_identifiability_diagnostics.csv` — effective rank and condition numbers.
- `RAPIDD_sensitivity_singular_values.csv` — sensitivity-matrix singular values.
- `RAPIDD_profile_objectives.csv` — selected profile objective curves.
- `RAPIDD_fixed_rate_sensitivity.csv` — fixed progression/removal-rate sensitivity analysis.

## Reproducibility records

Files beginning with `reproducibility_` document parameter bounds, starts, seeds, software versions, and computational settings.
