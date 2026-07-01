# Reproducibility instructions

## 1. Software

The manuscript analysis used R 4.5.0 and the `deSolve` package. Exact recorded software information is available in:

- `output/tables/reproducibility_software_versions.csv`
- `output/logs/session_information_aggregate.txt`

Install required packages with:

```bash
Rscript install_packages.R
```

## 2. Analysis settings and seeds

All parameter bounds, starting-value rules, optimizer settings, simulation sizes, bootstrap sizes, forecast origins, horizons, and seed offsets are defined in `analysis_settings.R`.

Human-readable extracts are in:

- `output/tables/reproducibility_parameter_bounds.csv`
- `output/tables/reproducibility_starting_value_rules.csv`
- `output/tables/reproducibility_computational_settings.csv`
- `output/tables/reproducibility_random_seed_scheme.csv`

## 3. Local sequential execution

From the repository root:

```bash
Rscript run_analysis.R
```

This runs simulation, rolling-origin, bootstrap, diagnostic, and aggregation stages sequentially. It is much slower than the cluster workflow.

## 4. Alliance/Slurm execution

Submit the four array stages and dependent aggregation job:

```bash
bash cluster/submit_cluster.sh
```

The workflow submits:

- 60 simulation tasks;
- 32 rolling-origin tasks;
- 24 bootstrap tasks;
- 24 diagnostic tasks; and
- one aggregation task after all arrays succeed.

Monitor with:

```bash
squeue -u "$USER"
```

After completion, verify:

```bash
cat output/logs/run_status.txt
find output/task_results/simulation -name 'condition_*.csv' -size +100c | wc -l
```

The expected status is `Analysis completed successfully.` and the expected simulation file count is `60`.

## 5. Stage-specific execution

The Slurm scripts set `ANALYSIS_STAGE` and `ANALYSIS_TASK_ID`. The same interface can be used manually, for example:

```bash
ANALYSIS_STAGE=simulation ANALYSIS_TASK_ID=1 Rscript run_analysis.R
ANALYSIS_STAGE=rolling ANALYSIS_TASK_ID=1 Rscript run_analysis.R
ANALYSIS_STAGE=bootstrap ANALYSIS_TASK_ID=1 Rscript run_analysis.R
ANALYSIS_STAGE=diagnostics ANALYSIS_TASK_ID=1 Rscript run_analysis.R
ANALYSIS_STAGE=aggregate Rscript run_analysis.R
```

## 6. Generated outputs

- Final tables: `output/tables/`
- Final figures: `output/figures/`
- Task-level outputs: `output/task_results/`
- Logs and session records: `output/logs/`
- Resumable simulation checkpoints during a new run: `output/checkpoints/`

The full replication-level simulation files are provided as a GitHub Release asset because the concatenated CSV is larger than GitHub's per-file limit.
