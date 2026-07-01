#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p cluster_logs output/task_results output/checkpoints output/logs output/tables output/figures

simulation_job=$(sbatch --parsable cluster/run_simulation_array.sh)
rolling_job=$(sbatch --parsable cluster/run_rolling_array.sh)
bootstrap_job=$(sbatch --parsable cluster/run_bootstrap_array.sh)
diagnostics_job=$(sbatch --parsable cluster/run_diagnostics_array.sh)
aggregate_job=$(sbatch --parsable --dependency=afterok:${simulation_job}:${rolling_job}:${bootstrap_job}:${diagnostics_job} cluster/run_aggregate.sh)

cat <<REPORT
Submitted revised LAD/LSQ analysis.
Simulation array:  ${simulation_job}
Rolling array:     ${rolling_job}
Bootstrap array:   ${bootstrap_job}
Diagnostics array: ${diagnostics_job}
Aggregation job:   ${aggregate_job}

The aggregation job will start only after all four arrays complete successfully.
REPORT
