#!/bin/bash
#SBATCH --job-name=LAD_simulation
#SBATCH --array=1-60%12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G
#SBATCH --time=1-00:00:00
#SBATCH --output=cluster_logs/simulation_%A_%a.out
#SBATCH --error=cluster_logs/simulation_%A_%a.err

set -euo pipefail
module load r/4.5.0
cd "${SLURM_SUBMIT_DIR}"
export ANALYSIS_STAGE=simulation
export ANALYSIS_TASK_ID="${SLURM_ARRAY_TASK_ID}"
export ANALYSIS_CORES="${SLURM_CPUS_PER_TASK}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
Rscript run_analysis.R
