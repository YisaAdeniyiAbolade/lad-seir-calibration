#!/bin/bash
#SBATCH --job-name=LAD_aggregate
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=cluster_logs/aggregate_%j.out
#SBATCH --error=cluster_logs/aggregate_%j.err

set -euo pipefail
module load r/4.5.0
cd "${SLURM_SUBMIT_DIR}"
export ANALYSIS_STAGE=aggregate
export ANALYSIS_CORES="${SLURM_CPUS_PER_TASK}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
Rscript run_analysis.R
