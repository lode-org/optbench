#!/usr/bin/env bash
#SBATCH --job-name=gpr-curvature-metric
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:02:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
output="$GPR_REPRO_ROOT/results/native-validation/curvature-metric-$SLURM_JOB_ID"
mkdir -p "$output"
exec > >(tee -a "$output/run.log") 2>&1
python "$GPR_REPRO_ROOT/analysis/compare_stored_curvature_preconditioners.py" "$@" --output "$output/metrics.json"
