#!/usr/bin/env bash
#SBATCH --job-name=gpr-curvature-spacing
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
export CUDA_VISIBLE_DEVICES=""
output="$GPR_REPRO_ROOT/results/native-validation/curvature-spacing-$SLURM_JOB_ID"
mkdir -p "$output"
exec > >(tee -a "$output/run.log") 2>&1
python "$GPR_REPRO_ROOT/analysis/audit_curvature_spacing.py" "$@" --output "$output"
