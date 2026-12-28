#!/usr/bin/env bash
#SBATCH --job-name=gpr-soft-saddle
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin soft-saddle "$@"
export CUDA_VISIBLE_DEVICES=""
python "$repro/analysis/audit_soft_saddle.py" --source "$source_root" --output "$output" "$@"
