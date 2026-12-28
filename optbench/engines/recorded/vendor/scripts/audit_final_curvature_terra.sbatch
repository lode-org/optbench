#!/usr/bin/env bash
#SBATCH --job-name=gpr-final-curvature
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin final-curvature "$@"
python "$repro/analysis/audit_final_dimer_curvature.py" "$@" --output "$output/final-curvature.json"
