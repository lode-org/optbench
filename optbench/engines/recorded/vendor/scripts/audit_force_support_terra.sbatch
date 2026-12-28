#!/usr/bin/env bash
#SBATCH --job-name=gpr-force-support
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin force-support "$@"
python "$repro/analysis/audit_force_support.py" "$@" --output "$output/force-support.json"
