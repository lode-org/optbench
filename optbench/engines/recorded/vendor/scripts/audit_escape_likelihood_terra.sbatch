#!/usr/bin/env bash
#SBATCH --job-name=gpr-escape-likelihood
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin escape-likelihood "$@"
"$repro/.venvs/native-descriptors/bin/python" "$repro/analysis/audit_escape_likelihood.py" \
    "$1" --output "$output/likelihood.json"
