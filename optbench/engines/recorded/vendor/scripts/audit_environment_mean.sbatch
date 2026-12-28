#!/usr/bin/env bash
#SBATCH --job-name=gpr-environment-roundoff
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin environment-roundoff
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/audit_environment_mean.cpp"
"$output/basis_operations"
