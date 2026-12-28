#!/usr/bin/env bash
#SBATCH --job-name=gpr-environment-fit
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin environment-fit "$@"
ninja -C "$GPR_BUILD_DIR" -j "${GPR_BUILD_JOBS:-4}" libgpr_optim.so
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/audit_environment_fit.cpp"
timeout 30 "$output/basis_operations"
