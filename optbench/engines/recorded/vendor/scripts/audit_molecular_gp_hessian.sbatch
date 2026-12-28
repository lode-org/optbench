#!/usr/bin/env bash
#SBATCH --job-name=gpr-molecular-hessian
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin molecular-hessian "$@"
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/audit_molecular_gp_hessian.cpp"
"$output/basis_operations" "${1:-$repro/analysis/fixtures/hydro_pair_covariance.txt}" "${@:2}" | tee "$output/hessian.jsonl"
