#!/usr/bin/env bash
#SBATCH --job-name=gpr-posterior-fidelity
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin posterior-fidelity "$@"
python "$repro/scripts/build_basis_benchmark.py" \
    "${1:-$repro/analysis/audit_active_posterior_forces.cpp}"
"$output/basis_operations" > "$output/measurements.jsonl"
cat "$output/measurements.jsonl"
