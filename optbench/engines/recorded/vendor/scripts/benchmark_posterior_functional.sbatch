#!/usr/bin/env bash
#SBATCH --job-name=gpr-functional-variance
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin posterior-functional "$@"
python "$repro/scripts/build_basis_benchmark.py" \
    "$repro/analysis/benchmark_posterior_functional.cpp"
"$output/basis_operations" "$repro/analysis/fixtures/hydro_pair_covariance.txt" \
    > "$output/measurements.jsonl"
cat "$output/measurements.jsonl"
