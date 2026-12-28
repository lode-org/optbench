#!/usr/bin/env bash
#SBATCH --job-name=gpr-likelihood-diagonal
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin likelihood-diagonal "$@"
python "$repro/scripts/build_basis_benchmark.py" \
    "$repro/analysis/benchmark_likelihood_diagonal.cpp"
"$output/basis_operations" > "$output/measurements.jsonl"
cat "$output/measurements.jsonl"
