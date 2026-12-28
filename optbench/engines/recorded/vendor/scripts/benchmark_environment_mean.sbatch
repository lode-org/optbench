#!/usr/bin/env bash
#SBATCH --job-name=gpr-environment-mean
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin environment-mean
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/benchmark_environment_mean.cpp"
for threads in 1 4; do
    "$output/basis_operations" "$output/threads${threads}.json" 24 4096 "$threads"
done
