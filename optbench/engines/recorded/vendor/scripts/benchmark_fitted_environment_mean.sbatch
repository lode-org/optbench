#!/usr/bin/env bash
#SBATCH --job-name=gpr-fitted-mean
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin fitted-environment-mean
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/benchmark_fitted_environment_mean.cpp"
taskset -pc $$ > "$output/cpu-selection.txt"
lscpu -J > "$output/cpu.json"
for threads in 1 4; do
    "$output/basis_operations" "$repro/analysis/fixtures/hydro_pair_covariance.txt" "$threads" \
        > "$output/threads${threads}.jsonl"
done
