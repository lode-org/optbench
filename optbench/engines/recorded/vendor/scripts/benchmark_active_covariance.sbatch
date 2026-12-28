#!/usr/bin/env bash
#SBATCH --job-name=gpr-active-covariance
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin active-covariance
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/benchmark_active_covariance.cpp"
affinity=()
if [[ -n ${GPR_BENCHMARK_CPUS:-} ]]; then
    affinity=(taskset -c "$GPR_BENCHMARK_CPUS")
fi
lscpu --json > "$output/cpu.json"
printf '%s\n' "${GPR_BENCHMARK_CPUS:-allocation}" > "$output/cpu-selection.txt"
"${affinity[@]}" "$output/basis_operations" "$repro/analysis/fixtures/hydro_pair_covariance.txt" | tee "$output/timings.jsonl"
