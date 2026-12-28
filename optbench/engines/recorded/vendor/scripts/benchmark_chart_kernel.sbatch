#!/usr/bin/env bash
#SBATCH --job-name=gpr-chart-kernel
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin chart-kernel
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/benchmark_chart_kernel.cpp"
"$output/basis_operations" "$output/matrices.bin" > "$output/measurements.jsonl"
