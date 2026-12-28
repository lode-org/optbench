#!/usr/bin/env bash
#SBATCH --job-name=gpr-conditional-gradient
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin conditional-gradient
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/benchmark_conditional_gradient.cpp"
for parameters in 4 16; do
    "$output/basis_operations" "$parameters" > "$output/parameters-$parameters.json"
done
