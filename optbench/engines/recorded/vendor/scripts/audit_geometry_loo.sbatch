#!/usr/bin/env bash
#SBATCH --job-name=gpr-geometry-loo
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin geometry-loo "$@"
sha256sum "$1" > "$output/input.sha256"
cp "$1" "$output/conditional-input.txt"
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/audit_geometry_loo.cpp"
"$output/basis_operations" "$1" > "$output/measurements.txt"
