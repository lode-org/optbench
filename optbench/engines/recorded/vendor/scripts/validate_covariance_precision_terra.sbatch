#!/usr/bin/env bash
#SBATCH --job-name=gpr-covariance-precision
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin covariance "$@"
snapshot=${1:?Provide the retained GP objective snapshot}
test -f "$snapshot"
export CUDA_VISIBLE_DEVICES=""
validator="$repro/analysis/verify_covariance_precision.cpp"
"$CXX" -std=c++20 -O2 -DEIGEN_DONT_PARALLELIZE -I"$prefix/include/eigen3" \
    "$validator" -o "$output/verify_covariance_precision"
sha256sum "$@" "$validator" "$output/verify_covariance_precision" > "$output/inputs.sha256"
"$output/verify_covariance_precision" "$@" > "$output/precision.jsonl"
