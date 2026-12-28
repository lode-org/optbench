#!/usr/bin/env bash
#SBATCH --job-name=gpr-tracking-build
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source "$repro/scripts/native_environment.sh"
source "$repro/scripts/native_source_lock.sh"
output="$repro/results/native-validation/tracking-build-$SLURM_JOB_ID"
mkdir -p "$output"
sha256sum "$repro/analysis/benchmark_tracking_streams.cpp" \
    "$GPR_SOURCE_ROOT/gpr/auxiliary/MlflowFileStore.cpp" \
    "$GPR_SOURCE_ROOT/gpr/auxiliary/MlflowFileStore.h" > "$output/sources.sha256"
"$CXX" -std=c++20 -O3 -I"$GPR_ENV_PREFIX/include/eigen3" -I"$GPR_SOURCE_ROOT" \
    "$repro/analysis/benchmark_tracking_streams.cpp" \
    "$GPR_SOURCE_ROOT/gpr/auxiliary/MlflowFileStore.cpp" -pthread \
    -o "$output/benchmark_tracking"
sha256sum "$output/benchmark_tracking" > "$output/program.sha256"
"$output/benchmark_tracking" "$output/store" | tee "$output/timings.jsonl"
