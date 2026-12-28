#!/usr/bin/env bash
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source_root=${GPR_GPU_SOURCE_ROOT:?}
reference=${GPR_REFERENCE_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
output=${GPR_GPU_LINK_RECORD:?}
mkdir -p "$output"
exec > >(tee "$output/run.log") 2>&1
trap 'status=$?; printf "%s\n" "$status" > "$output/exit-status"' EXIT
export PATH="$prefix/bin:$PATH" OPAL_PREFIX="$prefix"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
purelib=$("$prefix/bin/python" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
runtime="$reference/build-native"
export LD_LIBRARY_PATH="$runtime/lib:$prefix/lib:$purelib/torch/lib:${LD_LIBRARY_PATH:-}"
plugin="$source_root/build-stdpar-gpu/libgpr_stdpar_environment.so"
binary="$source_root/build-stdpar-gpu/benchmark_environment"
sha256sum "$binary" "$plugin" > "$output/programs.sha256"
ldd "$binary" > "$output/host-dependencies.txt"
ldd "$plugin" > "$output/gpu-dependencies.txt"
export LD_DEBUG=bindings LD_DEBUG_OUTPUT="$output/bindings"
timeout --signal=TERM --kill-after=5 30 "$binary" "$output/covariance.bin" --configurations=6 --features=512 --gpu-library="$plugin"
