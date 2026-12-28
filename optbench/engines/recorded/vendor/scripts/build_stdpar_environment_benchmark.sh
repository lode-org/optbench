#!/usr/bin/env bash
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source_root=${GPR_GPU_SOURCE_ROOT:?}
reference=${GPR_REFERENCE_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
output=${GPR_GPU_HOST_BUILD_RECORD:?}
build="$source_root/build-stdpar-gpu"
mkdir -p "$build" "$output"
exec > >(tee "$output/run.log") 2>&1
trap 'status=$?; printf "%s\n" "$status" > "$output/exit-status"' EXIT
export PATH="$prefix/bin:$PATH" OPAL_PREFIX="$prefix"
export OMPI_CXX="$prefix/bin/x86_64-conda-linux-gnu-c++"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
purelib=$("$prefix/bin/python" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
runtime="$reference/build-native"
export LD_LIBRARY_PATH="$runtime/lib:$prefix/lib:$purelib/torch/lib:${LD_LIBRARY_PATH:-}"
binary="$build/benchmark_environment"
simd_baseline=${GPR_REFERENCE_SIMD_BASELINE:?Set the production library SIMD baseline}
"$OMPI_CXX" -std=c++20 -I"$prefix/include/eigen3" -dM -E -include Eigen/Core -x c++ /dev/null > "$output/default-eigen-macros.txt"
"$OMPI_CXX" -std=c++20 "-march=$simd_baseline" -I"$prefix/include/eigen3" -dM -E -include Eigen/Core -x c++ /dev/null > "$output/reference-eigen-macros.txt"
command=("$prefix/bin/mpicxx" -std=c++20 -O3 -ffp-contract=off "-march=$simd_baseline"
         -DGPR_HAVE_MPI -DGPR_LINALG_SCALAPACK -DGPR_BENCH_STDPAR_GPU
         -I"$source_root" -I"$reference" -I"$prefix/include/eigen3" -I"$prefix/include"
         -I"$reference/subprojects/minimage/include"
         -I"$source_root/gpr/covariance_functions"
         "$repro/analysis/benchmark_environment_kernel.cpp"
         -L"$runtime/lib" -Wl,-rpath,"$runtime/lib" -lgpr_optim
         -Wl,--allow-shlib-undefined -ldl -o "$binary")
printf '%q ' "${command[@]}" > "$output/host-build-command.txt"
printf '\n' >> "$output/host-build-command.txt"
"${command[@]}"
ldd "$binary" > "$output/host-dependencies.txt"
sha256sum "$binary" "$runtime/lib/libgpr_optim.so" "$repro/analysis/benchmark_environment_kernel.cpp" > "$output/programs.sha256"
cp "$runtime/runtime.json" "$output/reference-runtime.json"
timeout --signal=TERM --kill-after=5 30 "$binary" "$output/cpu-reference.bin" --configurations=6 --features=512 > "$output/cpu-reference.json"
