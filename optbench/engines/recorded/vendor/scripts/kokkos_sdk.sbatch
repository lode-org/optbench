#!/usr/bin/env bash
#SBATCH --job-name=gpridge-kokkos-sdk
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=01:30:00
# Build the Kokkos and Kokkos Kernels libraries that the matched-search
# runtimes link, for one execution space, on any host.
#
#   sbatch [-p PARTITION] scripts/kokkos_sdk.sbatch serial|cuda
#
# GPR_SEARCH_ROOT is the campaign tree and GPR_SEARCH_ENV the toolchain
# environment, as in device_search_build.sbatch. For cuda:
#   GPR_SEARCH_CUDA_PREFIX    the CUDA toolkit (bin/nvcc, lib64)
#   GPR_SEARCH_CUDA_HOST_CXX  the host C++ compiler nvcc drives
#   GPR_KOKKOS_CUDA_ARCH      the Kokkos architecture, e.g. AMPERE80, HOPPER90
# The record is $GPR_SEARCH_ROOT/campaigns/kokkos-DEVICE-JOBID with
# kokkos-sdk.tar.gz; device_search_build.sbatch takes it as
# GPR_SEARCH_KOKKOS_CUDA_SDK or GPR_SEARCH_KOKKOS_SERIAL_SDK. No device is
# needed: nothing is run.
set -euo pipefail
device=${1:?serial or cuda}
[[ $device == serial || $device == cuda ]]
root=${GPR_SEARCH_ROOT:?campaign tree}
prefix=${GPR_SEARCH_ENV:?toolchain environment}
jobs=${SLURM_CPUS_PER_TASK:-8}
# device_search_build.sbatch rewrites this path inside the installed CMake
# files, so its form is fixed.
work=/tmp/gpridge-kokkos-$SLURM_JOB_ID
record=$root/campaigns/kokkos-$device-$SLURM_JOB_ID
mkdir -m 700 "$work"
mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
cp "$0" "$record/run.sbatch"
cleanup() {
 status=$?
 set +e
 printf '%s\n' "$status" > "$record/exit-code"
 if test -d "$work/install"; then tar -czf "$record/kokkos-sdk.tar.gz" -C "$work" install; sha256sum "$record/kokkos-sdk.tar.gz" > "$record/kokkos-sdk.sha256"; fi
 case $work in /tmp/gpridge-kokkos-$SLURM_JOB_ID) python3 -c 'import shutil,sys; shutil.rmtree(sys.argv[1], ignore_errors=True)' "$work" ;; esac
}
trap cleanup EXIT
export PATH="$prefix/bin:$PATH" TMPDIR=$work
lscpu > "$record/cpu.txt"
cat > "$work/archives.sha256" <<'SUMS'
491fe02cb127559dd3c996f6693686f1eab00a53fd5c184e18e663896884175e  kokkos-5.2.2.tar.gz
116e0844bc9a61d98d5dd4d8604d56b3b9dea61e2a2fe070b180b007be0d83e3  kokkos-kernels-5.2.2.tar.gz
SUMS
cd "$work"
curl -fsSL -o kokkos-5.2.2.tar.gz https://github.com/kokkos/kokkos/archive/refs/tags/5.2.2.tar.gz
curl -fsSL -o kokkos-kernels-5.2.2.tar.gz https://github.com/kokkos/kokkos-kernels/archive/refs/tags/5.2.2.tar.gz
sha256sum -c archives.sha256 | tee "$record/input-checksums.txt"
for package in kokkos kokkos-kernels; do tar -xzf "$package-5.2.2.tar.gz"; done
compiler=$prefix/bin/x86_64-conda-linux-gnu-c++
flags=()
gpu_flags=()
tpl_flags=()
if [[ $device == cuda ]]; then
 host_compiler=${GPR_SEARCH_CUDA_HOST_CXX:?host C++ compiler for nvcc}
 cuda_prefix=${GPR_SEARCH_CUDA_PREFIX:?CUDA toolkit}
 arch=${GPR_KOKKOS_CUDA_ARCH:?Kokkos architecture of the device}
 "$host_compiler" --version | head -1 | tee "$record/host-compiler.txt"
 "$cuda_prefix/bin/nvcc" --version | tail -2 | tee "$record/nvcc.txt"
 export PATH="$cuda_prefix/bin:$PATH"
 export NVCC_WRAPPER_DEFAULT_COMPILER=$host_compiler CUDA_ROOT=$cuda_prefix
 export CUDA_CACHE_PATH=$work/cuda-cache
 export LD_LIBRARY_PATH="$prefix/lib:$cuda_prefix/lib64:${LD_LIBRARY_PATH:-}"
 compiler=$work/kokkos-5.2.2/bin/nvcc_wrapper
 sysroot=$("$prefix/bin/x86_64-conda-linux-gnu-c++" -print-sysroot)
 flags=("-DCMAKE_CXX_FLAGS=--sysroot=$sysroot")
 gpu_flags=(-DKokkos_ENABLE_CUDA=ON "-DKokkos_ARCH_$arch=ON")
 tpl_flags=(-DKokkosKernels_ENABLE_TPL_CUBLAS=ON -DKokkosKernels_ENABLE_TPL_CUSOLVER=OFF -DKokkosKernels_ENABLE_TPL_CUSPARSE=OFF)
fi
cmake -S "$work/kokkos-5.2.2" -B "$work/kokkos-5.2.2/build" -G Ninja \
 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=20 -DBUILD_SHARED_LIBS=ON \
 -DCMAKE_INSTALL_PREFIX="$work/install" -DCMAKE_INSTALL_LIBDIR=lib64 -DCMAKE_CXX_COMPILER="$compiler" \
 -DKokkos_ENABLE_SERIAL=ON -DKokkos_ENABLE_OPENMP=OFF -DKokkos_ENABLE_TESTS=OFF \
 -DKokkos_ENABLE_DEBUG_BOUNDS_CHECK=ON "${flags[@]}" "${gpu_flags[@]}" > "$record/core-configure.log" 2>&1
cmake --build "$work/kokkos-5.2.2/build" -j"$jobs" > "$record/core-build.log" 2>&1
cmake --install "$work/kokkos-5.2.2/build" > "$record/core-install.log" 2>&1
cmake -S "$work/kokkos-kernels-5.2.2" -B "$work/kokkos-kernels-5.2.2/build" -G Ninja \
 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=20 -DBUILD_SHARED_LIBS=ON \
 -DCMAKE_INSTALL_PREFIX="$work/install" -DCMAKE_INSTALL_LIBDIR=lib64 -DCMAKE_PREFIX_PATH="$work/install;$prefix" \
 -DCMAKE_CXX_COMPILER="$compiler" -DKokkosKernels_ENABLE_ALL_COMPONENTS=OFF -DKokkosKernels_ENABLE_COMPONENT_BLAS=ON \
 -DKokkosKernels_ENABLE_TESTS=OFF -DKokkosKernels_ENABLE_EXAMPLES=OFF \
 -DKokkosKernels_INST_DOUBLE=ON -DKokkosKernels_INST_FLOAT=OFF \
 -DKokkosKernels_INST_COMPLEX_FLOAT=OFF -DKokkosKernels_INST_COMPLEX_DOUBLE=OFF \
 -DKokkosKernels_INST_LAYOUTRIGHT=OFF "${flags[@]}" "${tpl_flags[@]}" > "$record/kernels-configure.log" 2>&1
cmake --build "$work/kokkos-kernels-5.2.2/build" -j"$jobs" > "$record/kernels-build.log" 2>&1
cmake --install "$work/kokkos-kernels-5.2.2/build" > "$record/kernels-install.log" 2>&1
cp "$work/kokkos-5.2.2/build/CMakeCache.txt" "$record/core-cache.txt"
ls "$work/install/lib64" | head -20
echo KOKKOS_SDK_BUILT
