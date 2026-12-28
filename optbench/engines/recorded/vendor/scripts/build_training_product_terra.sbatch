#!/usr/bin/env bash
#SBATCH --job-name=gpr-training-product
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=12G
#SBATCH --time=02:00:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
gpu_prefix=${GPR_GPU_PREFIX:?Set GPR_GPU_PREFIX to the CUDA toolkit}
build=${GPR_TRAINING_BUILD_DIR:-$source_root/build-training-product}
source "$repro/scripts/native_source_lock.sh"
export PATH="$gpu_prefix/bin:$PATH"
export LD_LIBRARY_PATH="$gpu_prefix/lib:$gpu_prefix/lib64:${LD_LIBRARY_PATH:-}"
if [[ -n ${GPR_SOURCE_ARCHIVE:-} ]]; then
    if [[ -n ${GPR_SOURCE_SHA256:-} ]]; then
        printf '%s  %s\n' "$GPR_SOURCE_SHA256" "$GPR_SOURCE_ARCHIVE" | sha256sum --check
    fi
    bash "$repro/scripts/stage_native_source.sh" "$GPR_SOURCE_ARCHIVE" "$source_root"
fi
revision=ce63fe92c2de14b89b364f805cd27911fcf0d668
checksum=c03750ea1c892593b56f9a445b553bc798fb5272bf3fa1755da8749088ba34ee
mkdir -p "$build/_deps"
archive="$build/_deps/GEMMul8-$revision.tar.gz"
if [ ! -f "$archive" ]; then
    curl --fail --location --retry 3 --cacert "$gpu_prefix/ssl/cacert.pem" "https://codeload.github.com/RIKEN-RCCS/GEMMul8/tar.gz/$revision" -o "$archive"
fi
printf '%s  %s\n' "$checksum" "$archive" | sha256sum --check
if [ ! -d "$build/_deps/GEMMul8-$revision" ]; then
    tar -xzf "$archive" -C "$build/_deps"
fi
gemmul8="$build/_deps/GEMMul8-$revision"
host_cxx="$gpu_prefix/bin/x86_64-conda-linux-gnu-c++"
test -x "$host_cxx"
architecture=${GPR_CUDA_ARCH:-$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | head -n 1 | tr -d '.')}
make -C "$gemmul8" -j "${SLURM_CPUS_PER_TASK:-4}" BACKEND=cuda CUDA_PATH="$gpu_prefix" GPU_ARCH="$architecture" OPS=gemm OZ2_BACKENDS=INT8 ARCH="-gencode arch=compute_$architecture,code=sm_$architecture -gencode arch=compute_$architecture,code=compute_$architecture" COMPILER="nvcc -ccbin $host_cxx" lib/libgemmul8.a
cmake -S "$source_root/gpr/linalg/gemmul8" -B "$build" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$host_cxx" \
    -DCMAKE_CUDA_HOST_COMPILER="$host_cxx" -DCMAKE_CUDA_COMPILER="$gpu_prefix/bin/nvcc" \
    -DCMAKE_CUDA_ARCHITECTURES="$architecture" -DCUDAToolkit_ROOT="$gpu_prefix" \
    -DGEMMUL8_ROOT="$gemmul8" -DGPR_GEMMUL8_REVISION="$revision"
cmake --build "$build" --parallel "${SLURM_CPUS_PER_TASK:-4}"
sha256sum "$archive" "$gemmul8/lib/libgemmul8.a" "$build/libgpr_training_product.so" > "$build/sha256sums.txt"
nvidia-smi > "$build/device.txt"
