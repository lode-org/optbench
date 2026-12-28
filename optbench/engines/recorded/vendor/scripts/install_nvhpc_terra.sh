#!/usr/bin/env bash
# Install the pinned NVIDIA compiler in the GP project toolchain.
set -euo pipefail
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
package=nvhpc_2026_265_Linux_x86_64_cuda_13.2
stage="$source_root/build/nvhpc-sdk"
prefix="$source_root/.pixi/envs/nvhpc"
url="https://developer.download.nvidia.com/hpc-sdk/26.5/$package.tar.gz"
mkdir -p "$stage" "$prefix"
cd "$stage"
if [[ ! -x "$prefix/Linux_x86_64/26.5/compilers/bin/nvc++" ]]; then
    curl --fail --location --retry 3 --continue-at - --output "$package.tar.gz" "$url"
    sha256sum "$package.tar.gz" > package.sha256
    tar -xzf "$package.tar.gz"
    env NVHPC_SILENT=true NVHPC_INSTALL_DIR="$prefix" NVHPC_INSTALL_TYPE=single \
        NVHPC_DEFAULT_CUDA=13.2 NVHPC_STDPAR_CUDACC=120 "$stage/$package/install"
fi
"$prefix/Linux_x86_64/26.5/compilers/bin/nvc++" --version | tee compiler-version.txt
printf '%s\n' "$url" > package-url.txt
