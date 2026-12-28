#!/usr/bin/env bash
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source_root=${GPR_GPU_SOURCE_ROOT:?}
output="$repro/results/stdpar-compiler-${SLURM_JOB_ID:?}-${SLURM_STEP_ID:?}"
mkdir -p "$output"
exec > >(tee "$output/run.log") 2>&1
trap 'status=$?; printf "%s\n" "$status" > "$output/exit-status"' EXIT
compiler=${GPR_NVCXX:?Set GPR_NVCXX to the NVIDIA C++ compiler}
host_gcc=${GPR_HOST_GCC_ROOT:?Set GPR_HOST_GCC_ROOT to the NVIDIA host GCC toolchain}
export PATH="$host_gcc/bin:$PATH"
sysroot=${GPR_GPU_SYSROOT:?Set GPR_GPU_SYSROOT to the compiler target sysroot}
export NVLOCALRC="$output/target.rc"
printf 'set DEFSTDOBJDIR=%s/usr/lib64;\nset DEFLIBDIR=%s/usr/lib64;\n' "$sysroot" "$sysroot" > "$NVLOCALRC"
export NVHPC_CUDA_HOME=${GPR_CUDA_TOOLKIT:?Set GPR_CUDA_TOOLKIT to CUDA 12.2}
"$compiler" --version > "$output/compiler.txt"
build="$source_root/build-stdpar-gpu"
mkdir -p "$build"
command=("$compiler" -std=c++20 -stdpar=gpu -gpu=cc80,cuda12.2,managed,nofma -cudalib=cublas
         -idirafter "$sysroot/usr/include" -Wl,--sysroot="$sysroot"
         -Minfo=stdpar -O3 -shared -fpic -static-nvidia
         -Wl,-z,nodynamic-undefined-weak
         -Wl,-u,__cxa_finalize -Wl,-u,__pthread_key_create -Wl,-u,_environ
         -Wl,-u,__pgi_uacc_cudaMemAllocManaged -Wl,-u,__pgi_uacc_cudaMemFree
         -Wl,--version-script="$source_root/scripts/stdpar-environment.map"
         "$source_root/gpr/covariance_functions/EnvironmentStdparGpu.cpp"
         -o "$build/libgpr_stdpar_environment.so")
printf '%q ' "${command[@]}" > "$output/command.txt"
printf '\n' >> "$output/command.txt"
"${command[@]}"
sha256sum "$build/libgpr_stdpar_environment.so" > "$output/library.sha256"
ldd "$build/libgpr_stdpar_environment.so" > "$output/dependencies.txt"
nm -D --defined-only "$build/libgpr_stdpar_environment.so" | awk '$2 != "A" {sub(/@.*/, "", $3); print $3}' | LC_ALL=C sort > "$output/exported-symbols.txt"
printf '%s\n' gpr_stdpar_environment_blocks_v1 gpr_stdpar_environment_create_v1 gpr_stdpar_environment_destroy_v1 > "$output/expected-symbols.txt"
diff -u "$output/expected-symbols.txt" "$output/exported-symbols.txt"
sha256sum "$source_root/gpr/covariance_functions/EnvironmentStdparGpu.cpp" "$source_root/scripts/stdpar-environment.map" > "$output/source.sha256"

nm --defined-only "$build/libgpr_stdpar_environment.so" > "$output/defined-symbols.txt"
awk '$3 ~ /^__pgi_uacc_cudaMem(AllocManaged|Free)$/ { found++ } END { exit(found != 2) }' "$output/defined-symbols.txt"

nm -D --undefined-only "$build/libgpr_stdpar_environment.so" > "$output/undefined-symbols.txt"
awk '$1 ~ /^[wv]$/ { invalid=1 } END { exit invalid }' "$output/undefined-symbols.txt"
