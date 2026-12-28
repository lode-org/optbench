#!/usr/bin/env bash
#SBATCH --job-name=gpr-stdpar-gpu
#SBATCH --partition=gpu-2xA100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=24G
#SBATCH --time=00:45:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source_root=${GPR_GPU_SOURCE_ROOT:?}
reference=${GPR_REFERENCE_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
output="$repro/results/gpu-environment-${SLURM_JOB_ID:?}"
mkdir -p "$output"
cd "$output"
exec > >(tee "$output/run.log") 2>&1
trap 'status=$?; printf "%s\n" "$status" > "$output/exit-status"' EXIT
build="$source_root/build-stdpar-gpu"
plugin="$build/libgpr_stdpar_environment.so"
binary="$build/benchmark_environment"
export PATH="$prefix/bin:$PATH" OPAL_PREFIX="$prefix"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
purelib=$("$prefix/bin/python" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
runtime="$reference/build-native"
export LD_LIBRARY_PATH="$runtime/lib:$prefix/lib:$purelib/torch/lib:${LD_LIBRARY_PATH:-}"
test -s "$plugin"
test -x "$binary"
nvidia-smi -q > "$output/gpu.txt"
ldd "$binary" > "$output/host-dependencies.txt"
ldd "$plugin" > "$output/gpu-dependencies.txt"
sha256sum "$plugin" "$binary" "$runtime/lib/libgpr_optim.so" "$repro/analysis/benchmark_environment_kernel.cpp" > "$output/programs.sha256"
cp "$runtime/runtime.json" "$output/reference-runtime.json"
cp -a "${GPR_GPU_HOST_BUILD_RECORD:?}" "$output/host-build"
for fixture in small large; do
    if [ "$fixture" = small ]; then configurations=6; features=512
    else configurations=24; features=4096; fi
    "$binary" "$output/$fixture-cpu.bin" --configurations="$configurations" --features="$features" > "$output/$fixture-cpu.json"
    "$binary" "$output/$fixture-gpu.bin" --configurations="$configurations" --features="$features" --gpu-library="$plugin" > "$output/$fixture-gpu.json"
done
sanitizer=${GPR_COMPUTE_SANITIZER:?Set the allocated GPU memory checker}
"$sanitizer" --tool memcheck --error-exitcode=91 --log-file "$output/memcheck.log" \
        "$binary" "$output/memcheck.bin" --gpu-library="$plugin" > "$output/memcheck.json"
if command -v nsys > /dev/null; then
    nsys profile --trace=cuda,cublas --force-overwrite=true -o "$output/environment" \
        "$binary" "$output/profile.bin" --configurations=24 --features=4096 --gpu-library="$plugin" > "$output/profile.json"
fi
