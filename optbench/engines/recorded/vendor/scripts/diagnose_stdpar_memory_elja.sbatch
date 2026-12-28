#!/usr/bin/env bash
#SBATCH --job-name=gpr-stdpar-memory
#SBATCH --partition=gpu-8xA100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=24G
#SBATCH --time=00:10:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source_root=${GPR_GPU_SOURCE_ROOT:?}
reference=${GPR_REFERENCE_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
output="$repro/results/gpu-memory-${SLURM_JOB_ID:?}"
mkdir -p "$output"
cd "$output"
exec > >(tee "$output/run.log") 2>&1
trap 'status=$?; printf "%s\n" "$status" > "$output/exit-status"' EXIT
export PATH="$prefix/bin:$PATH" OPAL_PREFIX="$prefix"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
purelib=$("$prefix/bin/python" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
runtime="$reference/build-native"
export LD_LIBRARY_PATH="$runtime/lib:$prefix/lib:$purelib/torch/lib:${LD_LIBRARY_PATH:-}"
binary="$source_root/build-stdpar-gpu/benchmark_environment"
plugin="$source_root/build-stdpar-gpu/libgpr_stdpar_environment.so"
sha256sum "$binary" "$plugin" "$runtime/lib/libgpr_optim.so" > programs.sha256
nvidia-smi -q > gpu.txt
debugger=${GPR_GPU_DEBUGGER:?Set the debugger executable present on compute nodes}
"$debugger" --version > debugger-version.txt
status=0
"$debugger" --batch --return-child-result \
    -ex 'set pagination off' -ex 'set print thread-events off' \
    -ex run -ex 'thread apply all bt' -ex 'info registers' -ex 'info sharedlibrary' \
    --args "$binary" "$output/debug.bin" --configurations=24 --features=4096 \
    --gpu-library="$plugin" > debugger.txt 2>&1 || status=$?
printf '%s\n' "$status" > debugger-status
sanitizer=${GPR_COMPUTE_SANITIZER:?}
memcheck=0
"$sanitizer" --tool memcheck --error-exitcode=91 --log-file "$output/memcheck.log" \
    "$binary" "$output/memcheck.bin" --configurations=24 --features=4096 \
    --gpu-library="$plugin" > memcheck.json 2>memcheck-stderr.txt || memcheck=$?
printf '%s\n' "$memcheck" > memcheck-status
if (( memcheck != 0 )); then exit "$memcheck"; fi
exit "$status"
