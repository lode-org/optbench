#!/usr/bin/env bash
#SBATCH --job-name=gpr-retained-fit
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=01:00:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin fit-replay "$@"
product_uses_gpu=$(python -c 'import sys; sys.path.insert(0, sys.argv[1]); from native_launch import training_product_uses_gpu; print(int(training_product_uses_gpu(sys.argv[2])))' "$repro/umaRuns/workflow/scripts" "${GPR_TRAINING_PRODUCT_LIB:-}")
if [[ "$product_uses_gpu" == 1 ]]; then
    source "$repro/scripts/native_gpu_environment.sh"
    python "$repro/scripts/capture_native_gpu.py" > "$output/gpu.json"
else
    export CUDA_VISIBLE_DEVICES=""
fi
python "$repro/scripts/replay_native_fit.py" "$@" --output "$output/comparison"
