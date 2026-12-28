#!/usr/bin/env bash
#SBATCH --job-name=gpr-ritz-resolution
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=00:05:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source "$repro/scripts/native_environment.sh"
export CUDA_VISIBLE_DEVICES=""
export LD_LIBRARY_PATH="${GPR_RUNTIME_DIR:?}/lib:$LD_LIBRARY_PATH"
exec python "$repro/analysis/measure_ritz_resolution.py" \
    --source "${GPR_SOURCE_ROOT:?}" --runtime "$GPR_RUNTIME_DIR" "$@"
