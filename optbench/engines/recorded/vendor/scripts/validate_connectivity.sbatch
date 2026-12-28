#!/usr/bin/env bash
#SBATCH --job-name=gpr-connectivity
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=02:00:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
build=${GPR_BUILD_DIR:?Set GPR_BUILD_DIR}
workflow=${GPR_WORKFLOW_ROOT:-$repro}
source "$workflow/scripts/native_environment.sh"
export LD_LIBRARY_PATH="$build/lib:$LD_LIBRARY_PATH"
export OPAL_PREFIX="$GPR_ENV_PREFIX"
export CUDA_VISIBLE_DEVICES=""
exec python "$workflow/analysis/validate_native_connectivity.py" \
    --data "$repro/data" --build "$build" "$@"
