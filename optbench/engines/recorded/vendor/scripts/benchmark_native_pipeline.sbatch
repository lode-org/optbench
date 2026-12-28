#!/usr/bin/env bash
#SBATCH --job-name=gpr-pipeline-scaling
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:45:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source "$repro/scripts/native_environment.sh"
export OPAL_PREFIX="$GPR_ENV_PREFIX"
export CUDA_VISIBLE_DEVICES=""
exec python "$repro/scripts/benchmark_native_pipeline.py" "$@"
