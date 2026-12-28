#!/usr/bin/env bash
#SBATCH --job-name=gpr-band-replay
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:05:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin band-replay "$@"
export CUDA_VISIBLE_DEVICES=""
export GPR_GRADIENT_DENSE=1
python "$repro/scripts/replay_native_band.py" "$@" --output "$output/band"
