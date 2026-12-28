#!/usr/bin/env bash
#SBATCH --job-name=gpr-reference-refine
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin reference-refine "$@"
export CUDA_VISIBLE_DEVICES=""
python "$repro/analysis/refine_native_reference.py" --source "$source_root" \
    --output "$output" "$@"
