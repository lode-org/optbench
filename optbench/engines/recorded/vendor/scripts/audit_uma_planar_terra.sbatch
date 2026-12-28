#!/usr/bin/env bash
#SBATCH --job-name=gpr-oracle-symmetry
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin oracle-symmetry "$@"
export CUDA_VISIBLE_DEVICES=""
python "$repro/analysis/audit_uma_planar_force.py" "$@" --output "$output/oracle-symmetry.json"
