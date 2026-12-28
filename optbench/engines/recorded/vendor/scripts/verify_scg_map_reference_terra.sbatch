#!/usr/bin/env bash
#SBATCH --job-name=gpr-map-reference
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
prefix=${GPR_ENV_PREFIX:?Set GPR_ENV_PREFIX}
source "$repro/scripts/native_environment.sh"
output="$repro/results/native-validation/scg-reference-$SLURM_JOB_ID"
mkdir -p "$output"
sha256sum "$repro/analysis/verify_scg_map_reference.py" > "$output/validator.sha256"
python "$repro/analysis/verify_scg_map_reference.py" "$source_root" \
    --output "$output/reference.json" "$@" > "$output/run.log" 2>&1
