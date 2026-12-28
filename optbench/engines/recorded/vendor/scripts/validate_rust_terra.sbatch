#!/usr/bin/env bash
#SBATCH --job-name=gp-store-validation
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin rust "$@"
cd "$source_root"
export CARGO_BUILD_JOBS="${SLURM_CPUS_PER_TASK:-${GPR_BUILD_JOBS:-2}}"
export CARGO_TARGET_DIR="${GPR_CARGO_TARGET_DIR:-$repro/software/readcon-target}"
cargo test --locked "$@"
