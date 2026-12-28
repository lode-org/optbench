#!/usr/bin/env bash
#SBATCH --job-name=rgsaddle-validation
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin rgsaddle "$@"
cd "$source_root"
export CARGO_BUILD_JOBS="$SLURM_CPUS_PER_TASK"
export CARGO_TARGET_DIR="${GPR_CARGO_TARGET_DIR:-$repro/software/rgsaddle-target}"
export OPENBLAS_DIR="${GPR_OPENBLAS_PREFIX:-$GPR_ENV_PREFIX}"
cargo test --locked --features capi "$@"
cargo build --locked --features capi --lib
sha256sum "$CARGO_TARGET_DIR/debug/librgsaddle.so" > "$output/library.sha256"
