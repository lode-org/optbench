#!/usr/bin/env bash
#SBATCH --job-name=rgmin-validation
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin rgmin "$@"
cd "$source_root"
export CARGO_TARGET_DIR=${GPR_CARGO_TARGET_DIR:?Set GPR_CARGO_TARGET_DIR to the shared remote build cache}
cargo test --offline --locked --release --features "${GPR_RGMIN_FEATURES:-capi,highs}" "$@"
