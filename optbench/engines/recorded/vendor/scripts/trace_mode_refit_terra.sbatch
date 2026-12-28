#!/usr/bin/env bash
#SBATCH --job-name=gpr-refit-trace
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin refit-trace "$@"
cd "$source_root"
sha256sum "$1" > "$output/program.sha256"
gdb --batch -x "$repro/analysis/trace_mode_refit.gdb" --args "$@"
