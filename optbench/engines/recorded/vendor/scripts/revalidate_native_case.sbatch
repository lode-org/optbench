#!/usr/bin/env bash
#SBATCH --job-name=gpr-index-refinement
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:05:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
exec python "$GPR_REPRO_ROOT/analysis/revalidate_native_case.py" "$@"
