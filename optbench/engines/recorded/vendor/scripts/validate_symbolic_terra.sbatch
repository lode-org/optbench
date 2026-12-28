#!/usr/bin/env bash
#SBATCH --job-name=gpr-symbolic
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin symbolic "$@"
if [[ -x "$repro/software/sollya-8.0/bin/sollya" ]]; then
    export PATH="$repro/software/sollya-8.0/bin:$PATH"
    export LD_LIBRARY_PATH="$repro/software/sollya-8.0/lib:$LD_LIBRARY_PATH"
fi
for proof in "$@"; do
    python "$proof"
done
