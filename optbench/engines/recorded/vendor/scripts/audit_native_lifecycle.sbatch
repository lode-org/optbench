#!/usr/bin/env bash
#SBATCH --job-name=gpr-lifecycle-audit
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:05:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source "$repro/scripts/native_environment.sh"
build=${GPR_BUILD_DIR:?}
export OPAL_PREFIX="$GPR_ENV_PREFIX"
export LD_LIBRARY_PATH="$build/lib:$LD_LIBRARY_PATH"
export RGSADDLE_LIBRARY="$build/lib/librgsaddle.so"
export CUDA_VISIBLE_DEVICES="" GPR_GRADIENT_DENSE=1
exec python "$repro/analysis/audit_native_lifecycle.py" "$1" \
    "$repro/results/native-validation/lifecycle-$SLURM_JOB_ID"
