#!/usr/bin/env bash
#SBATCH --job-name=gpr-startup-audit
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:20:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source "$repro/scripts/native_environment.sh"
build=${GPR_BUILD_DIR:?}
export OPAL_PREFIX="$GPR_ENV_PREFIX"
export LD_LIBRARY_PATH="$build/lib:$LD_LIBRARY_PATH"
export RGSADDLE_LIBRARY="$build/lib/librgsaddle.so"
export CUDA_VISIBLE_DEVICES=""
exec python "$repro/analysis/audit_native_startup.py" --build "$build" \
    --output "$repro/results/native-validation/startup-$SLURM_JOB_ID" \
    --threads "${SLURM_CPUS_PER_TASK:-4}" "$@"
