#!/usr/bin/env bash
#SBATCH --job-name=gpr-fit-objective
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
: "${GPR_RUNTIME_DIR:?}"
: "${GPR_FIXTURE_ROOT:?}"
out="$GPR_REPRO_ROOT/results/native-validation/fit-objective-$SLURM_JOB_ID"
export GPR_TRACE_OUTPUT="$out"
export LD_LIBRARY_PATH="$GPR_RUNTIME_DIR/lib:$LD_LIBRARY_PATH"
exec python "$GPR_REPRO_ROOT/scripts/trace_fit_fixtures.py"
