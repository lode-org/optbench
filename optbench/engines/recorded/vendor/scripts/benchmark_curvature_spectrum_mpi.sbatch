#!/usr/bin/env bash
#SBATCH --job-name=gpr-spectrum-mpi
#SBATCH --partition=cpu
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
output="$GPR_REPRO_ROOT/build/curvature-spectrum-${SLURM_JOB_ID:?}"
record="$GPR_REPRO_ROOT/results/native-validation/curvature-spectrum-$SLURM_JOB_ID"
mkdir -p "$record"
status=0
python "$GPR_REPRO_ROOT/scripts/benchmark_curvature_spectrum_mpi.py" \
    --archive "${GPR_SOURCE_ARCHIVE:?}" --prefix "$GPR_ENV_PREFIX" \
    --runtime "${GPR_RUNTIME_DIR:?}" --output "$output" \
    > "$record/run.log" 2>&1 || status=$?
for artifact in build.log command.json np{1,2,4,8}.{jsonl,stderr} result.json; do
    if [[ -f "$output/$artifact" ]]; then cp "$output/$artifact" "$record/"; fi
done
printf '%s\n' "$status" > "$record/status.txt"
cat "$record/run.log"
exit "$status"
