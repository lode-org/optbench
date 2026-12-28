#!/usr/bin/env bash
#SBATCH --job-name=gpr-curvature-evidence
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
output="$GPR_REPRO_ROOT/build/curvature-evidence-${SLURM_JOB_ID:?}"
record="$GPR_REPRO_ROOT/results/native-validation/curvature-evidence-$SLURM_JOB_ID"
mkdir -p "$record"
status=0
python "$GPR_REPRO_ROOT/scripts/benchmark_curvature_evidence.py" \
    --archive "${GPR_CURVATURE_ARCHIVE:?}" --prefix "$GPR_ENV_PREFIX" \
    --output "$output" > "$record/run.log" 2>&1 || status=$?
for artifact in build.log measurements.jsonl run.stderr result.json; do
    if [[ -f "$output/$artifact" ]]; then cp "$output/$artifact" "$record/"; fi
done
printf '%s\n' "$status" > "$record/status.txt"
cat "$record/run.log"
exit "$status"
