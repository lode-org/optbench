#!/usr/bin/env bash
#SBATCH --job-name=gpr-curvature-unit
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
: "${GPR_REPRO_ROOT:?}"
: "${GPR_ENV_PREFIX:?}"
: "${GPR_CURVATURE_ARCHIVE:?}"
: "${GPR_CURVATURE_REVISION:?}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 GPR_NUM_THREADS=1
out="$GPR_REPRO_ROOT/build/curvature-b8wf-$GPR_CURVATURE_REVISION-${SLURM_JOB_ID:?}"
record="$GPR_REPRO_ROOT/results/native-validation/curvature-b8wf-$SLURM_JOB_ID"
mkdir -p "$record"
status=0
backend=()
if [[ "${GPR_USE_OPENBLAS:-false}" == true ]]; then backend=(--blas); fi
python3 "$GPR_REPRO_ROOT/scripts/validate_curvature_header.py" \
    --archive "$GPR_CURVATURE_ARCHIVE" --prefix "$GPR_ENV_PREFIX" \
    --output "$out" "${backend[@]}" || status=$?
for product in build.log tests.log tests.json result.json; do
    if [[ -f "$out/$product" ]]; then cp "$out/$product" "$record/$product"; fi
done
printf '%s\n' "$GPR_CURVATURE_REVISION" > "$record/revision.txt"
exit "$status"
