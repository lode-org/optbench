#!/usr/bin/env bash
#SBATCH --job-name=gpr-affine-assembly
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
: "${GPR_BEFORE_ARCHIVE:?}"
: "${GPR_SOURCE_ARCHIVE:?}"
: "${GPR_LINK_RUNTIME:?}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
output="$GPR_REPRO_ROOT/build/affine-assembly-${SLURM_JOB_ID:?}"
record="$GPR_REPRO_ROOT/results/native-validation/affine-assembly-$SLURM_JOB_ID"
mkdir -p "$record"
status=0
python "$GPR_REPRO_ROOT/scripts/compare_affine_assembly.py" \
    --before "$GPR_BEFORE_ARCHIVE" --after "$GPR_SOURCE_ARCHIVE" \
    --prefix "$GPR_ENV_PREFIX" --runtime "$GPR_LINK_RUNTIME" \
    --output "$output" > "$record/run.log" 2>&1 || status=$?
for arm in before after; do
    mkdir -p "$record/$arm"
    for artifact in build.log measurements.jsonl run.stderr; do
        if [[ -f "$output/$arm/$artifact" ]]; then
            cp "$output/$arm/$artifact" "$record/$arm/$artifact"
        fi
    done
done
if [[ -f "$output/result.json" ]]; then cp "$output/result.json" "$record/"; fi
printf '%s\n' "$status" > "$record/status.txt"
cat "$record/run.log"
exit "$status"
