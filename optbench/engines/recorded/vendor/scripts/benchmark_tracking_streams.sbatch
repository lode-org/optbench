#!/usr/bin/env bash
#SBATCH --job-name=gpr-tracking-streams
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
export LD_LIBRARY_PATH="$prefix/lib:${LD_LIBRARY_PATH:-}"
output="$repro/results/native-validation/tracking-streams-$SLURM_JOB_ID"
mkdir -p "$output"
sha256sum "$1" > "$output/program.sha256"
"$1" "$output/store" | tee "$output/timings.jsonl"
