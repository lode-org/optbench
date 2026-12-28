#!/usr/bin/env bash
#SBATCH --job-name=gpridge-eb-probe
#SBATCH --account=rohitg
#SBATCH --partition=rome
#SBATCH --constraint=scratch-node
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:20:00
#SBATCH --output=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/logs/%x-%j.log
# Read-only questions to the EasyBuild stack: which recipes exist, and what
# a recipe would build. Each argument is a pattern for --search; a path to an
# .eb file is dry-run resolved instead.
set -euo pipefail
module purge
root=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling
prefix=$HOME/.local/share/gpridge/native-easybuild/software
record=$root/records/eb-probe-$SLURM_JOB_ID
mkdir -p "$record"
set +u
module load 2026
export PATH=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/tools/eb-local-3.3.0:$PATH  # eb-local 3.3.0, release binary with the site file of the 3.1.0 module
set -u
i=0
for query in "$@"; do
    i=$((i + 1))
    if [[ $query == *.eb ]]; then
        eb-local --project "$prefix" "$query" --robot --dry-run \
            --sourcepath="$(dirname "$query")" > "$record/dry-run-$i.txt" 2>&1 || true
    else
        eb-local --project "$prefix" --search "$query" > "$record/search-$i.txt" 2>&1 || true
    fi
done
eval "$(eb-local env --project "$prefix")"
module -t avail > "$record/modules.txt" 2>&1
printf '%s\n' EB_PROBE_DONE
