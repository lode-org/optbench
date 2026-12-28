#!/usr/bin/env bash
#SBATCH --job-name=gpridge-eb-install
#SBATCH --account=rohitg
#SBATCH --partition=rome
#SBATCH --constraint=scratch-node
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --time=05:00:00
#SBATCH --output=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/logs/%x-%j.log
# Install one rendered GPRidge easyconfig with eb-local on EESSI 2026.06.
# Usage: sbatch eb_install.sbatch RECIPE [extra eb options, e.g. --skip-test-step]
set -euo pipefail
module purge
recipe=$(readlink -e "${1:?recipe}")
shift
root=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling
prefix=$HOME/.local/share/gpridge/native-easybuild/software
record=$root/records/eb-install-$SLURM_JOB_ID
mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
node_tmp=/scratch-node/$(id -un).$SLURM_JOB_ID
preserve_records() {
    status=$?
    set +e
    if test -d "$node_tmp"; then
        logs=$(find "$node_tmp" -maxdepth 12 -type d -path '*/easybuild_obj/meson-logs' -print -quit)
        if test -n "$logs"; then
            for name in testlog.json testlog.txt meson-log.txt; do
                if test -f "$logs/$name"; then cp "$logs/$name" "$record/$name"; fi
            done
        fi
    fi
    printf 'EB_INSTALL_EXIT_CODE=%s\n' "$status"
    printf '%s\n' "$status" > "$record/exit-code"
}
trap preserve_records EXIT
hostname
printf 'SLURM_JOB_ID=%s CPUS=%s RECIPE=%s OPTIONS=%s\n' "$SLURM_JOB_ID" "$SLURM_CPUS_PER_TASK" "$recipe" "$*"
test -d "$node_tmp" && test -O "$node_tmp" && test ! -L "$node_tmp"
lscpu > "$record/cpu.txt"
set +u
module load 2026
export PATH="$HOME/.local/bin:$PATH"
export EB_LOCAL_CONFIG="${EB_LOCAL_CONFIG:-$HOME/.local/bin/config.toml}"
set -u
module -t list 2> "$record/modules.txt"
# One eb-local run holds the install prefix at a time; a queued build waits
# for it instead of stopping after the default five minutes.
export EB_LOCAL_LOCK_TIMEOUT_MS=10800000
eb-local --version
cache=$(dirname "$recipe")
find "$cache" -maxdepth 1 -type f -exec sha256sum {} + > "$record/input-sha256.txt"
cp "$recipe" "$record/"
eb-local --project "$prefix" "$recipe" --robot="$cache" --rpath \
    --sourcepath="$cache" --parallel="$SLURM_CPUS_PER_TASK" "$@"
printf '%s\n' EB_LOCAL_INSTALL_PASSED
