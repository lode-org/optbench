#!/usr/bin/env bash
# usage: scripts/elja_run.sh <cpus> <hours> -- <command...>
# One build or test command as one batch job; output streams back here. Use
# it for cargo, ninja, meson, pytest and unittest runs: nothing compiles or
# tests on the login node. Exits with the command's status.
set -euo pipefail
# The account allows 30 running and 100 submitted jobs; keep room for the
# campaign (a controller and its 24 jobs).
queued=$(squeue -h -u "$USER" | wc -l)
if (( queued >= ${GPR_QUEUE_CEILING:-28} )); then
    echo "$queued jobs of $USER are queued or running; wait or scancel one" >&2
    exit 1
fi
cpus=$1; hours=$2; shift 2
[[ ${1:-} == -- ]] && shift
partition=short
(( hours > 2 )) && partition=48cpu_192mem
exec srun --job-name gpr-run --partition "$partition" --cpus-per-task "$cpus" \
    --mem-per-cpu 3900 --time "$hours:00:00" --hint=nomultithread "$@"
