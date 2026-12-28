#!/usr/bin/env bash
# usage: scripts/elja_dev.sh [cpus] [hours]     (default 8 cpus, 2 hours)
# An interactive development session on a compute node, inside tmux so it
# survives a dropped connection. Run it on the login node; the shell it opens
# is on the node. Reattach with: tmux attach -t gpr-dev
# Hyper-threading is off, memory is the documented 3900 MB per core.
set -euo pipefail
# The account allows 30 running and 100 submitted jobs; keep room for the
# campaign (a controller and its 24 jobs).
queued=$(squeue -h -u "$USER" | wc -l)
if (( queued >= ${GPR_QUEUE_CEILING:-28} )); then
    echo "$queued jobs of $USER are queued or running; wait or scancel one" >&2
    exit 1
fi
cpus=${1:-8}
hours=${2:-2}
partition=short
(( hours > 2 )) && partition=48cpu_192mem
exec tmux new-session -A -s gpr-dev \
    "srun --job-name gpr-dev --partition $partition --cpus-per-task $cpus \
          --mem-per-cpu 3900 --time $hours:00:00 --hint=nomultithread --pty bash -l"
