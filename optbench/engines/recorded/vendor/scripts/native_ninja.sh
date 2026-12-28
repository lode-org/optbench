#!/usr/bin/env bash
# Meson rebuilds selected test dependencies within the Slurm CPU allocation.
set -euo pipefail
exec ninja -j "${GPR_BUILD_JOBS:-${SLURM_CPUS_PER_TASK:?Set GPR_BUILD_JOBS for a direct native build}}" "$@"
