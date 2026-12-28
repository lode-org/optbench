#!/bin/bash
#SBATCH --job-name=am1-gprd-ret
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --array=0-4
#SBATCH --output=umaRuns/results/baselines/gprd_am1_retract/slurm-%A_%a.out
#SBATCH --error=umaRuns/results/baselines/gprd_am1_retract/slurm-%A_%a.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
# Pre-retraction residual numbers: 130 / 40 / 32 / 60 / 28.
# Vinyl 376→34 on the same binary; remint the expensive and Table-1-losing cells.
CELLS=(
  09_parentdielsalder
  10_tetrazine
  12_ethane_h2_abstraction
  22_hconhoh
  25_hcnh2
)
export GPRD_BIN="${HOME}/Git/Github/TheochemUI/gpr_optim/build-am1-featomic/gprd"
export AM1_OUT="${ROOT}/umaRuns/results/baselines/gprd_am1_retract"
mkdir -p "$AM1_OUT"
bash umaRuns/workflow/scripts/run_baker1996_am1_dimer.sh "${CELLS[$SLURM_ARRAY_TASK_ID]}"
