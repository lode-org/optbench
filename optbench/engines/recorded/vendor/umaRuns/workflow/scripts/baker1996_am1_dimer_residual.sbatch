#!/bin/bash
#SBATCH --job-name=am1-gprd-res
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --array=0-14
#SBATCH --output=umaRuns/results/baselines/gprd_am1_residual/slurm-%A_%a.out
#SBATCH --error=umaRuns/results/baselines/gprd_am1_residual/slurm-%A_%a.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
CELLS=(
  01_hcn 02_hcch 03_h2co 09_parentdielsalder 10_tetrazine
  12_ethane_h2_abstraction 13_hf_abstraction 14_vinyl_alcohol
  18_silylene_insertion 19_hnccs 21_acrolein_rot 22_hconhoh
  23_hcn_h2 24_h2cnh 25_hcnh2
)
export GPRD_BIN="${HOME}/Git/Github/TheochemUI/gpr_optim/build-am1-featomic/gprd"
export AM1_OUT="${ROOT}/umaRuns/results/baselines/gprd_am1_residual"
mkdir -p "$AM1_OUT"
bash umaRuns/workflow/scripts/run_baker1996_am1_dimer.sh "${CELLS[$SLURM_ARRAY_TASK_ID]}"
