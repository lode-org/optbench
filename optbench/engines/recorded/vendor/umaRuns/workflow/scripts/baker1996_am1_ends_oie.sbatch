#!/bin/bash
#SBATCH --job-name=am1-oie-ends
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --array=0-11
#SBATCH --output=umaRuns/results/baselines/gprn_am1_ends_oie/slurm-%A_%a.out
#SBATCH --error=umaRuns/results/baselines/gprn_am1_ends_oie/slurm-%A_%a.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
# Two distinct AM1 wells at delta=0.40 A. Collapsed cells omitted.
CELLS=(
  01_hcn 02_hcch 03_h2co 09_parentdielsalder
  12_ethane_h2_abstraction 14_vinyl_alcohol
  18_silylene_insertion 19_hnccs 22_hconhoh
  23_hcn_h2 24_h2cnh 25_hcnh2
)
label="${CELLS[$SLURM_ARRAY_TASK_ID]}"
mkdir -p umaRuns/results/baselines/gprn_am1_ends_oie
bash umaRuns/workflow/scripts/run_baker1996_am1_ends_oie.sh "$label"
