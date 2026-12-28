#!/bin/bash
#SBATCH --job-name=dlfind-gprts
#SBATCH --partition=any_cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --array=0-14
#SBATCH --output=umaRuns/provenance/dlfind_gprts/slurm-%A_%a.out
#SBATCH --error=umaRuns/provenance/dlfind_gprts/slurm-%A_%a.err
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
mkdir -p umaRuns/provenance/dlfind_gprts
bash umaRuns/workflow/scripts/run_dlfind_gprts.sh "${CELLS[$SLURM_ARRAY_TASK_ID]}"
