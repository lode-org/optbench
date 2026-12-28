#!/bin/bash
#SBATCH --job-name=am1-oie
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --array=0-23
#SBATCH --output=umaRuns/results/baselines/gprn_am1_oie/slurm-%A_%a.out
#SBATCH --error=umaRuns/results/baselines/gprn_am1_oie/slurm-%A_%a.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
CELLS=(
  01_hcn 02_hcch 03_h2co 04_ch3o 05_cyclopropyl 06_bicyclobutane
  08_formyloxyethyl 09_parentdielsalder 10_tetrazine 11_trans_butadiene
  12_ethane_h2_abstraction 13_hf_abstraction 14_vinyl_alcohol 15_hocl
  16_h2po4_anion 17_claisen 18_silylene_insertion 19_hnccs
  20_hconh3_cation 21_acrolein_rot 22_hconhoh 23_hcn_h2 24_h2cnh 25_hcnh2
)
label="${CELLS[$SLURM_ARRAY_TASK_ID]}"
mkdir -p umaRuns/results/baselines/gprn_am1_oie
bash umaRuns/workflow/scripts/run_baker_am1_oie_cell.sh "$label"
