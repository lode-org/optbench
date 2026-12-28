#!/bin/bash
#SBATCH --job-name=am1-ends
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --array=0-14
#SBATCH --output=umaRuns/results/baselines/am1_ends_d04/slurm-%A_%a.out
#SBATCH --error=umaRuns/results/baselines/am1_ends_d04/slurm-%A_%a.err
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
label="${CELLS[$SLURM_ARRAY_TASK_ID]}"
out="umaRuns/results/baselines/am1_ends_d04/${label}"
mkdir -p "$out"
export MOPACC_LIBRARY="${HOME}/Git/Github/OmniPotentRPC/mopacc/build-mopac/libmopacc.so"
export LD_LIBRARY_PATH="$(dirname "$MOPACC_LIBRARY"):${HOME}/var/scratch/2026-09/mopacc-env/lib:${LD_LIBRARY_PATH:-}"
uv run --script umaRuns/workflow/scripts/am1_ends_from_ts.py \
  --xyz "umaRuns/provenance/baker1996_ts/${label}.xyz" \
  --engine "$MOPACC_LIBRARY" \
  --out-dir "$out" \
  --label "$label" \
  --delta 0.40
