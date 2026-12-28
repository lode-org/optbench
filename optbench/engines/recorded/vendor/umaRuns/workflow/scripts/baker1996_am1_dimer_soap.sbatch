#!/bin/bash
#SBATCH --job-name=am1-gprd-soap
#SBATCH --partition=cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --array=0-0
#SBATCH --output=umaRuns/results/baselines/gprd_am1_soap/slurm-%A_%a.out
#SBATCH --error=umaRuns/results/baselines/gprd_am1_soap/slurm-%A_%a.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
CELLS=(01_hcn)
label="${CELLS[$SLURM_ARRAY_TASK_ID]}"
mkdir -p umaRuns/results/baselines/gprd_am1_soap
bash umaRuns/workflow/scripts/run_baker1996_am1_dimer_soap.sh "$label"
