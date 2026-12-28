#!/bin/bash
#SBATCH --job-name=aenet-gpr-hcn
#SBATCH --partition=any_cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=umaRuns/results/baselines/aenet_gpr/slurm-%j.out
#SBATCH --error=umaRuns/results/baselines/aenet_gpr/slurm-%j.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
mkdir -p umaRuns/results/baselines/aenet_gpr
bash umaRuns/workflow/scripts/launch_aenet_gpr_hcn.sh
