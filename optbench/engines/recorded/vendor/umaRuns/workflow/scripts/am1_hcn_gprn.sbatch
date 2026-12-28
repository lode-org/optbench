#!/bin/bash
#SBATCH --job-name=am1-hcn-gprn
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=umaRuns/results/baselines/gprn_am1/slurm-%j.out
#SBATCH --error=umaRuns/results/baselines/gprn_am1/slurm-%j.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
mkdir -p umaRuns/results/baselines/gprn_am1
bash umaRuns/workflow/scripts/run_am1_hcn_gprn.sh
