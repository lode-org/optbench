#!/bin/bash
#SBATCH --job-name=gpatom-hcn
#SBATCH --partition=any_cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=umaRuns/results/baselines/ase_gpatom/slurm-%j.out
#SBATCH --error=umaRuns/results/baselines/ase_gpatom/slurm-%j.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
mkdir -p umaRuns/results/baselines/ase_gpatom
bash umaRuns/workflow/scripts/launch_gpatom_aidneb_hcn.sh
