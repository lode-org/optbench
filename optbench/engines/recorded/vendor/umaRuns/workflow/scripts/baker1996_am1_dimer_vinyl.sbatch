#!/bin/bash
#SBATCH --job-name=am1-gprd-vin
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --output=umaRuns/results/baselines/gprd_am1_residual/slurm-vinyl-%j.out
#SBATCH --error=umaRuns/results/baselines/gprd_am1_residual/slurm-vinyl-%j.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
export GPRD_BIN="${HOME}/Git/Github/TheochemUI/gpr_optim/build-am1-featomic/gprd"
export AM1_OUT="${ROOT}/umaRuns/results/baselines/gprd_am1_residual"
mkdir -p "$AM1_OUT"
bash umaRuns/workflow/scripts/run_baker1996_am1_dimer.sh 14_vinyl_alcohol
