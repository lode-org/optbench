#!/bin/bash
#SBATCH --job-name=mlneb-2xwall
#SBATCH --partition=any_cpu
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=umaRuns/results/baselines/dtu_mlneb_2xwall/slurm-%j.out
#SBATCH --error=umaRuns/results/baselines/dtu_mlneb_2xwall/slurm-%j.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
ROOT="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
cd "$ROOT"
# 2x slowest ok Baker GP-AIE wall (plain 08_formyloxyethyl 1025 s).
export MAXSTEP=0.05
export WALL_S=2051
export STEPS=400
export ML_STEPS=400
export MLNEB_OUT="$ROOT/umaRuns/results/baselines/dtu_mlneb_2xwall"
mkdir -p "$MLNEB_OUT"
bash umaRuns/workflow/scripts/launch_mlneb_smoke.sh
