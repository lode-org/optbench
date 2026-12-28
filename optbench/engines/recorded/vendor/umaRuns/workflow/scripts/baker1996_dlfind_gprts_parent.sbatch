#!/bin/bash
#SBATCH --job-name=gprts-parent
#SBATCH --partition=any_cpu
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=umaRuns/provenance/dlfind_gprts/parent-%j.out
#SBATCH --error=umaRuns/provenance/dlfind_gprts/parent-%j.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
cd "${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
bash umaRuns/workflow/scripts/run_dlfind_gprts.sh 09_parentdielsalder
