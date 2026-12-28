#!/usr/bin/env bash
# The Snakemake controller of an Elja campaign: one core, the whole campaign.
# Submit it through elja_submit_controller.sh, which checks that no other
# controller of this account is alive. The controller submits one batch job
# per cell (profile umaRuns/profiles/elja, at most 24 at a time); it holds
# no compute and never runs on the login node. GPR_REPRO_ROOT is the
# campaign's own worktree; GPR_ENV_ROOT is the checkout whose pixi
# environment provides Snakemake.
#SBATCH --job-name=gpr-controller
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --hint=nomultithread
set -euo pipefail
repro=${GPR_REPRO_ROOT:?GPR_REPRO_ROOT is set by elja_submit_controller.sh}
envroot=${GPR_ENV_ROOT:-$repro}
export PATH="$HOME/.pixi/bin:$HOME/.local/bin:$PATH"
pixi_binary=${GPR_PIXI_BINARY:-pixi}
# Child jobs are sized by their own rules; the controller's request must
# not leak into them through the inherited environment.
unset SLURM_MEM_PER_NODE SLURM_MEM_PER_CPU SLURM_CPUS_PER_TASK SLURM_NTASKS
cd "$repro/umaRuns"
exec "$pixi_binary" run --manifest-path "$envroot/pixi.toml" snakemake \
    --workflow-profile "profiles/${GPR_PROFILE:-elja}" "$@"
