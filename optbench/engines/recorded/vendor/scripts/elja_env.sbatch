#!/usr/bin/env bash
# Install pixi environments from a compute node: the controller needs only
# "default" (snakemake with the Slurm executor); "uma" adds PyTorch and is
# several GB. Submit with
#   sbatch scripts/elja_env.sbatch [environment ...]
# The downloads and the package cache stay on node-local scratch; only the
# environment itself is written to the home filesystem. Nothing is
# downloaded on the login node.
#SBATCH --job-name=gpr-env
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=3900
#SBATCH --time=02:00:00
#SBATCH --hint=nomultithread
#SBATCH --output=%x-%j.log
set -euo pipefail
repro=${GPR_REPRO_ROOT:-$SLURM_SUBMIT_DIR}
export PATH="$HOME/.pixi/bin:$HOME/.local/bin:$PATH"
pixi_binary=${GPR_PIXI_BINARY:-pixi}
# Other clusters: sbatch --partition <name> scripts/elja_env.sbatch (the header names Elja's short).
# Node-local scratch: /scratch/users on Elja; GPR_SCRATCH names another base
# (the Terra workstation has none, so it falls back to the system temp).
base=${GPR_SCRATCH:-/scratch/users}
[[ -d $base ]] || base=${TMPDIR:-/tmp}
mkdir -p "$base/$USER"
scratch=$(mktemp -d "$base/$USER/$SLURM_JOB_ID-XXXX")
trap 'rm -rf "$scratch"' EXIT
export PIXI_CACHE_DIR="$scratch/pixi" RATTLER_CACHE_DIR="$scratch/rattler" UV_CACHE_DIR="$scratch/uv"
cd "$repro"
for environment in "${@:-default}"; do
    "$pixi_binary" install --locked --environment "$environment"
done
du -sh .pixi
