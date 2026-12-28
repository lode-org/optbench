#!/bin/bash
#SBATCH --job-name=public-gp-uma
#SBATCH --partition=any_cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/users/home/rog32/var/scratch/2026-10/gpridge-public-gp/uma-probe-%j.out
#SBATCH --error=/users/home/rog32/var/scratch/2026-10/gpridge-public-gp/uma-probe-%j.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export TORCHDYNAMO_DISABLE=1
export TORCH_COMPILE_DISABLE=1
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
ROOT="${HOME}/var/scratch/2026-10/gpridge-public-gp"
PY="${ROOT}/venv/bin/python"
RX="${HOME}/wt/gpr_optim_repro/data/baker/endpoints-irc/01_hcn/reactant.con"
cd "${ROOT}/repro/umaRuns/workflow/scripts"
"${PY}" public_gp_uma_probe.py "${RX}" "${ROOT}/preflight/uma_hcn.json" 0 1
