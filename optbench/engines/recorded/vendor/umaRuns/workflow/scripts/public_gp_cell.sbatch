#!/bin/bash
#SBATCH --job-name=public-gp-cell
#SBATCH --partition=any_cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/users/home/rog32/var/scratch/2026-10/gpridge-public-gp/cell-%A_%a.out
#SBATCH --error=/users/home/rog32/var/scratch/2026-10/gpridge-public-gp/cell-%A_%a.err
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="${OMP_NUM_THREADS}"
export OPENBLAS_NUM_THREADS="${OMP_NUM_THREADS}"
ROOT="${PUBLIC_GP_ROOT:-${HOME}/var/scratch/2026-10/gpridge-public-gp}"
export GPR_OPTIM_REPRO="${ROOT}/repro"
export PUBLIC_GP_PYTHON="${ROOT}/venv/bin/python"
export PUBLIC_GP_OUT="${ROOT}/results/${PUBLIC_GP_SET:-baker}"
export CATLEARN_ROOT="${ROOT}/src/CatLearn"
export GPR_CALC_ROOT="${ROOT}/src/GPR_calculator"
export BAKER_ENDS="${BAKER_ENDS:-${HOME}/wt/gpr_optim_repro/data/baker/endpoints-irc}"
export BAKER_CENSUS="${BAKER_CENSUS:-${HOME}/wt/gpr_optim_repro/data/baker/census.json}"
export BIRK_ENDS="${BIRK_ENDS:-${HOME}/wt/gpr_optim_repro/data/birkholz/endpoints}"
export BIRK_CENSUS="${BIRK_CENSUS:-${HOME}/wt/gpr_optim_repro/data/birkholz/census.json}"
export LD_LIBRARY_PATH="/opt/ohpc/pub/mpi/mpich-ofi-gnu9-ohpc/3.4.2/lib:/opt/ohpc/pub/mpi/libfabric/1.19.0/lib:${LD_LIBRARY_PATH:-}"
export TORCHDYNAMO_DISABLE=1
export TORCH_COMPILE_DISABLE=1
export FC="${FC:-/opt/ohpc/pub/compiler/gcc/12.4.0/bin/gfortran}"
export WALL_S="${WALL_S:-2700}"
TASKS="${PUBLIC_GP_TASKS:-${ROOT}/tasks.txt}"
LINE="$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${TASKS}")"
# shellcheck disable=SC2086
bash "${GPR_OPTIM_REPRO}/umaRuns/workflow/scripts/launch_public_gp_cell.sh" ${LINE}
