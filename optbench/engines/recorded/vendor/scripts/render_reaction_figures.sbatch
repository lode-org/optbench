#!/usr/bin/env bash
#SBATCH --job-name=gpr-reaction-figures
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:20:00
set -euo pipefail
trap 'status=$?; printf "figure_job_exit=%s\n" "$status"; exit "$status"' EXIT
repro=${1:?reproducer checkout}
rgpy=${2:?rgpycrumbs checkout}
chem=${3:?chemparseplot checkout}
export PATH="$HOME/.local/bin:$HOME/.pixi/bin:$PATH"
export MPLBACKEND=Agg UV_LINK_MODE=copy
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2} OPENBLAS_NUM_THREADS=1
cd "$repro"
SETUPTOOLS_SCM_PRETEND_VERSION=0+archive uv run --no-project --with-editable "$rgpy" --with-editable "$chem" --with pytest --with ase --with xyzrender --with matplotlib python -m pytest "$chem/tests/plot/test_reaction.py" -q
SETUPTOOLS_SCM_PRETEND_VERSION=0+archive uv run --no-project --with-editable "$rgpy" --with pytest --with pytest-pep723 --with ase python -m pytest "$rgpy/tests/test_xtb_properties.py" -q
RGPYCRUMBS_FORCE_UV=1 pixi exec --spec xtb=6.7.1 -- uv run --no-project --with-requirements "$repro/analysis/figure-requirements.txt" rgpycrumbs --verbose chemgp plot-reactions --config analysis/chemistry/profile.toml
