#!/usr/bin/env bash
#SBATCH --job-name=gpr-catlearn-analysis
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:15:00
set -euo pipefail
repro=${1:?reproducer checkout}
chem=${2:?chemparseplot checkout}
archive=${3:?retained CatLearn archive}
export PATH="$HOME/.local/bin:$PATH" UV_LINK_MODE=copy MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export SETUPTOOLS_SCM_PRETEND_VERSION=0+archive
cd "$repro"
uv run --no-project --with-editable "$chem" --with pytest --with ase python -m pytest "$chem/tests/plot/test_mlneb.py" -q
uv run --no-project --with-editable "$chem" --with ase==3.29.0 --with 'readcon @ git+https://github.com/lode-org/readcon-core@aa5a9a776f52f988ef6d5b048bf2da8b13ffac8d' python analysis/analyze_catlearn_failures.py --archive "$archive" --cells analysis/public_gp/e12f9b0/cells.csv --output results/catlearn-diagnostics
