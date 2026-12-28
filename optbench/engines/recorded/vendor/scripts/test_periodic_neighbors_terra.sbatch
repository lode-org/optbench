#!/usr/bin/env bash
#SBATCH --job-name=gpr-neighbors
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
linkcell_root=${LINKCELL_SOURCE_ROOT:?Set LINKCELL_SOURCE_ROOT}
source "$repro/scripts/native_environment.sh"
venv="$repro/.venvs/native-neighbors"
python -m venv --system-site-packages "$venv"
source "$venv/bin/activate"
python -m pip install 'maturin>=1.14,<2' pytest vesin numpy
python -c 'import torch; assert torch.cuda.is_available(), "CUDA tests require the allocated GPU"'
for project in "$source_root/subprojects/minimage" "$linkcell_root"; do
    cd "$project"
    cargo build --locked --features capi
    cargo test --locked --features capi
    cargo test --locked --no-default-features --features capi
    env -u CONDA_PREFIX maturin develop --release --locked
    python -m pytest tests/python -q
    cargo clippy --locked --all-targets --features capi -- -D warnings
done
