#!/usr/bin/env bash
# One exclusive node, all physical cores: packaged-UMA call time against the
# torch thread count. Variables: REPRO (checkout), DATA (data root), and the
# native runtime SOURCE, BUILD, PREFIX.
#SBATCH --job-name=sota-thread-probe
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --time=00:40:00
#SBATCH --output=%x-%j.out
set -uo pipefail
: "${REPRO:?}" "${SOURCE:?}" "${BUILD:?}" "${PREFIX:?}"
DATA=${DATA:-$HOME/gpr_optim_repro/data}
export PYTHONDONTWRITEBYTECODE=1 GPR_NATIVE_SOURCE=$SOURCE GPR_NATIVE_BUILD=$BUILD
export CONDA_PREFIX=$PREFIX OPAL_PREFIX=$PREFIX PATH=$PREFIX/bin:$PATH
export LD_LIBRARY_PATH=$BUILD/lib:$PREFIX/lib:$PREFIX/lib/python3.12/site-packages/torch/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
hostname; nproc; lscpu | grep -E "^(Model name|Thread|Core|Socket)"
"$PREFIX/bin/python" "$REPRO/scripts/probe_oracle_threads.py" \
  --structure "bicyclobutane=$DATA/baker/endpoints-irc/06_bicyclobutane/reactant.con=$DATA/uma/baker24_fr/06_bicyclobutane.pt2=25" \
  --structure "parentdielsalder=$DATA/baker/endpoints-irc/09_parentdielsalder/reactant.con=$DATA/uma/baker24_fr/09_parentdielsalder.pt2=25" \
  --structure "dacp2=$DATA/birkholz/endpoints/07_dacp2/reactant.con=$DATA/uma/birkholz_fr/07_dacp2.pt2=30" \
  --structure "grignard=$DATA/birkholz/endpoints/11_grignard/reactant.con=$DATA/uma/birkholz_fr/11_grignard.pt2=40"
