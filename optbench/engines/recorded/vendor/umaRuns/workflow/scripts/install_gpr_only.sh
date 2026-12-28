#!/usr/bin/env bash
# Rebuild only MaterSim GPR_calculator inside the existing public-GP venv.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
MPI_ROOT=/opt/ohpc/pub/mpi/mpich-ofi-gnu9-ohpc/3.4.2
export PATH="${MPI_ROOT}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_ROOT}/lib:${LD_LIBRARY_PATH:-}"
# OHPC GCC 12 does not see the compute-node glibc headers. The login
# image has /usr/include and a g++ that can build the cffi kernels.
if [[ -x /usr/bin/g++ && -f /usr/include/features.h ]]; then
  export CC=/usr/bin/gcc
  export CXX=/usr/bin/g++
else
  export PATH="/opt/ohpc/pub/compiler/gcc/12.4.0/bin:${PATH}"
  export CC=/opt/ohpc/pub/compiler/gcc/12.4.0/bin/gcc
  export CXX=/opt/ohpc/pub/compiler/gcc/12.4.0/bin/g++
fi
export MPICC="${MPI_ROOT}/bin/mpicc"
export MPICXX="${MPI_ROOT}/bin/mpicxx"
ROOT="${PUBLIC_GP_ROOT:-${HOME}/var/scratch/2026-10/gpridge-public-gp}"
# shellcheck disable=SC1091
source "${ROOT}/venv/bin/activate"
GPR="${ROOT}/src/GPR_calculator"
cd "${GPR}"
uv pip install --no-build-isolation -e "${GPR}"
PY="${ROOT}/venv/bin/python"
"${PY}" "${ROOT}/repro/umaRuns/workflow/scripts/run_gpr_calculator_cell.py" \
  --label preflight --out "${ROOT}/preflight/gpr.json" --preflight \
  --gpr-root "${GPR}"
