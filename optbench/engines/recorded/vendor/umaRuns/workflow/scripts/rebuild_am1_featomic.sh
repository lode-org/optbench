#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Rebuild gprd/gprn with mopacc AM1 and native SOAP (featomic).
# Does not overwrite build-am1 while 11938 is still linked to it.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf

OPTIM="${GPR_OPTIM:-${HOME}/Git/Github/TheochemUI/gpr_optim}"
MOPACC="${MOPACC_ROOT:-${HOME}/Git/Github/OmniPotentRPC/mopacc}"
SCRATCH="${MOPACC_SCRATCH:-${HOME}/var/scratch/2026-09/mopacc-env}"
FEAT="${FEATOMIC_PREFIX:-${HOME}/var/scratch/2026-09/featomic-prefix}"
BUILD="${GPRN_AM1_BUILD:-${OPTIM}/build-am1-featomic}"

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/.local/share/mamba}"
set +u
eval "$(micromamba shell hook -s bash)"
micromamba activate "${SCRATCH}"
set -u

if [[ ! -x "${FEAT}/bin/python" ]]; then
  uv venv "${FEAT}" --python 3.12
fi
uv pip install --python "${FEAT}/bin/python" 'featomic>=0.6.5,<0.7'
readarray -t prefixes < <("${FEAT}/bin/python" - <<'PY'
from pathlib import Path
import featomic
import metatensor
fea = Path(featomic.__file__).resolve().parent
meta = Path(metatensor.__file__).resolve().parent
for root, name in ((fea, "featomic"), (meta, "metatensor")):
    hdr = root / "include" / f"{name}.hpp"
    cmake = root / "lib" / "cmake" / name / f"{name}-config.cmake"
    if not hdr.is_file() or not cmake.is_file():
        raise SystemExit(f"missing {name} cmake/headers under {root}")
    print(root)
PY
)
prefix="${prefixes[0]}"
meta_prefix="${prefixes[1]}"
echo "featomic prefix: ${prefix}"
echo "metatensor prefix: ${meta_prefix}"
export CMAKE_PREFIX_PATH="${prefix}:${meta_prefix}${CMAKE_PREFIX_PATH:+:${CMAKE_PREFIX_PATH}}"

export MOPACC_LIBRARY="${MOPACC}/build-mopac/libmopacc.so"
export LD_LIBRARY_PATH="${MOPACC}/build-mopac:${CONDA_PREFIX}/lib:${FEAT}/lib:${LD_LIBRARY_PATH:-}"

cd "${OPTIM}"
if [[ ! -f "${BUILD}/build.ninja" ]]; then
  meson setup "${BUILD}" \
    --cmake-prefix-path="${prefix}" \
    --cmake-prefix-path="${meta_prefix}" \
    -Dbuildtype=release \
    -Duse_readcon=true \
    -Dwith_tests=true \
    -Duse_rgpot_mopac=true \
    -Duse_rgmin=enabled \
    -Duse_rgpot_uma=false \
    -Duse_rgpot_metatomic=false \
    -Duse_featomic=enabled \
    -Duse_hdf5=false \
    -Duse_capnp=false \
    -Duse_mpi=false \
    -Duse_highway=disabled \
    -Dlinalg_backend=eigen
else
  meson configure "${BUILD}" -Duse_featomic=enabled
fi
meson compile -C "${BUILD}" gprd gprn -j "${NINJA_JOBS:-4}"
echo "=== SOAP link ==="
ldd "${BUILD}/gprd" | rg -i "featomic|metatensor" || {
  echo "gprd still has no featomic dylib" >&2
  exit 1
}
"${BUILD}/gprd" --help | rg -n "environment-residuals|featomic" | head
echo "BIN=${BUILD}/gprd"
echo "OK"
