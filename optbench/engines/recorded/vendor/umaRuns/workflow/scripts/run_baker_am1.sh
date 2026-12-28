#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Baker 24 GP-AIE on AM1 through mopacc. Same knobs as baker24_irc_gp_aie
# except --potential mopac. Reconfigure the existing terra meson build
# (wraps already present) instead of a bare build-am1.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf

OPTIM="${GPR_OPTIM:-${HOME}/Git/Github/TheochemUI/gpr_optim}"
REPRO="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
MOPACC="${MOPACC_ROOT:-${HOME}/Git/Github/OmniPotentRPC/mopacc}"
SCRATCH="${MOPACC_SCRATCH:-${HOME}/var/scratch/2026-09/mopacc-env}"
OUT="${AM1_OUT:-${REPRO}/umaRuns/results/baselines/gprn_am1}"
GPRN_BUILD="${GPRN_AM1_BUILD:-${OPTIM}/build-am1}"
PIXI_BIN="${OPTIM}/.pixi/envs/gpu-scalapack/bin"

mkdir -p "${OUT}"

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/.local/share/mamba}"
set +u
eval "$(micromamba shell hook -s bash)"
if [[ ! -x "${SCRATCH}/bin/meson" || ! -f "${SCRATCH}/include/mopac.h" ]]; then
  micromamba create -y -p "${SCRATCH}" -c conda-forge \
    mopac meson ninja pkg-config compilers benchmark
fi
if ! ls "${SCRATCH}"/lib/libbenchmark.so* "${SCRATCH}"/lib64/libbenchmark.so* >/dev/null 2>&1; then
  micromamba install -y -p "${SCRATCH}" -c conda-forge benchmark
fi
micromamba activate "${SCRATCH}"
set -u

if [[ ! -f "${MOPACC}/build-mopac/libmopacc.so" ]]; then
  cd "${MOPACC}"
  meson setup build-mopac -Dwith_mopac=true -Dmopac_root="${CONDA_PREFIX}" \
    || meson setup build-mopac -Dwith_mopac=true -Dmopac_root="${CONDA_PREFIX}" --reconfigure
  meson compile -C build-mopac
fi
meson test -C "${MOPACC}/build-mopac" --print-errorlogs || true
export MOPACC_LIBRARY="${MOPACC}/build-mopac/libmopacc.so"
export LD_LIBRARY_PATH="${MOPACC}/build-mopac:${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"
"${MOPACC}/build-mopac/host_hcn_am1" | tee "${OUT}/01_hcn_energy.txt"

cd "${OPTIM}"
# mopacc-env meson 1.12 understands rgpot's dependency(..., subproject:).
if [[ ! -f "${GPRN_BUILD}/build.ninja" ]]; then
  meson setup "${GPRN_BUILD}" \
    -Dbuildtype=release \
    -Duse_readcon=true \
    -Dwith_tests=true \
    -Duse_rgpot_mopac=true \
    -Duse_rgpot_uma=false \
    -Duse_rgpot_metatomic=false \
    -Duse_featomic=enabled \
    -Duse_hdf5=false \
    -Duse_capnp=false \
    -Duse_mpi=false \
    -Duse_highway=disabled \
    -Dlinalg_backend=eigen
fi
meson configure "${GPRN_BUILD}" -Duse_highway=disabled || true
meson compile -C "${GPRN_BUILD}" gprn gprd

charge_of() {
  case "$1" in
    16_h2po4_anion) echo -1 ;;
    20_hconh3_cation) echo 1 ;;
    *) echo 0 ;;
  esac
}

CELLS=(
  01_hcn 02_hcch 03_h2co 04_ch3o 05_cyclopropyl 06_bicyclobutane
  08_formyloxyethyl 09_parentdielsalder 10_tetrazine 11_trans_butadiene
  12_ethane_h2_abstraction 13_hf_abstraction 14_vinyl_alcohol 15_hocl
  16_h2po4_anion 17_claisen 18_silylene_insertion 19_hnccs
  20_hconh3_cation 21_acrolein_rot 22_hconhoh 23_hcn_h2 24_h2cnh 25_hcnh2
)

for label in "${CELLS[@]}"; do
  rx="${OPTIM}/bench_data/baker/endpoints-irc/${label}/reactant.con"
  px="${OPTIM}/bench_data/baker/endpoints-irc/${label}/product.con"
  cell="${OUT}/${label}"
  mkdir -p "${cell}"
  if [[ ! -f "$rx" || ! -f "$px" ]]; then
    echo "{\"label\":\"${label}\",\"ok\":false,\"error\":\"missing endpoints\"}" >"${cell}/result.json"
    continue
  fi
  ch=$(charge_of "${label}")
  echo "=== ${label} charge=${ch} ==="
  set +e
  "${REPRO}/h2h/optbench_launch.sh" am1-search "${cell}/gprn.log.record.json" python3 -- \
  --binary "${GPRN_BUILD}/gprn" --log "${cell}/gprn.log" --record "${cell}/gprn.log.record.json" -- \
    --reactant "${rx}" \
    --product "${px}" \
    --nebmode gp_aie \
    --use-mmf false \
    --nimages 18 \
    --converged-force 0.0514221 \
    --max-iterations 1000 \
    --climbing-image true \
    --idpp true \
    --sidpp true \
    --sidpp-geodesic true \
    --potential mopac \
    --mopac-charge "${ch}" \
    --mopac-spin 0 \
    --mopac-model 4 \
    --gp-model-profile extended \
    --gp-learn-noise false \
    --seed-full-chain true \
    --geometric-spring false \
    --ls-prior true \
    --hyperparameter-mode scg \
    --gp-adaptive-prune false \
    --neb-band-engine internal-lbfgs \
    --linalg-threads 8 \
    --gp-environment-residuals true \
    --gp-active-posterior true \
    --gp-hssvd true \
    --seed 42 \
    --gp-observation-archive off \
    --write-con "${cell}/neb.con"
  rc=$?
  set -e
  python3 - <<PY
import json, re, pathlib
cell = pathlib.Path("${cell}")
log = (cell / "gprn.log").read_text() if (cell / "gprn.log").exists() else ""
calls = None
for pat in (
    r"Oracle calls \(to convergence\):\s*(\d+)",
    r"oracle_calls=(\d+)",
    r"oracle[_\s-]*calls[:\s]+(\d+)",
    r'"calls":\s*(\d+)',
):
    m = re.search(pat, log, re.I)
    if m:
        calls = int(m.group(1))
        break
rec = {
    "label": "${label}",
    "engine": "gprn_gp_aie",
    "potential": "mopac",
    "mopac_charge": ${ch},
    "ok": ${rc} == 0 and (cell / "neb.con").exists(),
    "exit": ${rc},
    "calls": calls,
    "note": "Baker IRC ends on AM1 via mopacc; knobs match baker24_irc_gp_aie except potential",
}
(cell / "result.json").write_text(json.dumps(rec, indent=2) + "\n")
print(json.dumps(rec))
PY
done
