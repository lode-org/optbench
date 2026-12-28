#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Baker HCN GP-AIE on AM1: same gprn knobs as baker24_irc_gp_aie, potential only.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
export SLURM_CONF=/etc/slurm-llnl/slurm.conf

OPTIM="${GPR_OPTIM:-${HOME}/Git/Github/TheochemUI/gpr_optim}"
REPRO="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
MOPACC="${MOPACC_ROOT:-${HOME}/Git/Github/OmniPotentRPC/mopacc}"
SCRATCH="${MOPACC_SCRATCH:-${HOME}/var/scratch/2026-09/mopacc-env}"
OUT="${AM1_OUT:-${REPRO}/umaRuns/results/baselines/gprn_am1}"
GPRN_BUILD="${GPRN_AM1_BUILD:-${OPTIM}/build-am1}"

mkdir -p "${OUT}"

# 1. OpenMOPAC + libmopacc
if [[ ! -x "${SCRATCH}/bin/meson" ]]; then
  micromamba create -y -p "${SCRATCH}" -c conda-forge \
    mopac meson ninja pkg-config compilers
fi
# shellcheck disable=SC1091
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/.local/share/mamba}"
set +u
eval "$(micromamba shell hook -s bash)"
micromamba activate "${SCRATCH}"
set -u

if [[ ! -f "${MOPACC}/build-mopac/libmopacc.so" ]]; then
  mkdir -p "${MOPACC}/build-mopac"
  (
    cd "${MOPACC}"
    meson setup build-mopac \
      -Dwith_mopac=true \
      -Dmopac_root="${CONDA_PREFIX}" \
      --reconfigure 2>/dev/null \
      || meson setup build-mopac \
        -Dwith_mopac=true \
        -Dmopac_root="${CONDA_PREFIX}"
    meson compile -C build-mopac
  )
fi
export MOPACC_LIBRARY="${MOPACC}/build-mopac/libmopacc.so"
export LD_LIBRARY_PATH="${MOPACC}/build-mopac:${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"
"${MOPACC}/build-mopac/host_hcn_am1" | tee "${OUT}/01_hcn_energy.txt"

# 2. gprn with --potential mopac (no UMA/torch)
if [[ ! -x "${GPRN_BUILD}/gprn" || ! -x "${GPRN_BUILD}/gprd" ]]; then
  mkdir -p "${GPRN_BUILD}"
  (
    cd "${OPTIM}"
    meson setup "${GPRN_BUILD}" \
      -Duse_readcon=true \
      -Dwith_tests=true \
      -Duse_rgpot_mopac=true \
      -Duse_rgpot_uma=false \
      -Duse_rgpot_metatomic=false \
      -Dwith_python=false \
      --reconfigure 2>/dev/null \
      || meson setup "${GPRN_BUILD}" \
        -Duse_readcon=true \
        -Dwith_tests=true \
        -Duse_rgpot_mopac=true \
        -Duse_rgpot_uma=false \
        -Duse_rgpot_metatomic=false \
        -Dwith_python=false
    meson compile -C "${GPRN_BUILD}" gprn gprd
  )
fi

RX="${OPTIM}/bench_data/baker/endpoints-irc/01_hcn/reactant.con"
PX="${OPTIM}/bench_data/baker/endpoints-irc/01_hcn/product.con"
CELL="${OUT}/01_hcn"
mkdir -p "${CELL}"

# Same knobs as umaRuns/provenance/baker24_irc_gp_aie/.../01_hcn.argv.txt
# except --potential mopac and no UMA model.
set +e
"${REPRO}/h2h/optbench_launch.sh" am1-search "${CELL}/gprn.log.record.json" python3 -- \
--binary "${GPRN_BUILD}/gprn" --log "${CELL}/gprn.log" --record "${CELL}/gprn.log.record.json" -- \
  --reactant "${RX}" \
  --product "${PX}" \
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
  --mopac-charge 0 \
  --mopac-spin 0 \
  --mopac-model 4 \
  --gp-model-profile gprd_zbl \
  --gp-zbl-prior-mean true \
  --gp-learn-noise false \
  --seed-full-chain true \
  --geometric-spring false \
  --ls-prior true \
  --hyperparameter-mode scg \
  --gp-adaptive-prune true \
  --gp-adaptive-prune-max 0 \
  --neb-band-engine internal-lbfgs \
  --linalg-threads 1 \
  --gp-hssvd true \
  --seed 42 \
  --gp-observation-archive auto \
  --output "${CELL}/gpr_neb_out.h5" \
  --write-con "${CELL}/neb.con"
rc_pipe=$?
cat "${CELL}/gprn.log"
(exit $rc_pipe)
rc=$?
set -e

python3 - <<PY
import json, re, pathlib
cell = pathlib.Path("${CELL}")
log = (cell / "gprn.log").read_text() if (cell / "gprn.log").exists() else ""
calls = None
m = re.search(r"oracle[_\s-]*calls[:\s]+(\d+)", log, re.I)
if m:
    calls = int(m.group(1))
m2 = re.search(r'"calls":\s*(\d+)', log)
if m2:
    calls = int(m2.group(1))
ok = ${rc} == 0 and (cell / "neb.con").exists()
rec = {
    "label": "01_hcn",
    "engine": "gprn_gp_aie",
    "potential": "mopac",
    "ok": bool(ok),
    "exit": ${rc},
    "calls": calls,
    "note": "endpoints are UMA-IRC, not AM1-IRC; knobs match baker24_irc_gp_aie except potential",
}
(cell / "result.json").write_text(json.dumps(rec, indent=2) + "\n")
print(json.dumps(rec, indent=2))
PY

# Denzel 2018 analog: single-ended GP-dimer from Baker 1996 HF TS guess on AM1.
BAKER96="${REPRO}/umaRuns/provenance/baker1996_ts/01_hcn.con"
DIMER="${OUT}/01_hcn_dimer1996"
mkdir -p "${DIMER}"
set +e
"${REPRO}/h2h/optbench_launch.sh" am1-search "${DIMER}/gprd.log.record.json" python3 -- \
--binary "${GPRN_BUILD}/gprd" --log "${DIMER}/gprd.log" --record "${DIMER}/gprd.log.record.json" -- \
  --pos "${BAKER96}" \
  --potential mopac \
  --mopac-charge 0 \
  --mopac-spin 0 \
  --mopac-model 4 \
  --converged-force 0.0514221 \
  --seed 42
rc_pipe=$?
cat "${DIMER}/gprd.log"
(exit $rc_pipe)
drc=$?
set -e
python3 - <<PY
import json, re, pathlib
cell = pathlib.Path("${DIMER}")
log = (cell / "gprd.log").read_text() if (cell / "gprd.log").exists() else ""
calls = None
for pat in (r"oracle[_\s-]*calls[:\s]+(\d+)", r"n_calls[:\s]+(\d+)", r'"calls":\s*(\d+)'):
    m = re.search(pat, log, re.I)
    if m:
        calls = int(m.group(1))
        break
rec = {
    "label": "01_hcn",
    "engine": "gprd_dimer",
    "potential": "mopac",
    "start": "baker1996_psi4_HCN_to_HNC",
    "ok": ${drc} == 0,
    "exit": ${drc},
    "calls": calls,
    "note": "Denzel 2018 analog: Baker 1996 TS guess on AM1. Target column dimer 39 / GPRTS 18.",
}
(cell / "result.json").write_text(json.dumps(rec, indent=2) + "\n")
print(json.dumps(rec, indent=2))
PY
exit ${rc}
