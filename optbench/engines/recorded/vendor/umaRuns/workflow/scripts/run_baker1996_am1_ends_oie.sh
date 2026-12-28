#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Denzel 2019 analog: one-image GP-NEB from AM1-relaxed Baker 1996 ends.
# Inverse-distance (extended) kernel. Not gprd_zbl.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"

OPTIM="${GPR_OPTIM:-${HOME}/Git/Github/TheochemUI/gpr_optim}"
REPRO="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
MOPACC="${MOPACC_ROOT:-${HOME}/Git/Github/OmniPotentRPC/mopacc}"
SCRATCH="${MOPACC_SCRATCH:-${HOME}/var/scratch/2026-09/mopacc-env}"
ENDS="${AM1_ENDS:-${REPRO}/umaRuns/results/baselines/am1_ends_d04}"
OUT="${AM1_OUT:-${REPRO}/umaRuns/results/baselines/gprn_am1_ends_oie}"
GPRN="${GPRN_BIN:-${OPTIM}/build-am1/gprn}"
LABEL="${1:?label}"

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/.local/share/mamba}"
set +u
eval "$(micromamba shell hook -s bash)"
micromamba activate "${SCRATCH}"
set -u
export MOPACC_LIBRARY="${MOPACC}/build-mopac/libmopacc.so"
export LD_LIBRARY_PATH="${MOPACC}/build-mopac:${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"

rx="${ENDS}/${LABEL}/reactant.con"
px="${ENDS}/${LABEL}/product.con"
if [[ ! -f "$rx" || ! -f "$px" ]]; then
  echo "missing AM1 ends for ${LABEL}: $rx $px" >&2
  exit 2
fi

cell="${OUT}/${LABEL}"
mkdir -p "${cell}"
echo "=== ${LABEL} OIE AM1-ends extended ==="
set +e
"${REPRO}/h2h/optbench_launch.sh" am1-search "${cell}/gprn.log.record.json" python3 -- \
--binary "${GPRN}" --log "${cell}/gprn.log" --record "${cell}/gprn.log.record.json" -- \
  --reactant "${rx}" \
  --product "${px}" \
  --nebmode gp_oie \
  --oie-evals 1 \
  --no-seed-full-chain \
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
  --gp-model-profile extended \
  --gp-learn-noise false \
  --geometric-spring false \
  --ls-prior true \
  --hyperparameter-mode scg \
  --gp-adaptive-prune false \
  --neb-band-engine internal-lbfgs \
  --linalg-threads "${LINALG_THREADS:-8}" \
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
):
    m = re.search(pat, log)
    if m:
        calls = int(m.group(1))
        break
ep = ini = outer = None
m = re.search(r"endpoints=(\d+), initial=(\d+), outer=(\d+)", log)
if m:
    ep, ini, outer = int(m.group(1)), int(m.group(2)), int(m.group(3))
fwd = rev = None
m = re.search(r"Barrier energy \(eV\):\s*([0-9.eE+-]+)", log)
if m:
    fwd = float(m.group(1))
m = re.search(r"Reverse barrier \(eV\):\s*([0-9.eE+-]+)", log)
if m:
    rev = float(m.group(1))
conv = bool(re.search(r"Converged:\s*yes", log))
rec = {
    "label": "${LABEL}",
    "engine": "gprn_gp_oie",
    "potential": "mopac",
    "start": "am1_ends_d04",
    "kernel": "extended",
    "ok": ${rc} == 0 and conv,
    "exit": ${rc},
    "calls": calls,
    "calls_endpoints": ep,
    "calls_initial": ini,
    "calls_outer": outer,
    "forward_barrier_eV": fwd,
    "reverse_barrier_eV": rev,
    "note": "Denzel 2019 analog: AM1 LBFGS ends from Baker 1996 TS, extended inverse-distance kernel",
}
(cell / "result.json").write_text(json.dumps(rec, indent=2) + "\n")
print(json.dumps(rec))
PY
exit ${rc}
