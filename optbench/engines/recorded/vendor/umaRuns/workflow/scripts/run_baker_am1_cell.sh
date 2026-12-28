#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# One Baker AM1 GP-AIE cell. gprn and libmopacc must already exist.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"

OPTIM="${GPR_OPTIM:-${HOME}/Git/Github/TheochemUI/gpr_optim}"
REPRO="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
MOPACC="${MOPACC_ROOT:-${HOME}/Git/Github/OmniPotentRPC/mopacc}"
SCRATCH="${MOPACC_SCRATCH:-${HOME}/var/scratch/2026-09/mopacc-env}"
OUT="${AM1_OUT:-${REPRO}/umaRuns/results/baselines/gprn_am1}"
GPRN="${GPRN_BIN:-${OPTIM}/build-am1/gprn}"
LABEL="${1:?label}"

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/.local/share/mamba}"
set +u
eval "$(micromamba shell hook -s bash)"
micromamba activate "${SCRATCH}"
set -u
export MOPACC_LIBRARY="${MOPACC}/build-mopac/libmopacc.so"
export LD_LIBRARY_PATH="${MOPACC}/build-mopac:${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"

charge_of() {
  case "$1" in
    16_h2po4_anion) echo -1 ;;
    20_hconh3_cation) echo 1 ;;
    *) echo 0 ;;
  esac
}

rx="${OPTIM}/bench_data/baker/endpoints-irc/${LABEL}/reactant.con"
px="${OPTIM}/bench_data/baker/endpoints-irc/${LABEL}/product.con"
cell="${OUT}/${LABEL}"
mkdir -p "${cell}"
ch=$(charge_of "${LABEL}")
echo "=== ${LABEL} charge=${ch} ==="
set +e
"${REPRO}/h2h/optbench_launch.sh" am1-search "${cell}/gprn.log.record.json" python3 -- \
--binary "${GPRN}" --log "${cell}/gprn.log" --record "${cell}/gprn.log.record.json" -- \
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
  --gp-model-profile gprd_zbl \
  --gp-zbl-prior-mean true \
  --gp-learn-noise false \
  --seed-full-chain true \
  --geometric-spring false \
  --ls-prior true \
  --hyperparameter-mode scg \
  --gp-adaptive-prune false \
  --neb-band-engine internal-lbfgs \
  --linalg-threads 1 \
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
fwd = rev = None
m = re.search(r"Barrier energy \(eV\):\s*([0-9.eE+-]+)", log)
if m:
    fwd = float(m.group(1))
m = re.search(r"Reverse barrier \(eV\):\s*([0-9.eE+-]+)", log)
if m:
    rev = float(m.group(1))
rec = {
    "label": "${LABEL}",
    "engine": "gprn_gp_aie",
    "potential": "mopac",
    "mopac_charge": ${ch},
    "ok": ${rc} == 0 and (cell / "neb.con").exists(),
    "exit": ${rc},
    "calls": calls,
    "forward_barrier_eV": fwd,
    "reverse_barrier_eV": rev,
    "note": "Baker IRC ends on AM1 via mopacc; archive/prune off (no readcon-db)",
}
(cell / "result.json").write_text(json.dumps(rec, indent=2) + "\n")
print(json.dumps(rec))
PY
exit ${rc}
