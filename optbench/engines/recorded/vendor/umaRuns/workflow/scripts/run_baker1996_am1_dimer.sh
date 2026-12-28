#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Denzel 2018 analog: GP-dimer from Baker 1996 HF TS guess on AM1.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"

OPTIM="${GPR_OPTIM:-${HOME}/Git/Github/TheochemUI/gpr_optim}"
REPRO="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
MOPACC="${MOPACC_ROOT:-${HOME}/Git/Github/OmniPotentRPC/mopacc}"
SCRATCH="${MOPACC_SCRATCH:-${HOME}/var/scratch/2026-09/mopacc-env}"
OUT="${AM1_OUT:-${REPRO}/umaRuns/results/baselines/gprd_am1_extended}"
GPRD="${GPRD_BIN:-${OPTIM}/build-am1/gprd}"
LABEL="${1:-01_hcn}"
POS="${REPRO}/umaRuns/provenance/baker1996_ts/${LABEL}.con"

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/.local/share/mamba}"
set +u
eval "$(micromamba shell hook -s bash)"
micromamba activate "${SCRATCH}"
set -u
export MOPACC_LIBRARY="${MOPACC}/build-mopac/libmopacc.so"
GPRD_DIR="$(cd "$(dirname "${GPRD}")" && pwd)"
export LD_LIBRARY_PATH="${MOPACC}/build-mopac:${CONDA_PREFIX}/lib:${GPRD_DIR}/subprojects/readcon-core:${HOME}/var/scratch/2026-09/featomic-prefix/lib/python3.12/site-packages/featomic/lib:${HOME}/var/scratch/2026-09/featomic-prefix/lib/python3.12/site-packages/metatensor/lib:${LD_LIBRARY_PATH:-}"

mkdir -p "${OUT}/${LABEL}"
echo "=== dimer ${LABEL} ==="
set +e
"${REPRO}/h2h/optbench_launch.sh" am1-search "${OUT}/${LABEL}/gprd.log.record.json" python3 -- \
--binary "${GPRD}" --log "${OUT}/${LABEL}/gprd.log" --record "${OUT}/${LABEL}/gprd.log.record.json" -- \
  --pos "${POS}" \
  --potential mopac \
  --mopac-charge 0 \
  --mopac-spin 0 \
  --mopac-model 4 \
  --gp-nonperiodic true \
  --gp-model-profile extended \
  --ls-prior true \
  --gp-hssvd true \
  --linalg-threads "${LINALG_THREADS:-8}" \
  --eval-image1-each-phase false \
  --gp-observation-archive off
rc=$?
set -e
python3 - <<PY
import json, re, pathlib
log = pathlib.Path("${OUT}/${LABEL}/gprd.log").read_text()
calls = None
for pat in (
    r"Oracle calls \(dimer total\):\s*(\d+)",
    r"oracle_calls=(\d+)",
):
    m = re.search(pat, log, re.I)
    if m:
        calls = int(m.group(1))
        break
rec = {
    "label": "${LABEL}",
    "engine": "gprd_dimer",
    "potential": "mopac",
    "start": "baker1996_psi4",
    "ok": ${rc} == 0,
    "exit": ${rc},
    "calls": calls,
    "note": "Denzel 2018 analog: Baker 1996 TS guess, AM1 dimer",
}
pathlib.Path("${OUT}/${LABEL}/result.json").write_text(json.dumps(rec, indent=2)+"\n")
print(json.dumps(rec))
PY
exit ${rc}
