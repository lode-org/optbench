#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Same Baker 1996 AM1 dimer as run_baker1996_am1_dimer.sh, plus SOAP
# environment residuals on the featomic-linked binary.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"

OPTIM="${GPR_OPTIM:-${HOME}/Git/Github/TheochemUI/gpr_optim}"
REPRO="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
MOPACC="${MOPACC_ROOT:-${HOME}/Git/Github/OmniPotentRPC/mopacc}"
SCRATCH="${MOPACC_SCRATCH:-${HOME}/var/scratch/2026-09/mopacc-env}"
FEAT="${FEATOMIC_PREFIX:-${HOME}/var/scratch/2026-09/featomic-prefix}"
OUT="${AM1_OUT:-${REPRO}/umaRuns/results/baselines/gprd_am1_soap}"
GPRD="${GPRD_BIN:-${OPTIM}/build-am1-featomic/gprd}"
LABEL="${1:-01_hcn}"
POS="${REPRO}/umaRuns/provenance/baker1996_ts/${LABEL}.con"

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/.local/share/mamba}"
set +u
eval "$(micromamba shell hook -s bash)"
micromamba activate "${SCRATCH}"
set -u
export MOPACC_LIBRARY="${MOPACC}/build-mopac/libmopacc.so"
export LD_LIBRARY_PATH="${MOPACC}/build-mopac:${CONDA_PREFIX}/lib:${FEAT}/lib/python3.12/site-packages/featomic/lib:${FEAT}/lib/python3.12/site-packages/metatensor/lib:${LD_LIBRARY_PATH:-}"

if ! ldd "${GPRD}" | rg -q featomic; then
  echo "gprd is not linked to featomic: ${GPRD}" >&2
  ldd "${GPRD}" >&2 || true
  exit 2
fi

mkdir -p "${OUT}/${LABEL}"
echo "=== dimer SOAP ${LABEL} ==="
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
  --gp-environment-residuals true \
  --gp-active-posterior true \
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
soap = bool(re.search(r"Active kernel evidence: soap", log))
pair_soap = bool(re.search(r"Active kernel evidence: pair\+soap", log))
rec = {
    "label": "${LABEL}",
    "engine": "gprd_dimer",
    "potential": "mopac",
    "start": "baker1996_psi4",
    "kernel": "extended+soap",
    "ok": ${rc} == 0,
    "exit": ${rc},
    "calls": calls,
    "soap_evidence": soap,
    "pair_soap_evidence": pair_soap,
}
pathlib.Path("${OUT}/${LABEL}/result.json").write_text(json.dumps(rec, indent=2)+"\n")
print(json.dumps(rec))
PY
exit ${rc}
