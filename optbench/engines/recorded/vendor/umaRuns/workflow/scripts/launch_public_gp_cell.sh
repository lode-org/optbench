#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# One public-GP cell. ENGINE is catlearn, aenet, gpatom-neb, gpatom-aidts,
# gpr-calculator, dlfind-gprts, or dlfind-gprmep. SET is baker or birkholz.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
ENGINE="${1:?engine}"
LABEL="${2:?label}"
SET="${3:-${PUBLIC_GP_SET:-baker}}"
REPRO="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
PY="${PUBLIC_GP_PYTHON:-python3}"
SCRIPTS="${REPRO}/umaRuns/workflow/scripts"
OUT="${PUBLIC_GP_OUT:-${REPRO}/umaRuns/results/baselines/public_gp}/${ENGINE}"
mkdir -p "${OUT}"

if [[ "${SET}" == "baker" ]]; then
  ENDS="${BAKER_ENDS:?BAKER_ENDS}"
  CENSUS="${BAKER_CENSUS:?BAKER_CENSUS}"
elif [[ "${SET}" == "birkholz" ]]; then
  ENDS="${BIRK_ENDS:?BIRK_ENDS}"
  CENSUS="${BIRK_CENSUS:?BIRK_CENSUS}"
else
  echo "unknown set ${SET}" >&2
  exit 2
fi
RX="${ENDS}/${LABEL}/reactant.con"
PX="${ENDS}/${LABEL}/product.con"
if [[ ! -f "${RX}" || ! -f "${PX}" ]]; then
  "${REPRO}/h2h/optbench_launch.sh" public-mlneb "${OUT}/${LABEL}.json" "${PY}" -- --label "${LABEL}" --out "${OUT}/${LABEL}.json" \
    --record-error "missing endpoints ${RX}" || true
  exit 1
fi
read -r CHARGE SPIN < <("${PY}" - "${CENSUS}" "${LABEL}" <<'PY'
import json, sys
census = json.load(open(sys.argv[1]))
label = sys.argv[2]
systems = census["systems"]
if isinstance(systems, dict):
    row = systems[label]
else:
    row = next(item for item in systems if item["label"] == label)
print(int(row["charge"]), int(row["spin"]))
PY
)

run() {
  "$@" || echo "exit $?"
}

case "${ENGINE}" in
  catlearn)
    CATLEARN="${CATLEARN_ROOT:-${HOME}/var/scratch/2026-10/gpridge-public-gp/src/CatLearn}"
    run "${REPRO}/h2h/optbench_launch.sh" public-mlneb "${OUT}/${LABEL}.json" "${PY}" -- \
      --label "${LABEL}" --reactant "${RX}" --product "${PX}" \
      --charge "${CHARGE}" --spin "${SPIN}" --panel "${SET}" \
      --catlearn-root "${CATLEARN}" --model uma-s-1p1 \
      --out "${OUT}/${LABEL}.json" \
      --fmax "${FMAX:-0.0514221}" --wall-s "${WALL_S:-2700}" \
      --steps "${STEPS:-400}" --ml-steps "${ML_STEPS:-400}" \
      --n-images "${N_IMAGES:-8}"
    ;;
  aenet)
    run "${REPRO}/h2h/optbench_launch.sh" public-aenet "${OUT}/${LABEL}.json" "${PY}" -- \
      --label "${LABEL}" --reactant "${RX}" --product "${PX}" \
      --charge "${CHARGE}" --spin "${SPIN}" --panel "${SET}" \
      --model uma-s-1p1 --out "${OUT}/${LABEL}.json" \
      --fmax "${FMAX:-0.0514221}" --wall-s "${WALL_S:-2700}" \
      --ml-steps "${ML_STEPS:-250}" --n-images "${N_IMAGES:-8}"
    ;;
  gpatom-neb)
    run "${REPRO}/h2h/optbench_launch.sh" public-gpatom-neb "${OUT}/${LABEL}.json" "${PY}" -- \
      --label "${LABEL}" --reactant "${RX}" --product "${PX}" \
      --charge "${CHARGE}" --spin "${SPIN}" --panel "${SET}" \
      --model uma-s-1p1 --out "${OUT}/${LABEL}.json" \
      --fmax "${FMAX:-0.0514221}" --wall-s "${WALL_S:-2700}" \
      --ml-steps "${ML_STEPS:-250}" --n-images "${N_IMAGES:-8}"
    ;;
  gpatom-aidts)
    run "${REPRO}/h2h/optbench_launch.sh" public-gpatom-aidts "${OUT}/${LABEL}.json" "${PY}" -- \
      --label "${LABEL}" --reactant "${RX}" --product "${PX}" \
      --charge "${CHARGE}" --spin "${SPIN}" --panel "${SET}" \
      --model uma-s-1p1 --out "${OUT}/${LABEL}.json" \
      --fmax "${FMAX:-0.0514221}" --wall-s "${WALL_S:-2700}" \
      --steps "${STEPS:-200}"
    ;;
  gpr-calculator)
    GPR_ROOT="${GPR_CALC_ROOT:?GPR_CALC_ROOT}"
    run "${REPRO}/h2h/optbench_launch.sh" public-gpr-calculator "${OUT}/${LABEL}.json" "${PY}" -- \
      --label "${LABEL}" --reactant "${RX}" --product "${PX}" \
      --charge "${CHARGE}" --spin "${SPIN}" --panel "${SET}" \
      --model uma-s-1p1 --gpr-root "${GPR_ROOT}" \
      --out "${OUT}/${LABEL}.json" \
      --fmax "${FMAX:-0.0514221}" --wall-s "${WALL_S:-2700}" \
      --steps "${STEPS:-400}" --n-images "${N_IMAGES:-8}"
    ;;
  dlfind-gprts|dlfind-gprmep)
    if [[ "${ENGINE}" == "dlfind-gprts" ]]; then
      export DLFIND_IOPT=101
    else
      export DLFIND_IOPT=102
    fi
    export DLFIND_POTENTIAL=uma
    export DLFIND_REACTANT="${RX}"
    export DLFIND_PRODUCT="${PX}"
    export DLFIND_CHARGE="${CHARGE}"
    export DLFIND_SPIN="${SPIN}"
    export DLFIND_OUT="${OUT}"
    export PUBLIC_GP_PYTHON="${PY}"
    bash "${SCRIPTS}/run_dlfind_gprts.sh" "${LABEL}"
    ;;
  *)
    echo "unknown engine ${ENGINE}" >&2
    exit 2
    ;;
esac
echo "wrote ${OUT}/${LABEL}.json"
