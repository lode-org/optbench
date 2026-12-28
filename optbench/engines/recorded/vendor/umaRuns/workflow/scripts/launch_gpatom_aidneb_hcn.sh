#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Baker HCN: ase-gpatom AIDNEB on UMA via FAIRChem. Same endpoints-irc and fmax
# as launch_mlneb_smoke.sh / run_mlneb_cell.py.
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"
ROOT="${GPR_OPTIM_REPRO:-$HOME/Git/Github/TheochemUI/gpr_optim_repro}"
OPTIM="${GPR_OPTIM:-$HOME/Git/Github/TheochemUI/gpr_optim}"
OUT="${GPATOM_OUT:-$ROOT/umaRuns/results/baselines/ase_gpatom}"
SCRIPT="$ROOT/umaRuns/workflow/scripts/run_gpatom_aidneb_cell.py"
LABEL="${LABEL:-01_hcn}"
mkdir -p "$OUT"

record_error() {
  local err="$1"
  uv run --script "$SCRIPT" \
    --label "$LABEL" \
    --out "$OUT/$LABEL.json" \
    --record-error "$err" || true
}

PRELOG="$OUT/preflight.log"
if ! uv run --script "$SCRIPT" \
  --label preflight \
  --out "$OUT/preflight.json" \
  --preflight >"$PRELOG" 2>&1; then
  err="ase-gpatom AIDNEB import/preflight failed"
  if [[ -f "$PRELOG" ]]; then
    err="$err: $(tr '\n' ' ' <"$PRELOG" | cut -c1-400)"
  fi
  record_error "$err"
  echo "preflight failed" >&2
  exit 1
fi

rx="$OPTIM/bench_data/baker/endpoints-irc/$LABEL/reactant.con"
px="$OPTIM/bench_data/baker/endpoints-irc/$LABEL/product.con"
echo "=== $LABEL ==="
"$ROOT/h2h/optbench_launch.sh" public-gpatom-neb "$OUT/$LABEL.json" "uv run --script" -- \
  --label "$LABEL" \
  --reactant "$rx" \
  --product "$px" \
  --model uma-s-1p1 \
  --out "$OUT/$LABEL.json" \
  --fmax "${FMAX:-0.0514221}" \
  --wall-s "${WALL_S:-2700}" \
  --ml-steps "${ML_STEPS:-250}" \
  --n-images "${N_IMAGES:-8}" || {
  rc=$?
  if [[ ! -f "$OUT/$LABEL.json" ]]; then
    record_error "uv run --script failed without writing $OUT/$LABEL.json"
  fi
  echo "exit $rc"
}
echo "wrote $OUT"
