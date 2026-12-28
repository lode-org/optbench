#!/usr/bin/env bash
# Hermes 500 in one allocation, farming cells across the node's cores.
#
# A Slurm array is the natural shape for 500 independent cells, but the
# cluster caps submitted jobs, so the campaign takes one allocation and
# farms the manifest inside it. Each cell is single-threaded by
# construction (the driver stages single-threaded BLAS), so the farm
# width is just the core count.
#
# Environment: see hermes_array.sbatch; H_WIDTH sets concurrent cells.
#SBATCH --job-name=hermes500
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=1-00:00:00
set -uo pipefail

H_ROOT=${H_ROOT:?set H_ROOT}
H_DRIVER=${H_DRIVER:?set H_DRIVER}
H_RUNNER=${H_RUNNER:?set H_RUNNER}
H_PYTHON=${H_PYTHON:-python3}
H_FMAX=${H_FMAX:-0.01}
H_TASK=${H_TASK:-omol}
H_ACTIVE_SET=${H_ACTIVE_SET:-0}
H_TIMEOUT=${H_TIMEOUT:-13800}
H_WIDTH=${H_WIDTH:-${SLURM_CPUS_ON_NODE:-8}}
MANIFEST=${H_MANIFEST:-$H_ROOT/manifest/cells.tsv}

if [[ -n "${H_LIBS:-}" ]]; then
  export LD_LIBRARY_PATH="$H_LIBS:${LD_LIBRARY_PATH:-}"
fi
# One thread per cell; the farm supplies the parallelism.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

run_cell() {
  IFS=$'\t' read -r label package cell_in spin charge <<<"$1"
  [[ -z "${label:-}" ]] && return 0
  local cell="$H_ROOT/cells/gp_dimer/$label"
  local out="$cell/result.json"
  [[ -f "$out" ]] && { echo "skip $label"; return 0; }
  mkdir -p "$cell"
  local extra=()
  [[ "$H_ACTIVE_SET" != "0" ]] && extra+=(--active-set "$H_ACTIVE_SET")
  "${H_REPRO:?set H_REPRO}/h2h/optbench_launch.sh" hermes-uma "$out" "$H_PYTHON" -- \
    --cell "$cell" --arm gp_dimer --kind gp \
    --driver "$H_DRIVER" \
    --pos "$cell_in/pos.con" --direction "$cell_in/direction.dat" \
    --params "$cell_in/params.bin" \
    --model "$package" --task "$H_TASK" \
    --charge "$charge" --spin "$spin" \
    --fmax "$H_FMAX" --timeout "$H_TIMEOUT" --out "$out" \
    "${extra[@]}" > /dev/null 2>&1
  echo "done $label rc=$?"
}
export -f run_cell
export H_ROOT H_DRIVER H_REPRO H_PYTHON H_FMAX H_TASK H_ACTIVE_SET H_TIMEOUT

# The mint runs alongside the campaign, so the set of coverable cells
# grows while the farm works. Rebuild the manifest and sweep again until
# a pass adds nothing new: that is the campaign covering every cell the
# packages allow, without a human resubmitting between waves.
H_PASSES=${H_PASSES:-40}
previous=-1
for pass in $(seq 1 "$H_PASSES"); do
  if [[ -n "${H_CENSUS:-}" && -n "${H_PACKAGES:-}" && -n "${H_INPUTS:-}" ]]; then
    "$H_PYTHON" "$H_ROOT/bin/hermes_manifest.py" \
      --census "$H_CENSUS" --package-dir "$H_PACKAGES" \
      --input-root "$H_INPUTS" --out "$MANIFEST" \
      --skipped "$H_ROOT/manifest/skipped.tsv" || true
  fi
  total=$(wc -l < "$MANIFEST")
  done_now=$(find "$H_ROOT/cells/gp_dimer" -name result.json 2>/dev/null | wc -l)
  echo "=== pass $pass $(date -Iseconds) manifest=$total done=$done_now"
  # Nothing coverable yet, or everything covered: wait for the mint to
  # widen the manifest rather than spinning through the pass budget.
  if [[ "$total" -eq 0 || "$done_now" -ge "$total" ]]; then
    if [[ "$done_now" -eq "$previous" && "$total" -ne 0 ]]; then
      echo "=== nothing left to cover"; break
    fi
    previous=$done_now
    sleep 300
    continue
  fi
  # --halt never: one cell's crash is a data point, not a campaign stop.
  if command -v parallel >/dev/null 2>&1; then
    parallel --will-cite -j "$H_WIDTH" --halt never run_cell {} < "$MANIFEST"
  else
    # xargs carries no dependency and is enough: one line, one call.
    tr '\n' '\0' < "$MANIFEST" \
      | xargs -0 -P "$H_WIDTH" -I{} bash -c 'run_cell "$@"' _ {}
  fi
  previous=$done_now
done
echo "=== hermes farm end $(date -Iseconds) done=$(find "$H_ROOT/cells/gp_dimer" -name result.json 2>/dev/null | wc -l)"
