#!/usr/bin/env bash
# Hermes 500 dimer campaign as a Slurm array, one task per cell.
#
# The census, the inputs and the AOTI packages are all materialized
# before submission, so a task resolves nothing: it reads its line of
# the manifest and runs one saddle search. That keeps the failure of any
# one cell local to that cell.
#
# Required in the environment (or edited here):
#   H_ROOT      campaign root holding manifest/, inputs/, packages/
#   H_DRIVER    gprd binary
#   H_REPRO     reproducer checkout that routes the cell through optbench run
#   H_PYTHON    python that can run the runner
#   H_LIBS      colon-separated paths prepended to LD_LIBRARY_PATH
#SBATCH --job-name=hermes500
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
set -uo pipefail

H_ROOT=${H_ROOT:?set H_ROOT}
H_DRIVER=${H_DRIVER:?set H_DRIVER}
H_REPRO=${H_REPRO:?set H_REPRO}
H_PYTHON=${H_PYTHON:-python3}
H_FMAX=${H_FMAX:-0.01}
H_TASK=${H_TASK:-omol}
H_ACTIVE_SET=${H_ACTIVE_SET:-0}
H_TIMEOUT=${H_TIMEOUT:-13800}
MANIFEST=${H_MANIFEST:-$H_ROOT/manifest/cells.tsv}

if [[ -n "${H_LIBS:-}" ]]; then
  export LD_LIBRARY_PATH="$H_LIBS:${LD_LIBRARY_PATH:-}"
fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-8}}

line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST")
if [[ -z "$line" ]]; then
  echo "no manifest line ${SLURM_ARRAY_TASK_ID}" >&2
  exit 2
fi
IFS=$'\t' read -r label package cell_in spin charge <<<"$line"

cell="$H_ROOT/cells/gp_dimer/$label"
mkdir -p "$cell"
out="$cell/result.json"
# A finished cell is left alone so a resubmitted array fills only holes.
if [[ -f "$out" ]]; then
  echo "already done: $label"
  exit 0
fi

extra=()
if [[ "$H_ACTIVE_SET" != "0" ]]; then
  extra+=(--active-set "$H_ACTIVE_SET")
fi

"${H_REPRO:?set H_REPRO}/h2h/optbench_launch.sh" hermes-uma "$out" "$H_PYTHON" -- \
  --cell "$cell" \
  --arm gp_dimer \
  --kind gp \
  --driver "$H_DRIVER" \
  --pos "$cell_in/pos.con" \
  --direction "$cell_in/direction.dat" \
  --params "$cell_in/params.bin" \
  --model "$package" \
  --task "$H_TASK" \
  --charge "$charge" \
  --spin "$spin" \
  --fmax "$H_FMAX" \
  --timeout "$H_TIMEOUT" \
  --out "$out" \
  "${extra[@]}"
rc=$?
echo "cell=$label rc=$rc"
# The runner records a failed cell rather than raising, so a nonzero rc
# here means the runner itself did not get to write one.
exit $rc
