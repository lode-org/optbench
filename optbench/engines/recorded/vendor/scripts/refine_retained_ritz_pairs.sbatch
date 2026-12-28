#!/usr/bin/env bash
#SBATCH --job-name=gpr-refine-ritz
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
export CUDA_VISIBLE_DEVICES=""
: "${GPR_CASE:?}"
: "${GPR_SOURCE_ROOT:?}"
: "${GPR_BUILD_DIR:?}"
out="$GPR_REPRO_ROOT/results/native-validation/refine-ritz-$SLURM_JOB_ID"
mkdir -p "$out"
exec > >(tee -a "$out/run.log") 2>&1
kernel="$GPR_CASE/saddle/obs-archive/kernel.txt"
if [[ ! -f "$kernel" ]]; then kernel="$GPR_CASE/band/obs-archive/kernel.txt"; fi
python "$GPR_REPRO_ROOT/analysis/audit_measured_ritz_history.py" \
    --archive "$GPR_CASE/saddle/obs-archive" \
    --kernel "$kernel" \
    --library "$GPR_BUILD_DIR/lib/libreadcon_db.so" --output "$out/ritz.json"
python - "$GPR_REPRO_ROOT" "$GPR_CASE" "$GPR_SOURCE_ROOT" "$GPR_BUILD_DIR" "$out" "$@" <<'PYREFINE'
import json
import os
from pathlib import Path
import subprocess
import sys
repro, case, source, runtime, output = map(Path, sys.argv[1:6])
rows = set(map(int, sys.argv[6:]))
report = json.loads((output / 'ritz.json').read_text())
key = os.environ.get('GPR_RITZ_GEOMETRY', 'geometry')
if key not in ('geometry', 'first_negative_geometry'):
    raise ValueError('unknown retained Ritz geometry')
selected = [group for group in report['groups'] if group['midpoint_row'] in rows]
if {group['midpoint_row'] for group in selected} != rows:
    raise ValueError('requested retained midpoint is missing')
for group in selected:
    name = f"row-{group['midpoint_row']}"
    geometry = output / f'{name}.json'
    if group[key] is None:
        raise ValueError('requested subspace has no negative pair')
    geometry.write_text(json.dumps(group[key], indent=2) + '\n')
    subprocess.run([sys.executable, str(repro / 'analysis/audit_curvature_spacing.py'),
                    '--case', str(case), '--source', str(source), '--runtime', str(runtime),
                    '--geometry', str(geometry), '--divisors', '1', '2', '4',
                    '--output', str(output / name)], check=True)
PYREFINE
