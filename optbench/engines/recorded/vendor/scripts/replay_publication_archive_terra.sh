#!/usr/bin/env bash
#SBATCH --job-name=jcim-replay
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=2
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:10:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
archive=${GPR_PUBLICATION_ARCHIVE:?}
output="$repro/build/publication-replay-${SLURM_JOB_ID:?}"
mkdir -p "$output"
exec > >(tee "$output/run.log") 2>&1
trap 'status=$?; printf "{\"exit_code\":%s,\"elapsed_seconds\":%s}\n" "$status" "$SECONDS" > "$output/result.json"' EXIT
export PATH="$prefix/bin:$PATH" OPAL_PREFIX="$prefix"
python "$repro/scripts/package_publication.py" verify "$archive" \
    --extract "$output/extracted" --report "$output/archive-verification.json"
cd "$output/extracted"
python analysis/export_jcim_evidence.py --repro . \
    --output results/publication-figures-c555918f7/data --check > "$output/table-check.json"
python scripts/replay_publication.py --panel baker --label 01_hcn \
    --output "$output/hcn"
python - "$output" <<'PYREPORT'
import json, sys
from pathlib import Path
root = Path(sys.argv[1]); result = json.loads((root/'hcn/baker/01_hcn/result.json').read_text())
if not result['passed'] or result['validation']['n_imaginary'] != 1:
    raise RuntimeError('Archive replay did not certify HCN')
summary = {key: result[key] for key in ('passed', 'search_calls', 'validation_calls', 'total_oracle_calls', 'pipeline_wall_s')}
summary['max_force_eV_per_A'] = result['validation']['max_force_eV_per_A']
summary['n_imaginary'] = result['validation']['n_imaginary']
summary['source_revision'] = result['runtime']['source_revision']
(root/'replay-verification.json').write_text(json.dumps(summary, indent=2)+'\n')
print(json.dumps(summary, indent=2))
PYREPORT
