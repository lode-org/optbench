#!/usr/bin/env bash
#SBATCH --job-name=gpr-lean-audit
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
archive=${GPR_LEAN_ARCHIVE:?Set GPR_LEAN_ARCHIVE}
packages=${GPR_LEAN_PACKAGES:-}
prefix=${GPR_LEAN_PREFIX:?Set GPR_LEAN_PREFIX}
output="$repro/results/native-validation/lean-${SLURM_JOB_ID:?Run through Slurm}"
mkdir -p "$output/source/.lake"
export GPR_LEAN_OUTPUT="$output"
export PATH="$prefix/bin:/usr/bin:$PATH"
export LEAN_NUM_THREADS="$SLURM_CPUS_PER_TASK"
exec > >(tee -a "$output/run.log") 2>&1
python3 - <<'PY'
import hashlib, json, os, time
from pathlib import Path
archive=Path(os.environ['GPR_LEAN_ARCHIVE'])
record={'source_revision':os.environ['GPR_SOURCE_REVISION'],
        'repro_revision':os.environ['GPR_REPRO_REVISION'],
        'archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),
        'job_id':os.environ['SLURM_JOB_ID'], 'started_at':time.time()}
Path(os.environ['GPR_LEAN_OUTPUT'],'provenance.json').write_text(json.dumps(record,indent=2)+'\n')
PY
finish() {
    status=$?
    trap - EXIT
    python3 - "$status" <<'PY'
import json, os, sys, time
from pathlib import Path
out=Path(os.environ['GPR_LEAN_OUTPUT'])
record=json.loads((out/'provenance.json').read_text())
result={'exit_code':int(sys.argv[1]),'elapsed_seconds':time.time()-record['started_at']}
(out/'result.json').write_text(json.dumps(result,indent=2)+'\n')
PY
    exit "$status"
}
trap finish EXIT
printf '%s  %s\n' "${GPR_SOURCE_SHA256:?Set GPR_SOURCE_SHA256}" "$archive" | sha256sum --check
tar --extract --gzip --file "$archive" --directory "$output/source" --strip-components=2
if [ -n "$packages" ]; then
    ln -s "$packages" "$output/source/.lake/packages"
fi
cd "$output/source"
if [ -z "$packages" ]; then
    lake exe cache get
fi
python3 - <<'PY'
import json, subprocess
from pathlib import Path
for package in json.loads(Path('lake-manifest.json').read_text())['packages']:
    if package['type']!='git':
        continue
    folder=Path('.lake/packages')/package['name']
    actual=subprocess.check_output(['git','-C',str(folder),'rev-parse','HEAD'],text=True).strip()
    if actual!=package['rev']:
        raise RuntimeError('dependency revision mismatch: '+package['name'])
    print(package['name'],actual)
PY
lean --version
lake build GprOptim
cat > "$output/source/CheckActiveAxioms.lean" <<'LEAN'
import GprOptim.ActivePosterior
#print axioms activeConditionalCovariance_posSemidef
#print axioms activeConditionalCovariance_zero_correction
#print axioms activeConditionalCovariance_null
LEAN
lake env lean CheckActiveAxioms.lean | tee "$output/active-axioms.txt"
if rg -q 'sorryAx' "$output/active-axioms.txt"; then
    exit 1
fi
