#!/usr/bin/env bash
#SBATCH --job-name=gpr-curvature-native
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:45:00
set -euo pipefail
: "${GPR_SOURCE_ROOT:?}"
: "${GPR_REPRO_ROOT:?}"
: "${GPR_ENV_PREFIX:?}"
: "${GPR_CURVATURE_ARCHIVE:?}"
: "${GPR_CURVATURE_REVISION:?}"
export GPR_BUILD_DIR=${GPR_BUILD_DIR:-build-terra-current}
source "$GPR_REPRO_ROOT/scripts/native_source_lock.sh"
source "$GPR_REPRO_ROOT/scripts/native_environment.sh"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 GPR_NUM_THREADS=1
out="$GPR_REPRO_ROOT/results/native-validation/curvature-integration-${SLURM_JOB_ID:?}"
mkdir -p "$out"
export GPR_CURVATURE_OUTPUT="$out"
python - <<'PYSTAGE'
import hashlib,json,os,tarfile
from pathlib import Path
root=Path(os.environ['GPR_SOURCE_ROOT'])
archive=Path(os.environ['GPR_CURVATURE_ARCHIVE'])
allowed={'gpr/optimization/SmoothedCurvatureSpectrum.h',
         'tests/gpr/optimization/MeasuredCurvatureSpectrumTest.cpp'}
with tarfile.open(archive) as stream:
    files={m.name for m in stream.getmembers() if m.isfile()}
    if files != allowed or any(not (m.isfile() or m.isdir()) for m in stream.getmembers()):
        raise ValueError('unexpected curvature overlay members')
    before={str(p):hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files}
    stream.extractall(root,filter='data')
    after={str(p):hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files}
manifest=root/'source-provenance.json'
record={'overlay_revision':os.environ['GPR_CURVATURE_REVISION'],
        'archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),
        'base_source_provenance':json.loads(manifest.read_text()),
        'files_before':before,'files_after':after,
        'scope':'Existing source plus the two recorded curvature files; no driver source is staged.'}
(Path(os.environ['GPR_CURVATURE_OUTPUT'])/'source.json').write_text(json.dumps(record,indent=2)+'\n')
PYSTAGE
cd "$GPR_SOURCE_ROOT"
ninja -C "$GPR_BUILD_DIR" -j "$SLURM_CPUS_PER_TASK" \
    tests/test_measured_curvature tests/test_ci_index_certificate \
    tests/test_distributed_index_certificate tests/test_atomic_dimer \
    > "$out/build.log" 2>&1
sha256sum "$GPR_BUILD_DIR/libgpr_optim.so" \
    "$GPR_BUILD_DIR/tests/test_measured_curvature" \
    "$GPR_BUILD_DIR/tests/test_ci_index_certificate" \
    "$GPR_BUILD_DIR/tests/test_distributed_index_certificate" \
    "$GPR_BUILD_DIR/tests/test_atomic_dimer" > "$out/binaries.sha256"
status=0
for suite in test_measured_curvature test_ci_index_certificate test_atomic_dimer; do
    code=0
    "$GPR_BUILD_DIR/tests/$suite" --gtest_output="json:$out/$suite.json" \
        > "$out/$suite.log" 2>&1 || code=$?
    printf '%s %s\n' "$suite" "$code" >> "$out/status.txt"
    if (( code != 0 )); then status=1; fi
done
code=0
mpirun -np 4 --oversubscribe "$GPR_BUILD_DIR/tests/test_distributed_index_certificate" \
    > "$out/test_distributed_index_certificate.log" 2>&1 || code=$?
printf '%s %s\n' test_distributed_index_certificate "$code" >> "$out/status.txt"
if (( code != 0 )); then status=1; fi
cat "$out/status.txt"
exit "$status"
