#!/usr/bin/env bash
# Validate a frozen development runtime with fixtures from its source archive.
set -euo pipefail
: "${GPR_SOURCE_REVISION:?}"
: "${GPR_SOURCE_ARCHIVE:?}"
: "${GPR_SOURCE_SHA256:?}"
: "${GPR_RUNTIME_DIR:?}"
: "${GPR_VALIDATION_OUTPUT:?}"
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
out="$GPR_VALIDATION_OUTPUT"
mkdir -p "$out"
python - <<'PYFIXTURES'
import hashlib, json, os, tarfile
from pathlib import Path
archive = Path(os.environ['GPR_SOURCE_ARCHIVE'])
runtime = Path(os.environ['GPR_RUNTIME_DIR'])
out = Path(os.environ['GPR_VALIDATION_OUTPUT'])
with archive.open('rb') as stream:
    if hashlib.file_digest(stream, 'sha256').hexdigest() != os.environ['GPR_SOURCE_SHA256']:
        raise ValueError('source archive checksum differs')
manifest = json.loads((runtime / 'runtime.json').read_text())
if manifest['source_revision'] != os.environ['GPR_SOURCE_REVISION']:
    raise ValueError('runtime revision differs from requested validation')
for name, record in manifest['files'].items():
    with (runtime / name).open('rb') as stream:
        if hashlib.file_digest(stream, 'sha256').hexdigest() != record['sha256']:
            raise ValueError(f'runtime file checksum differs: {name}')
with tarfile.open(archive) as stream:
    provenance = json.load(stream.extractfile('source-provenance.json'))
    if provenance['source_revision'] != manifest['source_revision']:
        raise ValueError('fixture revision differs from runtime')
    members = [m for m in stream.getmembers()
               if m.name.startswith('tests/reference/')]
    if not members:
        raise ValueError('source archive has no reference fixtures')
    stream.extractall(out, members=members, filter='data')
(out / 'source.json').write_text(json.dumps(provenance, indent=2) + '\n')
(out / 'runtime.json').write_text(json.dumps(manifest, indent=2) + '\n')
PYFIXTURES
cd "$out"
export LD_LIBRARY_PATH="$GPR_RUNTIME_DIR/lib:$LD_LIBRARY_PATH"
status=0
for suite in test_gpr test_scg test_additive_pair_kernel test_kernel_operator test_manifold_energy_force_kernel test_measured_curvature \
             test_ci_index_certificate test_atomic_dimer test_dimer test_dimerrotrem \
             test_dest_dimer_rotation test_dimer_ua test_gpneb test_outer_iter_composition_trace; do
    code=0
    "$GPR_RUNTIME_DIR/tests/$suite" --gtest_output="json:$out/$suite.json" \
        > "$out/$suite.log" 2>&1 || code=$?
    printf '%s %s\n' "$suite" "$code" >> "$out/status.txt"
    if (( code != 0 )); then status=1; fi
done
for suite in test_distributed_index_certificate test_mpi_communicator; do
    code=0
    mpirun -np 4 --oversubscribe "$GPR_RUNTIME_DIR/tests/$suite" \
        > "$out/$suite.log" 2>&1 || code=$?
    printf '%s %s\n' "$suite" "$code" >> "$out/status.txt"
    if (( code != 0 )); then status=1; fi
done
code=0
mpirun -np 4 --oversubscribe "$GPR_RUNTIME_DIR/tests/test_gpneb" \
    --gtest_filter=GPNEBTest.ModelLeaseRestoresPhysicalPosteriorAfterBurstRefit:GPNEBTest.ModelLeaseRestoresActiveCorrectionAfterBurstRefit:GPNEBTest.HssvdImageLeaseRetainsActivePosteriorAcrossOwnerSwitches:GPNEBTest.ImageLeaseResynchronizesGlobalParametersChangedDuringBurst:OCINEBControllerTest.MmfHandbackReportsMaximumAtomicForce:OCINEBControllerTest.MmfHarvestIncludesReplacedSeedRows:OCINEBControllerTest.MmfHarvestIncludesCorrectedForceAtRetainedGeometry:OCINEBControllerTest.MmfHarvestPreservesAbsoluteEnergies:GPNEBTest.RepeatedImageMeasurementUpdatesEverySelectedPosterior:GPNEBTest.RepeatedGlobalMeasurementUpdatesSelectedImageTargets \
    > "$out/test_gpneb_model_lease_np4.log" 2>&1 || code=$?
printf '%s %s\n' test_gpneb_model_lease_np4 "$code" >> "$out/status.txt"
if (( code != 0 )); then status=1; fi
cat "$out/status.txt"
exit "$status"
