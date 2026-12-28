#!/usr/bin/env bash
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
cd "${GPR_SOURCE_ROOT:?}"
output=${GPR_VALIDATION_OUTPUT:?}
build=${GPR_BUILD_DIR:-build-native}
sha256sum --check "$output/source-files.sha256"
status=0
for program in "$@"; do
    "$build/$program" --gtest_output="json:$output/${program##*/}.json" > "$output/${program##*/}.log" 2>&1 || status=$?
done
mpirun -n 2 "$build/tests/test_gpneb" --gtest_filter='GPNEBTest.*Contact*:GPNEBTest.RepeatedCompressionRetainsTheEndpointDistanceFloor' > "$output/mpi-contact.log" 2>&1 || status=$?
sha256sum --check "$output/source-files.sha256" || status=$?
python - "$output" "$status" <<'PY'
import json
from pathlib import Path
import sys
root = Path(sys.argv[1])
result = {'exit_code': int(sys.argv[2]), 'suites': {}}
for path in sorted(root.glob('test_*.json')):
    data = json.loads(path.read_text())
    result['suites'][path.stem] = {key: data.get(key) for key in ('tests', 'failures', 'disabled', 'time')}
(root / 'test-results.json').write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result))
PY
exit "$status"
