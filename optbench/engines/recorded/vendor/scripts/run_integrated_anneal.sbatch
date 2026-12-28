#!/usr/bin/env bash
#SBATCH --job-name=gpr-integrated-anneal
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=26G
#SBATCH --time=00:30:00
set -euo pipefail
: "${GPR_SOURCE_ROOT:?}"
: "${GPR_REPRO_ROOT:?}"
: "${GPR_ENV_PREFIX:?}"
: "${GPR_SOURCE_ARCHIVE:?}"
: "${GPR_SOURCE_SHA256:?}"
: "${GPR_SOURCE_REVISION:?}"
: "${GPR_BUILD_DIR:?}"
: "${RGSADDLE_LIBRARY:?}"
source "$GPR_REPRO_ROOT/scripts/native_source_lock.sh"
source "$GPR_REPRO_ROOT/scripts/native_environment.sh"
printf '%s  %s\n' "$GPR_SOURCE_SHA256" "$GPR_SOURCE_ARCHIVE" | sha256sum --check -
python "$GPR_REPRO_ROOT/scripts/stage_native_source.py" \
    "$GPR_SOURCE_ARCHIVE" "$GPR_SOURCE_ROOT"
python - <<'PYREV'
import json, os
from pathlib import Path
source = json.loads((Path(os.environ['GPR_SOURCE_ROOT']) / 'source-provenance.json').read_text())
assert source['source_revision'] == os.environ['GPR_SOURCE_REVISION']
print(json.dumps(source))
PYREV
out="$GPR_REPRO_ROOT/results/native-validation/develop-${GPR_SOURCE_REVISION:0:9}-${SLURM_JOB_ID}"
mkdir -p "$out"
cp "$GPR_SOURCE_ROOT/source-provenance.json" "$out/source.json"
cd "$GPR_SOURCE_ROOT"
ninja -C "$GPR_BUILD_DIR" -j "$SLURM_CPUS_PER_TASK" \
    gprd gprn subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so \
    tests/test_gpr tests/test_kernel_operator > "$out/build.log" 2>&1
status=0
for suite in test_gpr test_kernel_operator; do
    code=0
    "$GPR_BUILD_DIR/tests/$suite" --gtest_output="json:$out/$suite.json" \
        > "$out/$suite.log" 2>&1 || code=$?
    printf '%s %s\n' "$suite" "$code" >> "$out/status.txt"
    if (( code != 0 )); then status=1; fi
done
runtime="$GPR_REPRO_ROOT/software/develop-${GPR_SOURCE_REVISION:0:9}"
python "$GPR_REPRO_ROOT/scripts/package_native_runtime.py" \
    --build "$GPR_SOURCE_ROOT/$GPR_BUILD_DIR" \
    --saddle-library "$RGSADDLE_LIBRARY" --destination "$runtime" \
    --source-revision "$GPR_SOURCE_REVISION" > "$out/package.json"
# Both configurations carry the same active posterior and stopping rules.
# Zero anneal budget and period select the evidence-driven native policy.
export GPR_STAGE_TIMEOUT=120
export SLURM_CONF=/etc/slurm-llnl/slurm.conf
for setting in off on; do
    "$GPR_REPRO_ROOT/h2h/optbench_launch.sh" native-launch "$out/native-launch-$setting.json" python -- \
        --repro "$GPR_REPRO_ROOT" --source "$GPR_SOURCE_ROOT" \
        --build "$runtime" --prefix "$GPR_ENV_PREFIX" \
        --manifest "$GPR_REPRO_ROOT/umaRuns/config/native_develop_anneal_$setting.json" \
        --output "$GPR_REPRO_ROOT/results/terra-develop-${GPR_SOURCE_REVISION:0:9}-anneal-$setting" \
        --partition cpu --set birkholz \
        --labels 07_dacp2 11_grignard 14_hydro 16_oxirane \
        --mpi-ranks 4 --cpu-slots-per-rank 2 --max-running 2 --memory 12G \
        > "$out/launch-$setting.json"
done
cat "$out/status.txt"
exit "$status"
