#!/usr/bin/env bash
# Check native orchestration, retained observations, and true-surface certificates.
set -euo pipefail
: "${GPR_REPRO_ROOT:?}"
: "${GPR_SOURCE_ROOT:?}"
: "${GPR_ENV_PREFIX:?}"
: "${GPR_NATIVE_BUILD:?}"
: "${GPR_VALIDATION_OUTPUT:?}"
: "${RGSADDLE_LIBRARY:?}"
# The tests run with the interpreter of the calling environment. The build
# environment puts its own Python first, which has no test packages.
python=$(command -v python)
source "$GPR_REPRO_ROOT/scripts/native_environment.sh"
export LD_LIBRARY_PATH="$GPR_NATIVE_BUILD/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
mkdir -p "$GPR_VALIDATION_OUTPUT"
cd "$GPR_REPRO_ROOT"
"$python" -m pip freeze > "$GPR_VALIDATION_OUTPUT/python-packages.txt"
"$python" -m pytest -q tests --tb=short \
    --junitxml="$GPR_VALIDATION_OUTPUT/tests.xml" \
    > "$GPR_VALIDATION_OUTPUT/run.log" 2>&1
