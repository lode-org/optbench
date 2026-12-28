#!/usr/bin/env bash
#SBATCH --job-name=gpr-training-audit
#SBATCH --partition=cpu
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:05:00
set -euo pipefail
: "${GPR_REPRO_ROOT:?}"
: "${GPR_ENV_PREFIX:?}"
: "${GPR_RUNTIME_DIR:?}"
: "${GPR_FIXTURE_ROOT:?}"
source "$GPR_REPRO_ROOT/scripts/native_environment.sh"
out="$GPR_REPRO_ROOT/results/native-validation/training-audit-${SLURM_JOB_ID}"
mkdir -p "$out"
cp -a "$GPR_FIXTURE_ROOT/tests" "$out/tests"
cp "$GPR_RUNTIME_DIR/runtime.json" "$out/runtime.json"
export LD_LIBRARY_PATH="$GPR_RUNTIME_DIR/lib:$LD_LIBRARY_PATH"
cd "$out"
# The first fixture initializes MPI and the second fits a new model whose
# distributed factorization grid has not been configured.
for ranks in 1 "${SLURM_NTASKS:-4}"; do
    export GPR_TRAINING_AUDIT="$out/training-audit-$ranks.txt"
    code=0
    mpirun -np "$ranks" --oversubscribe \
        "$GPR_RUNTIME_DIR/tests/test_gpr" \
        --gtest_filter=GaussianProcessRegressionTest.evaluateEnergyAndGradient:GaussianProcessRegressionTest.AnnealBudgetCountsIndependentTiedParameters \
        > "$out/test-$ranks.log" 2>&1 || code=$?
    printf '%s\n' "$code" > "$out/test-$ranks.status"
    python "$GPR_REPRO_ROOT/analysis/check_training_audit.py" \
        "$GPR_TRAINING_AUDIT" --dimensions 9 --output "$out/audit-$ranks.json"
    if (( code != 0 )); then exit "$code"; fi
done
python - "${SLURM_NTASKS:-4}" <<'PY'
import json
from pathlib import Path
import sys
reference = json.loads(Path("audit-1.json").read_text())
parallel = json.loads(Path(f"audit-{sys.argv[1]}.json").read_text())
result = {"reference": reference, "parallel": parallel,
          "same_records": reference["sha256"] == parallel["sha256"]}
result["passed"] = reference["valid"] and parallel["valid"] and result["same_records"]
Path("comparison.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result))
raise SystemExit(0 if result["passed"] else 1)
PY
