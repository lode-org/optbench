#!/usr/bin/env bash
#SBATCH --job-name=gp-quadratic-evidence
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:03:00
set -euo pipefail
: "${GPR_REPRO_ROOT:?}"
: "${GPR_SOURCE_ROOT:?}"
: "${GPR_SOURCE_REVISION:?}"
output="$GPR_REPRO_ROOT/results/native-validation/quadratic-evidence-${SLURM_JOB_ID}"
mkdir -p "$output" "$GPR_SOURCE_ROOT/build"
printf '%s\n' "$GPR_SOURCE_REVISION" > "$output/revision.txt"
sha256sum "$GPR_SOURCE_ROOT/gpr/ml/gp/QuadraticEvidence.h" "$GPR_SOURCE_ROOT/tests/gpr/ml/QuadraticEvidenceTest.cpp" > "$output/source.sha256"
c++ -std=c++20 -O2 -I"$GPR_SOURCE_ROOT" "$GPR_SOURCE_ROOT/tests/gpr/ml/QuadraticEvidenceTest.cpp" -pthread -lgtest_main -lgtest -o "$GPR_SOURCE_ROOT/build/test_quadratic_evidence"
"$GPR_SOURCE_ROOT/build/test_quadratic_evidence" --gtest_output="json:$output/tests.json" > "$output/tests.log" 2>&1
