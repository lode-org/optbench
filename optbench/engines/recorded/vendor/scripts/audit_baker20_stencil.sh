#!/usr/bin/env bash
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source_root="$repro/software/native-22a2b7767"
runtime="$source_root/build-native"
export GPR_ENV_PREFIX="$(dirname "$repro")/gpr_optim/.pixi/envs/scalapack"
source "$repro/scripts/native_environment.sh"
for displacement in 0.001 0.005 0.01; do
    output="$repro/results/baker20-stencil-1064a6a92/h$displacement"
    mkdir -p "$output"
    python "$repro/analysis/audit_soft_saddle.py" \
        --source "$source_root" --runtime "$runtime" \
        --geometry "$repro/analysis/fixtures/baker20_index_1064a6a92.xyz" \
        --model "$repro/data/uma/baker24_fr/20_hconh3_cation.pt2" \
        --charge 1 --spin 1 --displacement "$displacement" --output "$output" \
        > "$output/run.log" 2>&1
done
