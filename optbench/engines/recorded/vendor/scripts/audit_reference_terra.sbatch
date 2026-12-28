#!/usr/bin/env bash
#SBATCH --job-name=gpr-reference-audit
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin reference "$@"
geometry=${1:?Provide the reference geometry}
model=${2:?Provide the oracle model}
runtime=${3:?Provide the native runtime}
charge=${4:?Provide the molecular charge}
spin=${5:?Provide the spin multiplicity}
engine="$runtime/subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
sha256sum "$geometry" "$model" "$runtime/runtime.json" "$engine"     "$source_root/scripts/validate_saddle.py"     "$source_root/scripts/rgpot_uma_calculator.py" > "$output/inputs.sha256"
export CUDA_VISIBLE_DEVICES=""
python "$source_root/scripts/validate_saddle.py"     --geometry "$geometry" --model "$model" --uma-engine "$engine"     --uma-schema "$source_root/subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp"     --uma-charge "$charge" --uma-spin "$spin" --uma-task omol     --json "$output/reference.json"
