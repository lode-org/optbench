#!/usr/bin/env bash
#SBATCH --job-name=uma-cuda-export
#SBATCH --partition=gpu-1xA100,gpu-2xA100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=48G
#SBATCH --time=03:00:00
# Export UMA oracle packages for the GPU. An AOTInductor package runs on the
# device it was traced for, so the oracle of a native search is on the GPU
# only with a package exported there. The environment holds the torch of the
# runtime (2.8, CUDA 12.8 build) with fairchem; it is created once and reused.
# Each package is compared by the exporter with the eager model on the same
# device, and here with the forces of the CPU package's reference log.
# Usage: sbatch --export=ALL,GPR_REPRO_REVISION=<40 hex> uma_cuda_export.sbatch PANEL "LABEL ..."
set -euo pipefail
panel=${1:?baker or birkholz}
labels=${2:?labels}
repro_revision=${GPR_REPRO_REVISION:?exact reproduction revision}
rgpot_revision=${GPR_RGPOT_REVISION:-39de3cde166be91a322be17a231936eb0768b431}
# Another host names its own tree, as in device_search.sbatch; GPR_UMA_ENV
# is the Python environment with the CUDA build of torch.
root=${GPR_SEARCH_ROOT:-$HOME/var/scratch/2026-11/gpridge-release-candidate}
base=${GPR_SEARCH_REPRO:-$HOME/wt/gpr_optim_repro}
prefix=${GPR_SEARCH_ENV:-$HOME/wt/gpr_optim-env2/.pixi/envs/scalapack}
envdir=${GPR_UMA_ENV:-$HOME/var/scratch/2026-11/uma-cuda-env}
work=/tmp/uma-cuda-export-$SLURM_JOB_ID
record=$root/campaigns/uma-cuda-export-$SLURM_JOB_ID
mkdir -m 700 "$work"; mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
cp "$0" "$record/run.sbatch"
cleanup() {
 status=$?; set +e
 printf '%s\n' "$status" > "$record/exit-code"
 if test -f "$work/repro/.git"; then git -C "$base" worktree remove --force "$work/repro"; fi
 case $work in /tmp/uma-cuda-export-$SLURM_JOB_ID) python3 -c 'import shutil,sys; shutil.rmtree(sys.argv[1], ignore_errors=True)' "$work" ;; esac
}
trap cleanup EXIT
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv > "$record/device.txt"
# Compiling a CUDA package needs the CUDA toolkit: GPR_UMA_MODULES names the
# modules that provide it, and CUDA_HOME follows nvcc when it is not set.
if [[ -n ${GPR_UMA_MODULES:-} ]]; then set +u; module load $GPR_UMA_MODULES; set -u; module -t list 2> "$record/modules.txt"; fi
if [[ -z ${CUDA_HOME:-} ]] && command -v nvcc >/dev/null 2>&1; then export CUDA_HOME=$(dirname "$(dirname "$(command -v nvcc)")"); fi
echo "CUDA_HOME=${CUDA_HOME:-unset}"
if [ ! -x "$envdir/bin/python" ]; then
 uv venv --python 3.12 "$envdir"
 # The exporter is written for fairchem-core 2.23, which needs torch 2.13
 # (the pins of rgpot's own export environment). The package it writes is
 # loaded by the engine's libtorch. One resolution, so no later install
 # moves either pin.
 uv pip install --python "$envdir/bin/python" --index-strategy unsafe-best-match \
  --extra-index-url "https://download.pytorch.org/whl/${GPR_UMA_TORCH_INDEX:-cu130}" \
  "torch==2.13.*" "fairchem-core==2.23.0" e3nn numpy ase vesin
fi
"$envdir/bin/python" -c 'import torch, importlib.metadata as m; print("torch", torch.__version__, "cuda", torch.cuda.is_available(), torch.cuda.get_device_name(0)); print({n: m.version(n) for n in ("fairchem-core","e3nn","numpy","ase","vesin")})' | tee "$record/environment.txt"
uv pip freeze --python "$envdir/bin/python" > "$record/environment-freeze.txt"
git -C "$base" fetch https://github.com/HaoZeke/gpridge_repro.git "$repro_revision"
git -C "$base" worktree add --detach "$work/repro" "$repro_revision"
git clone -q https://github.com/OmniPotentRPC/rgpot.git "$work/rgpot"
git -C "$work/rgpot" checkout -q "$rgpot_revision"
printf '%s\n' "$rgpot_revision" > "$record/rgpot-revision.txt"
data=$root/publication-inputs-32874
manifest=$work/repro/umaRuns/config/native_${panel}_verified_3ddd83b77.json
# The exporter loads the package back in its own process, which runs on the
# C++ runtime of the system. A package compiled by a newer compiler than that
# runtime does not load there, so GPR_UMA_CC and GPR_UMA_CXX can name the
# system compiler; the engine's newer runtime loads either.
export CC=${GPR_UMA_CC:-$prefix/bin/x86_64-conda-linux-gnu-cc} CXX=${GPR_UMA_CXX:-$prefix/bin/x86_64-conda-linux-gnu-c++}
export PATH="$envdir/bin:$PATH"
failed=0
for label in $labels; do
 out=$record/$label
 status=0
 "$envdir/bin/python" "$work/repro/scripts/rebuild_uma_for_host.py" --device cuda --manifest "$manifest" \
  --data "$data" --exporter "$work/rgpot/scripts/export_uma_aoti.py" --label "$label" --output "$out" || status=$?
 printf 'EXPORT %s exit=%s\n' "$label" "$status"
 tail -4 "$out/export.log" | cut -c1-300 || true
 if [ -f "$out/$label.pt2" ]; then
  "$envdir/bin/python" - "$out/$label.pt2" <<'PY'
import json, sys, zipfile
with zipfile.ZipFile(sys.argv[1]) as z:
    for name in z.namelist():
        if name.endswith("metadata.json") or name.endswith("aot_inductor.metadata") or "metadata" in name.rsplit("/", 1)[-1]:
            try:
                meta = json.loads(z.read(name))
            except Exception:
                continue
            print(name, {k: meta[k] for k in meta if k.startswith("AOTI_")})
PY
 else
  failed=1
 fi
done
echo "UMA_CUDA_EXPORT_DONE failed=$failed"
exit "$failed"
