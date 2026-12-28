#!/usr/bin/env bash
#SBATCH --job-name=gpridge-module-search
#SBATCH --account=rohitg
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --time=08:00:00
#SBATCH --output=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/logs/%x-%j.log
# Complete saddle searches of paper reactions with the drivers of one
# GPRidge module that eb-local installed, the UMA oracle included. Nothing
# here is compiled: the module is loaded from the project prefix, described
# as a runtime by module_runtime.py, and the case runner of this repository
# runs each search and validates it.
#
# Usage: sbatch -p gpu_h100 --gpus-per-node=1 --export=ALL,GPR_MODULE=GPRidge/...,
#   GPR_SEARCH_BACKEND=kokkos-cuda,GPR_SEARCH_CASES="baker:01_hcn ...",
#   GPR_SEARCH_ORACLE_PACKAGES=DIR module_search.sbatch
set -euo pipefail
module=${GPR_MODULE:?the GPRidge module to load}
backend=${GPR_SEARCH_BACKEND:-kokkos-cuda}
cases=${GPR_SEARCH_CASES:-baker:01_hcn baker:09_parentdielsalder birkholz:16_oxirane birkholz:11_grignard}
root=${GPR_SEARCH_ROOT:-/scratch-shared/rohitg/2026-11-gpridge-submission}
prefix=${GPR_SEARCH_PREFIX:-$HOME/.local/share/gpridge/native-easybuild/software}
inputs=${GPR_SEARCH_INPUTS:-$root/search/publication-inputs-32874}
repro_repo=${GPR_REPRO_REPO:-}
repro_revision=${GPR_SEARCH_REPRO_REVISION:-}
if [[ -z $repro_repo && -z $repro_revision ]]; then
    echo "set GPR_REPRO_REPO or GPR_SEARCH_REPRO_REVISION" >&2
    exit 2
fi
ranks=${GPR_SEARCH_RANKS:-1}
threads=${GPR_SEARCH_THREADS:-8}
if [[ -n ${SLURM_NTASKS:-} ]] && (( SLURM_NTASKS < ranks )); then
    echo "SLURM_NTASKS=$SLURM_NTASKS is smaller than GPR_SEARCH_RANKS=$ranks; pass --ntasks=$ranks --cpus-per-task=$threads to sbatch" >&2
    exit 2
fi
record=$root/scaling/records/module-search-$SLURM_JOB_ID
# A node-local mount exists only with --constraint=scratch-node, and the GPU
# nodes do not have one for a plain job; the shared scratch holds the work.
work=$root/scaling/work/module-search-$SLURM_JOB_ID
mkdir -p "$record" "$work/tmp"
exec > >(tee "$record/runner.log") 2>&1
cp "$0" "$record/run.sbatch"
finish() {
    status=$?
    set +e
    kill "${telemetry:-}" 2>/dev/null
    printf 'MODULE_SEARCH_EXIT_CODE=%s\n' "$status" | tee "$record/exit-code"
    if test -d "$work/results"; then tar -czf "$record/results.tar.gz" --exclude=.rgpot-cache -C "$work" results; fi
}
trap finish EXIT
lscpu > "$record/cpu.txt"
if [[ $backend == kokkos-cuda || -n ${GPR_SEARCH_ORACLE_PACKAGES:-} ]]; then
    nvidia-smi -q > "$record/device.txt"
    nvidia-smi dmon -s um -d 1 -o T > "$record/dmon.txt" &
    telemetry=$!
fi
set +u
module purge
module load 2026
export PATH="$HOME/.local/bin:$PATH"
export EB_LOCAL_CONFIG="${EB_LOCAL_CONFIG:-$HOME/.local/bin/config.toml}"
eval "$(eb-local --project "$prefix" env)"
# The runner and its validation need numpy and ASE, which the stack has.
module load "$module" ASE/3.28.0-gfbf-2026.1
# The dimer stage writes its parameters as a Cap'n Proto message with
# pycapnp, and the validation reads con files with readcon; the stack has
# neither, so a virtual environment over the
# stack's Python adds it, built against the module's Cap'n Proto when there
# is no wheel.
python3 -m venv --system-site-packages "$work/venv"
"$work/venv/bin/python" -m pip install -q pycapnp readcon
"$work/venv/bin/python" -m pip freeze > "$record/venv-freeze.txt"
python=$work/venv/bin/python
set -u
module -t list 2> "$record/modules.txt"
eb-local --version > "$record/eb-local.txt"
installed=${EBROOTGPRIDGE:?the module sets EBROOTGPRIDGE}
release_tag=${GPR_TAG:-v1.1.1}
src_repo=${GPR_SEARCH_SRC:-/scratch-shared/rohitg/gpridge-${release_tag}-src}
revision=$(git -C "$src_repo" rev-parse "${release_tag}^{commit}")
printf 'release_tag=%s\nmodule=%s\nprefix=%s\nrevision=%s\n' "$release_tag" "$module" "$installed" "$revision" > "$record/module.txt"
git -C "$src_repo" archive "$release_tag" | tar -x -C "$work" --one-top-level=source
# The runner's validation reads the oracle's message schema from the rgpot
# revision the source pins.
rgpot_url=$(awk -F' = ' '$1 == "url" { print $2 }' "$work/source/subprojects/rgpot.wrap")
rgpot_rev=$(awk -F' = ' '$1 == "revision" { print $2 }' "$work/source/subprojects/rgpot.wrap")
git init -q "$work/rgpot"
git -C "$work/rgpot" fetch -q --depth 1 "$rgpot_url" "$rgpot_rev"
mkdir -p "$work/source/subprojects/rgpot/CppCore/rgpot/rpc"
git -C "$work/rgpot" show "FETCH_HEAD:CppCore/rgpot/rpc/Potentials.capnp" \
    > "$work/source/subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp"
if [[ -n $repro_repo ]]; then
    mkdir -p "$work/repro/data"
    for sub in scripts umaRuns config optbench workflow; do
        if [[ -e "$repro_repo/$sub" ]]; then
            cp -a "$repro_repo/$sub" "$work/repro/"
        fi
    done
    mkdir -p "$work/repro/analysis"
    cp -a "$repro_repo"/analysis/*.py "$work/repro/analysis/"
else
    git clone -q https://github.com/HaoZeke/gpridge_repro.git "$work/repro"
    git -C "$work/repro" checkout -q --detach "$repro_revision"
fi
mkdir -p "$work/repro/data"
for dataset in baker uma birkholz environments; do
    rm -rf "$work/repro/data/$dataset"
    ln -s "$inputs/$dataset" "$work/repro/data/$dataset"
done
"$python" "$work/repro/scripts/module_runtime.py" "$installed" --source-revision "$revision" \
    --module "$module" --destination "$work/runtime"
cp "$work/runtime/runtime.json" "$record/"
export GPR_SOURCE_ROOT=$work/source GPR_REPRO_ROOT=$work/repro TMPDIR=$work/tmp PYTHONNOUSERSITE=1
export CUDA_CACHE_PATH=$work/cuda-cache
"$python" "$work/repro/scripts/module_search.py" --runtime "$work/runtime" --backend "$backend" \
    --repro "$work/repro" --record "$record" --work "$work" \
    --repetitions "${GPR_SEARCH_REPS:-1}" --ranks "${GPR_SEARCH_RANKS:-1}" --threads "${GPR_SEARCH_THREADS:-8}" \
    --linalg-mode "${GPR_SEARCH_LINALG_MODE:-}" --oracle-packages "${GPR_SEARCH_ORACLE_PACKAGES:-}" $cases
printf '%s\n' MODULE_SEARCH_DONE
