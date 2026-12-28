#!/usr/bin/env bash
#SBATCH --job-name=gpr-revision-campaign
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=06:00:00
# A periodic campaign at one GPRidge revision: source, build, validation,
# pinned OptBench tree, cells and record table, inside this allocation.
#
# usage: sbatch [sbatch options] scripts/run_revision_campaign.sbatch PROFILE \
#            [KEY=VALUE ...] [-- TARGET ...]
#
# PROFILE is a revision-parametric OptBench profile (a [revision] table).
# KEY=VALUE replaces a profile value: gpridge_revision, gpridge_source,
# optbench_revision, optbench_source, campaign, scratch, environment and the
# bisect_* values (scripts/revision_campaign.py lists them). Without a TARGET
# the campaign runs to its record table. Everything is written under the
# profile's roots.scratch; the campaign directory holds the Snakemake state.
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
profile=$(realpath "${1:?Pass a revision-parametric OptBench TOML profile}")
shift
overrides=()
targets=()
while (( $# )); do
    case $1 in
        --) shift; targets=("$@"); break ;;
        *=*) overrides+=("$1"); shift ;;
        *) printf 'expected KEY=VALUE or -- TARGET, not %s\n' "$1" >&2; exit 2 ;;
    esac
done
python="$repro/.pixi/envs/default/bin/python"
plan=$("$python" "$repro/scripts/revision_campaign.py" paths --shell \
    --profile "$profile" --repro "$repro" "${overrides[@]/#/--config=}")
eval "$plan"
if [[ -z ${GPR_REPRO_REVISION:-} ]]; then
    GPR_REPRO_REVISION=$(git -C "$repro" rev-parse HEAD 2>/dev/null || true)
fi
export GPR_REPRO_REVISION
export GPR_ENV_PREFIX=$REVISION_ENVIRONMENT
source "$repro/scripts/native_environment.sh"
mkdir -p "$REVISION_CAMPAIGN_DIR"
cd "$REVISION_CAMPAIGN_DIR"
exec "$repro/.pixi/envs/default/bin/snakemake" \
    --snakefile "$repro/optbench/workflow/Snakefile" \
    --cores "${SLURM_CPUS_PER_TASK:-1}" \
    --resources "mem_mb=${SLURM_MEM_PER_NODE:-6000}" \
    --keep-going --printshellcmds --latency-wait 30 \
    --config "profile=$profile" "${overrides[@]}" -- "${targets[@]}"
