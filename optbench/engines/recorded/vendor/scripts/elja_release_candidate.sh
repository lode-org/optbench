#!/usr/bin/env bash
# usage: scripts/elja_release_candidate.sh REVISION [snakemake arguments...]
#   e.g. scripts/elja_release_candidate.sh 0f6c47f8dd8b55eefb5ae771f978ff4c6d080c8c
#        scripts/elja_release_candidate.sh 0f6c47f8dd8b55eefb5ae771f978ff4c6d080c8c --dry-run
#
# The three repetitions of the Baker and Birkholz boards under the 0.5.0
# publication protocol, on a runtime built from GPRidge REVISION (the full
# 40-character commit): variant source, build, suites and package, then the
# boards, in one controller job with at most 16 jobs at a time.
#   - writes umaRuns/config/release_candidate_<sha9>.yaml and
#     release_records_candidate_<sha9>.yaml with
#     scripts/release_candidate_config.py and commits them when they are new
#     or changed, because a controller runs only committed configurations;
#   - submits the controller of campaign candidate-<sha9> through
#     scripts/elja_submit_controller.sh with the target native_all.
# The worktrees, the campaign state, the GPRidge clone, the source trees and
# the runtimes live in the run tree (GPR_RUN_TREE). GPR_ENV_ROOT names the
# checkout whose pixi environment runs Snakemake and GPR_DATA_SOURCE the
# inflated inputs, as for the 0.5.0 record. Prints the controller job.
# Run it on the login node from a clean checkout.
set -euo pipefail

revision=${1:-}
[[ $revision =~ ^[0-9a-f]{40}$ ]] || { echo "usage: $0 REVISION (full 40-character commit) [snakemake arguments]" >&2; exit 2; }
shift
base=$(cd "$(dirname "$0")/.." && pwd)
run_tree=${GPR_RUN_TREE:-$HOME/var/scratch/2026-11/gpridge-release-candidate}
env_root=${GPR_ENV_ROOT:-$HOME/wt/gpr_optim_repro}
data_source=${GPR_DATA_SOURCE:-$HOME/wt/gpr_optim_repro/data}
short=${revision:0:9}

# The configuration names the run tree relative to $HOME where it lies under it.
case $run_tree in
    "$HOME"/*) named_tree="\$HOME/${run_tree#"$HOME"/}" ;;
    *) named_tree=$run_tree ;;
esac
candidate_options=()
if [[ -n ${GPR_IRC_CERTIFICATE:-} ]]; then
    candidate_options+=(--irc-certificate "$GPR_IRC_CERTIFICATE")
fi
mapfile -t written < <("$env_root/.pixi/envs/default/bin/python" \
    "$base/scripts/release_candidate_config.py" candidate "$revision" --run-tree "$named_tree" "${candidate_options[@]}")
git -C "$base" add -- "${written[@]}"
if ! git -C "$base" diff --cached --quiet -- "${written[@]}"; then
    git -C "$base" commit -q -m "chore(release): add the release-candidate configuration of GPRidge $short" \
        -- "${written[@]}"
fi

WT_ROOT=$run_tree/wt STATE_ROOT=$run_tree/campaigns \
GPR_DATA_SOURCE=$data_source GPR_ENV_ROOT=$env_root \
    bash "$base/scripts/elja_submit_controller.sh" --campaign "candidate-$short" --jobs 16 "$@" \
    --configfile config/fsm_guess_uma.yaml "config/release_candidate_$short.yaml" -- native_all
