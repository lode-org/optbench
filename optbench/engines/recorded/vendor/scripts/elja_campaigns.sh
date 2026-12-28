#!/usr/bin/env bash
# usage: scripts/elja_campaigns.sh list
#        scripts/elja_campaigns.sh prune [--dry-run]
# list: the campaign worktrees under $WT_ROOT (default ~/wt/gpr_optim_repro)
# with their revision and the state of their controller job.
# prune: remove the worktrees whose controller has finished and whose results
# and Snakemake state are links to a directory outside the worktree. Anything
# else is kept and reported.
set -euo pipefail
wt_root=${WT_ROOT:-$HOME/wt/gpr_optim_repro}
base=$(cd "$(dirname "$0")/.." && pwd)
action=${1:-list}; shift || true
dry=0; [[ ${1:-} == --dry-run ]] && dry=1

for wt in "$wt_root"/*-[0-9a-f][0-9a-f][0-9a-f][0-9a-f][0-9a-f][0-9a-f][0-9a-f]; do
    [[ -f $wt/.git ]] || continue
    name=$(basename "$wt")
    rev=$(git -C "$wt" rev-parse --short HEAD)
    live=$(squeue -h -u "$USER" -n "gpr-ctl-$name" -o '%T' | head -1)
    state=${live:-finished}
    results=$(readlink "$wt/umaRuns/results" 2>/dev/null || true)
    case $action in
        list)
            printf '%-44s %s  controller %-9s results %s\n' "$name" "$rev" "$state" "${results:-in-tree}" ;;
        prune)
            if [[ -n $live ]]; then
                echo "keep   $name: controller $live"
            elif [[ -z $results || $results == "$wt"/* ]]; then
                echo "keep   $name: results are inside the worktree"
            elif [[ -n $(git -C "$wt" status --porcelain --untracked-files=no) ]]; then
                echo "keep   $name: uncommitted changes"
            elif (( dry )); then
                echo "would remove $name (results at $results)"
            else
                for link in results .snakemake; do
                    [[ -L $wt/umaRuns/$link ]] && rm "$wt/umaRuns/$link"
                done
                rm -f "$wt/data"/{baker,birkholz,environments,petmad,uma} 2>/dev/null || true
                git -C "$base" worktree remove "$wt"
                echo "removed $name (results at $results)"
            fi ;;
        *) echo "usage: $0 list|prune [--dry-run]" >&2; exit 2 ;;
    esac
done
