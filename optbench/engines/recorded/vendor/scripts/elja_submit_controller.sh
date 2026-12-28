#!/usr/bin/env bash
# usage: scripts/elja_submit_controller.sh --campaign NAME [--rev REV] [--allow-dirty] \
#            <snakemake arguments...>
#   e.g. scripts/elja_submit_controller.sh --campaign pub-c2f545383 --configfile \
#          umaRuns/config/fsm_guess_uma.yaml umaRuns/config/elja_runtime.yaml \
#          umaRuns/config/elja_publication_c2f545383.yaml -- \
#          results/elja/pub-c2f545383-baker/board.done
#
# Submits the campaign controller as one batch job, from its own git worktree
# of this repository at an exact commit:
#   - the worktree is $WT_ROOT/<campaign>-<shortsha> (WT_ROOT defaults to
#     ~/wt/gpr_optim_repro); the same campaign at the same commit reuses it;
#   - the controller, its rules, the launcher and the cell scripts all run
#     from that tree, so nobody pulling or switching branches in another
#     checkout changes what the campaign executes;
#   - configs named on the command line must exist in that commit;
#   - results and the Snakemake state live in
#     ~/var/scratch/<YYYY-MM>/campaigns/<campaign>/ (STATE_ROOT) and the
#     worktree links to them, so `git worktree remove` loses nothing;
#   - the revision and a dirty-tree flag reach plan.json and launch-*.json.
# Refuses when the worktree has uncommitted tracked changes (or, without
# --rev, the invoking checkout has) unless --allow-dirty is given, which is
# recorded. One controller per campaign; the account-wide submit limit of 100
# is checked against the profile's job cap.
# GPR_ENV_ROOT names the checkout whose pixi environment runs Snakemake
# (default: this checkout). Run it on the login node: one scheduler query and
# one submission.
set -euo pipefail

campaign=""; rev=""; allow_dirty=0; profile=elja; controller_args=()
while (( $# )); do
    case $1 in
        --campaign) campaign=$2; shift 2 ;;
        --rev) rev=$2; shift 2 ;;
        --allow-dirty) allow_dirty=1; shift ;;
        --profile) profile=$2; shift 2 ;;
        --controller-args) read -r -a controller_args <<< "$2"; shift 2 ;;
        *) break ;;
    esac
done
[[ -n $campaign ]] || { echo "usage: $0 --campaign NAME [--rev REV] [--allow-dirty] <snakemake arguments>" >&2; exit 2; }
[[ $campaign =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo "campaign name must be [A-Za-z0-9._-]" >&2; exit 2; }

base=$(cd "$(dirname "$0")/.." && pwd)
wt_root=${WT_ROOT:-$HOME/wt/gpr_optim_repro}
state_root=${STATE_ROOT:-$HOME/var/scratch/$(date +%Y-%m)/campaigns}
max_submit=${GPR_MAX_SUBMIT:-100}
# The checkout whose pixi environment provides Snakemake (scripts/elja_env.sbatch).
env_root=${GPR_ENV_ROOT:-$base}

tracked_changes() { git -C "$1" status --porcelain --untracked-files=no; }

if [[ -z $rev ]]; then
    rev=HEAD
    if [[ -n $(tracked_changes "$base") && $allow_dirty -eq 0 ]]; then
        echo "the checkout $base has uncommitted changes that the campaign would not run; commit them or pass --allow-dirty" >&2
        exit 1
    fi
fi
commit=$(git -C "$base" rev-parse --verify "${rev}^{commit}")
short=${commit:0:7}
name=$campaign-$short
wt=$wt_root/$name
job_name=gpr-ctl-$name
state=$state_root/$campaign

# Revisions share campaign results and workflow state. Hold the lock through
# submission so concurrent launchers cannot both observe an idle campaign.
mkdir -p "$state"
exec {controller_lock_fd}> "$state/.controller-submit.lock"
flock -x "$controller_lock_fd"
alive=$(squeue -h -u "$USER" -o '%i %j %T' | awk -v prefix="gpr-ctl-$campaign-" '
    index($2, prefix) == 1 && length($2) == length(prefix) + 7 &&
    substr($2, length(prefix) + 1) ~ /^[[:xdigit:]]+$/ { print }
')
if [[ -n $alive ]]; then
    echo "the controller of campaign $campaign is already queued or running: $alive" >&2
    echo "stop it with scancel <jobid>, or wait" >&2
    exit 1
fi

# The account allows 100 submitted jobs: this controller and its job cap on
# top of what is queued must fit.
profile_jobs=$(sed -n 's/^jobs: *\([0-9][0-9]*\).*/\1/p' "$base/umaRuns/profiles/$profile/config.yaml")
# A --jobs / -j on the command line replaces the profile's cap (a smaller cap
# keeps a campaign under the submit limit while the queue is crowded).
previous=""
for a in "$@"; do
    if [[ $previous == --jobs || $previous == -j ]] && [[ $a =~ ^[0-9]+$ ]]; then profile_jobs=$a; fi
    previous=$a
done
# Each pending array element consumes one submission slot.
queued=$(squeue -h -r -u "$USER" | wc -l)
if (( queued + profile_jobs + 1 > max_submit )); then
    echo "$queued jobs are queued or running; a controller adds up to $((profile_jobs + 1)) of the $max_submit allowed submissions" >&2
    exit 1
fi

if [[ -e $wt ]]; then
    head=$(git -C "$wt" rev-parse HEAD)
    [[ $head == "$commit" ]] || { echo "$wt is at $head, not $commit" >&2; exit 1; }
    if [[ -n $(tracked_changes "$wt") && $allow_dirty -eq 0 ]]; then
        echo "$wt has uncommitted changes; clean it or pass --allow-dirty" >&2
        exit 1
    fi
else
    mkdir -p "$wt_root"
    git -C "$base" worktree add -q --detach "$wt" "$commit"
    # The worktree directory may sit inside this checkout; keep it out of status.
    case $wt_root/ in
        "$base"/*) echo "/${wt#"$base"/}/" >> "$(git -C "$base" rev-parse --path-format=absolute --git-common-dir)/info/exclude" ;;
    esac
    # A checkout stamps every file with the checkout time; give each tracked
    # file its last commit time so the mtime trigger reruns only what a later
    # commit changed, not every rule whose script the new worktree holds.
    python3 "$wt/scripts/git_commit_mtimes.py" "$wt" > /dev/null
fi
dirty=0
[[ -z $(tracked_changes "$wt") ]] || dirty=1

# Inputs the commit does not carry: link one inflated copy.
data_source=${GPR_DATA_SOURCE:-$HOME/gpr_optim_repro/data}
if [[ -d $data_source && ! -e $wt/data/uma ]]; then
    "$wt/scripts/elja_link_data.sh" "$data_source" > /dev/null
fi

# Results and Snakemake state outlive the worktree.
mkdir -p "$state/results" "$state/snakemake"
for pair in "results:results" "snakemake:.snakemake"; do
    target=$state/${pair%%:*}; link=$wt/umaRuns/${pair##*:}
    if [[ -L $link ]]; then continue; fi
    if [[ -e $link ]]; then
        echo "$link exists and is not a link to $target; move it there first" >&2
        exit 1
    fi
    ln -s "$target" "$link"
done

# Snakemake reads configfile paths relative to umaRuns; they must be in the commit.
args=()
for a in "$@"; do
    a=${a#umaRuns/}
    if [[ $a == *.yaml || $a == *.yml ]]; then
        [[ -e $wt/umaRuns/$a ]] || { echo "config $a is not in commit $short; commit it first" >&2; exit 1; }
    fi
    args+=("$a")
done

export GPR_REPRO_ROOT=$wt GPR_ENV_ROOT=$env_root GPR_REPRO_REVISION=$commit \
       GPR_REPRO_DIRTY_ALLOWED=$allow_dirty GPR_CAMPAIGN=$campaign GPR_PROFILE=$profile
job=$(cd "$wt" && sbatch --parsable --job-name "$job_name" --chdir "$state" \
    --output "$state/%x-%j.log" \
    --export=ALL,GPR_REPRO_ROOT,GPR_ENV_ROOT,GPR_REPRO_REVISION,GPR_REPRO_DIRTY_ALLOWED,GPR_CAMPAIGN,GPR_PROFILE \
    ${controller_args[@]+"${controller_args[@]}"} \
    "$wt/scripts/elja_controller.sbatch" "${args[@]}")
cat > "$state/controller-$job.json" <<EOF
{
  "job": "$job",
  "campaign": "$campaign",
  "worktree": "$wt",
  "repro_revision": "$commit",
  "repro_tree_clean": $([[ $dirty -eq 0 ]] && echo true || echo false),
  "dirty_allowed": $([[ $allow_dirty -eq 1 ]] && echo true || echo false),
  "arguments": $(python3 -c 'import json, sys; print(json.dumps(" ".join(sys.argv[1:])))' "${args[@]}")
}
EOF
echo "$job"
