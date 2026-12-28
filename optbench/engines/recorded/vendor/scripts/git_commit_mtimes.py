#!/usr/bin/env python3
"""Set every tracked file's modification time to the time of its last commit.

usage: git_commit_mtimes.py WORKTREE

A fresh checkout stamps every file with the checkout time, so a campaign
worktree at a new revision makes unchanged scripts and configs look newer
than results produced from an older worktree, and Snakemake's mtime trigger
reruns them. With commit times, only files that a later commit changed are
newer (the remedy in the Snakemake FAQ, "Git is messing up the modification
times of my input files"). One `git log` pass covers the whole tree.
"""

import os
import subprocess
import sys


def main(worktree: str) -> None:
    tracked = set(subprocess.run(
        ["git", "-C", worktree, "ls-files", "-z"],
        check=True, capture_output=True).stdout.decode().split("\0")) - {""}
    log = subprocess.run(
        ["git", "-C", worktree, "log", "--format=@%ct", "--name-only", "-z", "HEAD"],
        check=True, capture_output=True).stdout.decode()
    stamp = None
    seen = {}
    for field in log.split("\0"):
        for line in field.split("\n"):
            if not line:
                continue
            if line.startswith("@"):
                stamp = int(line[1:])
            elif line in tracked and line not in seen:
                seen[line] = stamp
    for path, when in seen.items():
        full = os.path.join(worktree, path)
        if os.path.lexists(full) and not os.path.islink(full):
            os.utime(full, (when, when))
    print(f"{len(seen)} of {len(tracked)} tracked files stamped with their commit time")


if __name__ == "__main__":
    main(sys.argv[1])
