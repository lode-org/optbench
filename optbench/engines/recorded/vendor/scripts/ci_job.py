#!/usr/bin/env python3
"""Run one release-readiness CI job in a variant's source worktree.

usage: ci_job.py --job NAME --jobs JOBS.yaml --source SOURCE.json --out-dir DIR [--variant NAME]
           [--prefix DIR] [--repro DIR]

Writes DIR/<job>.log and DIR/result.json (always), and DIR/summary.json when
every command exited 0. A required tool that is not on PATH fails the job.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import yaml


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--job", required=True)
    parser.add_argument("--jobs", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--variant", default="variant")
    parser.add_argument("--base", default="origin/develop", help="revision {base} stands for")
    parser.add_argument("--prefix", help="the pinned toolchain prefix, exported as GPR_ENV_PREFIX")
    parser.add_argument("--repro", help="this repository's root, exported as GPR_REPRO_ROOT")
    args = parser.parse_args()
    job = yaml.safe_load(args.jobs.read_text())["jobs"][args.job]
    source = json.loads(args.source.read_text())
    worktree = Path(source["worktree"])
    args.out_dir.mkdir(parents=True, exist_ok=True)
    log = args.out_dir / f"{args.job}.log"
    result = {"job": args.job, "revision": source["revision"], "log": str(log), "passed": False,
              "commands": []}

    def finish(passed, reason, code):
        if log.exists():
            log_text = log.read_text(errors="replace")
            report = {}
            for name, pattern in (job.get("report") or {}).items():
                found = re.findall(pattern, log_text, re.M)
                if found:
                    last = found[-1]
                    report[name] = last if isinstance(last, str) else last[0]
            if report:
                result["report"] = report
        result.update(passed=passed, reason=reason)
        text = json.dumps(result, indent=2) + "\n"
        (args.out_dir / "result.json").write_text(text)
        if passed:
            (args.out_dir / "summary.json").write_text(text)
        print(json.dumps(result))
        return code

    env = dict(os.environ)
    if args.prefix:
        env["GPR_ENV_PREFIX"] = args.prefix
    if args.repro:
        env["GPR_REPRO_ROOT"] = args.repro
    env["PATH"] = ":".join([str(Path.home() / ".pixi/bin"), str(Path.home() / ".local/bin"), env.get("PATH", "")])
    missing = [t for t in job.get("requires", []) if shutil.which(t, path=env["PATH"]) is None]
    if missing:
        return finish(False, f"required tools not on PATH: {', '.join(missing)}", 1)
    if job.get("private_worktree"):
        # Jobs that build inside the tree (editable installs, subproject
        # outputs) get a tree of their own, so another job's files cannot
        # reach them.
        # A fresh name per run: a worktree moved aside stays registered in git
        # and would block its old path.
        private = worktree.with_name(f"{worktree.name}.ci-{args.job}-{int(time.time())}")
        added = subprocess.run(["git", "-C", str(worktree), "worktree", "add", "-q", "--detach",
                                str(private), source["revision"]], capture_output=True, text=True)
        if added.returncode != 0:
            return finish(False, f"private worktree failed: {added.stderr.strip()[:200]}", 1)
        worktree = private
        result["worktree"] = str(private)
    # A cargo cache of the job's own: another process cleaning or refreshing
    # ~/.cargo while a crate is compiled removed sources under the compiler
    # (highs-sys), so no job reads the shared registry. Two jobs of one
    # worktree run at once (the Elja build and coverage legs), and a registry
    # they share is unpacked under each other, so the cache is per job.
    cargo_home = worktree / "build" / f"cargo-home-{args.variant}-{args.job}"
    env["CARGO_HOME"] = str(cargo_home)
    # Seed the job's cache from the account's registry so a compute node
    # downloads only what the login node has not fetched, and retry the
    # downloads it still needs: one failed crate download stopped a leg.
    seed = Path.home() / ".cargo" / "registry"
    if seed.is_dir() and not (cargo_home / "registry").exists():
        cargo_home.mkdir(parents=True, exist_ok=True)
        subprocess.run(["cp", "-a", str(seed), str(cargo_home / "registry")], check=False)
    env["CARGO_NET_RETRY"] = "10"
    work = worktree / "build" / f"ci-{args.variant}-{args.job}"
    if work.exists():
        work.rename(work.with_name(f"{work.name}.stale.{int(time.time())}"))
    work.parent.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    with log.open("w") as stream:
        prefix_line = job.get("shell_prefix")
        failed = []
        for command in job["commands"]:
            text = " ".join(command.split()).replace("{work}", str(work)).replace("{base}", args.base)
            if prefix_line:
                text = f"{prefix_line} && {text}"
            stream.write(f"\n$ {text}\n")
            stream.flush()
            offset = stream.tell()
            done = subprocess.run(["bash", "-e", "-o", "pipefail", "-c", text], cwd=worktree, env=env,
                                  stdout=stream, stderr=subprocess.STDOUT)
            stream.flush()
            with log.open("rb") as reader:
                reader.seek(offset)
                tail = reader.read().decode(errors="replace").strip().splitlines()[-4:]
            result["commands"].append({"command": text, "exit": done.returncode, "tail": tail})
            if done.returncode != 0:
                failed.append(f"command exited {done.returncode}: {text[:100]}")
                if not job.get("keep_going", False):
                    result["seconds"] = round(time.monotonic() - started, 1)
                    return finish(False, failed[0], 1)
    result["seconds"] = round(time.monotonic() - started, 1)
    log_text = log.read_text(errors="replace")
    if failed:
        return finish(False, "; ".join(failed), 1)
    missing_lines = [p for p in (job.get("expect") or []) if not re.search(p, log_text, re.M)]
    if missing_lines:
        return finish(False, "expected output not found: " + ", ".join(missing_lines), 1)
    return finish(True, "", 0)


if __name__ == "__main__":
    sys.exit(main())
