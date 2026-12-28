#!/usr/bin/env python3
"""Run one test suite of a variant build in its own log directory.

usage: variant_test.py --suite NAME --suites SUITES.yaml --build BUILD.json --out-dir DIR
           [--model-dir DIR] [--expected-from DIR] [--expected N] [--allow-count-change]

Writes DIR/<suite>.log, DIR/result.json (always) and DIR/summary.json (a pass).
Each invocation also retains its log and result under DIR/attempts/. Exit status 0 only when the suite
passed by its own summary line (see umaRuns/config/variant_suites.yaml) and its
test count does not fall below the expected one (a previous variant's summary
or an explicit number).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import yaml


def judge(kind: str, text: str, exit_code: int, expect: str | None = None, allow_skips: bool = False):
    """Return (passed, count, reason) from a suite's output."""
    if exit_code != 0:
        return False, None, f"exit status {exit_code}"
    if kind == "gtest":
        found = re.findall(r"^\[  PASSED  \] (\d+) tests?\.", text, re.M)
        if not found:
            return False, None, "no '[  PASSED  ] N tests' summary line"
        if re.search(r"^\[  FAILED  \]", text, re.M):
            return False, int(found[-1]), "a failure line is present"
        if not allow_skips and re.search(r"^\[  SKIPPED \]", text, re.M):
            return False, int(found[-1]), "a test was skipped"
        count = int(found[-1])
        return (count > 0), count, ("" if count > 0 else "zero tests ran")
    if kind == "pytest":
        found = re.findall(r"(\d+) passed", text)
        if not found:
            skipped = re.findall(r"(\d+) skipped", text)
            return False, None, ("every test was skipped" if skipped else "no 'N passed' summary")
        if re.search(r"\d+ (failed|error)", text):
            return False, int(found[-1]), "failures or errors reported"
        if not allow_skips and re.search(r"\d+ skipped", text):
            return False, int(found[-1]), "a test was skipped"
        return True, int(found[-1]), ""
    if kind == "line":
        hits = re.findall(expect or "", text, re.M)
        return (len(hits) == 1), len(hits), ("" if len(hits) == 1 else f"expected line {expect!r} not found once")
    return False, None, f"unknown kind {kind}"



def judge_meson(path: Path, exit_code: int):
    """Reject unsuccessful targets and failures or skips in captured output."""
    if exit_code != 0:
        return False, None, f"exit status {exit_code}"
    try:
        records = [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
    except (OSError, ValueError) as error:
        return False, None, f"cannot read Meson test results: {error}"
    if not records:
        return False, 0, "zero Meson tests ran"
    if any(not isinstance(record, dict) or not record.get("name") for record in records):
        return False, None, "invalid Meson test record"
    failed = []
    for record in records:
        result = record.get("result")
        if result != "OK":
            failed.append((record, str(result or "missing result")))
            continue
        output = "\n".join(str(record.get(stream) or "")
                           for stream in ("stdout", "stderr"))
        output = re.sub(r"\x1b\[[0-?]*[ -/]*[@-~]", "", output)
        marker = re.search(r"^\[\s*(FAILED|SKIPPED)\s*\]", output, re.M)
        if marker:
            failed.append((record, f"nested {marker.group(1)}"))
    if failed:
        details = ", ".join(f"{row['name']}: {reason}" for row, reason in failed)
        return False, len(records) - len(failed), details
    return True, len(records), ""


def expected_count(suite: str, expected_from: Path | None, explicit: int | None):
    if explicit is not None:
        return explicit
    if expected_from is not None:
        path = expected_from / suite / "summary.json"
        if path.is_file():
            return json.loads(path.read_text()).get("count")
    return None


def toolchain_environment(prefix: str | None) -> dict[str, str]:
    """Load the build's toolchain for suites that compile dependency tests."""
    env = dict(os.environ)
    if not prefix:
        return env
    repro = Path(__file__).resolve().parents[1]
    env.update(GPR_ENV_PREFIX=prefix, GPR_REPRO_ROOT=str(repro))
    output = subprocess.check_output(
        ["bash", "-c", 'set -euo pipefail; source "$1"; env -0',
         "variant-test", str(repro / "scripts/native_environment.sh")], env=env)
    return dict(os.fsdecode(entry).split("=", 1)
                for entry in output.split(b"\0") if entry)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", required=True)
    parser.add_argument("--suites", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--model-dir", type=Path)
    parser.add_argument("--expected-from", type=Path)
    parser.add_argument("--expected", type=int)
    parser.add_argument("--allow-count-change", action="store_true")
    args = parser.parse_args()
    suite = yaml.safe_load(args.suites.read_text())["suites"][args.suite]
    build = json.loads(args.build.read_text())
    build_dir, worktree = Path(build["build_dir"]), Path(build["worktree"])
    args.out_dir.mkdir(parents=True, exist_ok=True)
    attempts = args.out_dir / "attempts"
    attempts.mkdir(exist_ok=True)
    attempt = Path(tempfile.mkdtemp(prefix=f"{args.suite}-", dir=attempts))
    log = attempt / f"{args.suite}.log"
    summary = {"suite": args.suite, "revision": build["revision"], "build_dir": str(build_dir),
               "log": str(log), "kind": suite["kind"], "ranks": suite.get("ranks", 1), "passed": False}

    def finish(passed: bool, reason: str, count=None, code=1, exit_code=None):
        summary.update(passed=passed, reason=reason, count=count, exit=exit_code)
        text = json.dumps(summary, indent=2) + "\n"
        # result.json always stays (the rule's output is removed when the job
        # fails); summary.json, the rule's output, exists only for a pass.
        (attempt / "result.json").write_text(text)
        (args.out_dir / "result.json").write_text(text)
        if log.exists():
            shutil.copyfile(log, args.out_dir / f"{args.suite}.log")
        if passed:
            (args.out_dir / "summary.json").write_text(text)
        print(json.dumps(summary))
        return code

    env = toolchain_environment(build.get("environment"))
    env.update({
        "GPR_ENGINE_LIBRARY": str(build_dir / "libgpr_engine.so"),
        "GPR_FAKE_ENGINE_LIBRARY": str(build_dir / "tests/libfake_engine.so"),
        "OPAL_PREFIX": build.get("environment", ""),
        "GPR_PARITY_ENGINE": str(build_dir / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"),
    })
    if build.get("fixture"):
        env["GPR_TEST_RGSADDLE_LIBRARY"] = str(build_dir / build["fixture"])
    if suite.get("needs_model_dir"):
        if args.model_dir is None or not args.model_dir.is_dir() or not any(args.model_dir.iterdir()):
            return finish(False, f"model directory {args.model_dir} is missing or empty; the suite would skip")
        env["GPR_PARITY_MODEL_DIR"] = str(args.model_dir)
    for key, value in (suite.get("env") or {}).items():
        env[key] = value.replace("{build}", str(build_dir))
    if "command" in suite:
        command = [c.replace("{prefix}", build.get("environment", "")).replace("{build}", str(build_dir))
                   for c in suite["command"]]
    else:
        command = [str(build_dir / suite["binary"])]
        if suite.get("ranks", 1) > 1:
            command = ["mpirun", "--oversubscribe", "-np", str(suite["ranks"])] + command
    started = time.monotonic()
    try:
        with log.open("w") as stream:
            done = subprocess.run(command, cwd=worktree, env=env, stdout=stream, stderr=subprocess.STDOUT,
                                  timeout=suite.get("timeout", 3600))
        code = done.returncode
    except subprocess.TimeoutExpired:
        return finish(False, f"timed out after {suite.get('timeout', 3600)} s")
    summary["seconds"] = round(time.monotonic() - started, 1)
    summary["command"] = command
    if suite["kind"] == "meson":
        test_log = build_dir / "meson-logs/testlog.json"
        passed, count, reason = judge_meson(test_log, code)
        if test_log.is_file():
            shutil.copyfile(test_log, attempt / "testlog.json")
            shutil.copyfile(test_log, args.out_dir / "testlog.json")
    else:
        passed, count, reason = judge(suite["kind"], log.read_text(errors="replace"), code,
                                      suite.get("expect"), suite.get("allow_skips", False))
    if not passed:
        return finish(False, reason, count, exit_code=code)
    want = expected_count(args.suite, args.expected_from, args.expected)
    summary["expected_count"] = want
    if want is not None and count is not None and count < want and not args.allow_count_change:
        return finish(False, f"ran {count} tests, fewer than the expected {want}", count, exit_code=code)
    return finish(True, "", count, 0, code)


if __name__ == "__main__":
    sys.exit(main())
