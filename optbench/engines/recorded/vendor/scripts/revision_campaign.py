#!/usr/bin/env python3
"""Revision-parametric periodic campaigns.

One profile serves every GPRidge revision: the revision, the OptBench revision
and the campaign name are values, and every path the campaign creates derives
from them under one scratch root. This module holds the parts the workflow
rules share and the tests exercise without a compiled program:

  plan        the effective values and every derived path
  build       the drivers of one revision in the configuration of its pixi task
  validate    the validation suites, their manifest and its status
  overlay     an OptBench source tree pinned at the GPRidge revision
  bisect      the first bad revision between a good and a bad ref
  contained   whether a path stays inside the configured roots

usage: revision_campaign.py {paths,build,validate,overlay,table,bisect} ...
"""

from __future__ import annotations

import argparse
import configparser
import copy
import csv
import gzip
import hashlib
import io
import json
import os
import re
import shlex
import subprocess
import sys
import tarfile
import tempfile
import time
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

FULL_SHA = re.compile(r"[0-9a-f]{40}")
SLUG = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
DATED_ROOT = re.compile(r"(^|/)\d{4}-\d{2}/[A-Za-z0-9][A-Za-z0-9._-]*/?$")
SHORT = 9
QUALITIES = ("release", "diagnostic")
# Command-line values (snakemake --config key=value) that replace profile values.
OVERRIDES = {
    "gpridge_revision": ("revision", "gpridge"),
    "gpridge_source": ("revision", "gpridge_source"),
    "optbench_revision": ("revision", "optbench"),
    "optbench_source": ("revision", "optbench_source"),
    "campaign": ("revision", "campaign"),
    "scratch": ("roots", "scratch"),
    "bisect_name": ("bisect", "name"),
    "bisect_good": ("bisect", "good"),
    "bisect_bad": ("bisect", "bad"),
    "bisect_start": ("bisect", "start"),
    "bisect_max_calls": ("bisect", "max_calls"),
    "bisect_round_cap": ("bisect", "round_cap"),
    "environment": ("runtime", "environment"),
    "certificate": ("search", "force_stop_certificate"),
    "build_jobs": ("build", "jobs"),
    "build_mem_mb": ("build", "mem_mb"),
    "quality": ("validation", "quality"),
    # suite:reason[;suite:reason], the suites this campaign does not run.
    "exclude": ("validation", "excluded"),
}


class PlanError(ValueError):
    pass


def expand(value) -> Path:
    """A resolved path with the home directory and variables expanded."""
    return Path(os.path.realpath(os.path.expandvars(os.path.expanduser(str(value)))))


def digest(path) -> str:
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


# --- the plan: effective values and derived paths ---------------------------------


def is_parametric(settings: dict) -> bool:
    return "revision" in settings


def exclusions(text) -> dict:
    """`suite:reason[;suite:reason]` from the command line as the excluded table."""
    if isinstance(text, dict):
        return {str(suite): str(reason) for suite, reason in text.items()}
    excluded = {}
    for item in str(text).split(";"):
        if not item.strip():
            continue
        suite, separator, reason = item.partition(":")
        if not separator or not suite.strip() or not reason.strip():
            raise PlanError(f"an excluded suite is written suite:reason, not {item!r}")
        excluded[suite.strip()] = reason.strip()
    return excluded


def effective(settings: dict, overrides: dict | None = None) -> dict:
    """The profile with the command-line values applied."""
    merged = copy.deepcopy(settings)
    for key, (table, field) in OVERRIDES.items():
        if overrides and overrides.get(key) not in (None, ""):
            value = overrides[key]
            merged.setdefault(table, {})[field] = exclusions(value) if key == "exclude" else value
    return merged


def certificate_setting(value) -> str:
    """The vibrational-index certificate of a force-converged band: on or off.

    Every search states the setting on its command line, so a change of the
    driver default cannot change what a campaign measures.
    """
    if isinstance(value, bool):
        return "on" if value else "off"
    text = str(value).strip().lower()
    if text not in ("on", "off"):
        raise PlanError("search.force_stop_certificate must be on or off")
    return text


def revision_id(value, what: str) -> str:
    text = str(value)
    if not FULL_SHA.fullmatch(text):
        raise PlanError(f"{what} must be a full 40-hex commit id, not {text!r}")
    return text


def validation_plan(settings: dict) -> dict:
    """Which suites the campaign runs and the label that follows from them.

    The label is a property of the configuration: `full` when every required
    suite runs, `partial-<run>of<required>` when the profile excludes suites.
    A release-quality campaign cannot exclude a suite.
    """
    section = settings.get("validation") or {}
    required = [str(name) for name in section.get("required") or []]
    if not required:
        raise PlanError("validation.required must name at least one suite")
    if len(set(required)) != len(required):
        raise PlanError("validation.required repeats a suite")
    excluded = {str(k): str(v) for k, v in (section.get("excluded") or {}).items()}
    unknown = sorted(set(excluded) - set(required))
    if unknown:
        raise PlanError("validation.excluded names suites that are not required: "
                        + ", ".join(unknown))
    if any(not reason.strip() for reason in excluded.values()):
        raise PlanError("every excluded suite needs its reason")
    quality = str(section.get("quality", "release"))
    if quality not in QUALITIES:
        raise PlanError("validation.quality must be release or diagnostic")
    run = [name for name in required if name not in excluded]
    if not run:
        raise PlanError("every required suite is excluded")
    if quality == "release" and excluded:
        raise PlanError("a release-quality campaign runs every required suite; "
                        "excluded: " + ", ".join(sorted(excluded)))
    label = "full" if not excluded else f"partial-{len(run)}of{len(required)}"
    return {"required": required, "excluded": excluded, "run": run,
            "quality": quality, "label": label}


def table_name(label: str) -> str:
    """The record table; anything short of the full green set is named for it."""
    return "pt_cells.csv" if label == "full" else f"pt_cells.{label}.csv"


def revision_paths(scratch: Path, revision: str, label: str = "full") -> dict:
    """What one GPRidge revision owns under the scratch root.

    The manifest of the full suite set is gpr-<sha9>; a manifest of fewer
    suites carries its label in its name, so the two never share a directory.
    """
    short = revision[:SHORT]
    record = scratch / "revisions" / short
    build = scratch / "build" / short / "build-native"
    manifest = f"gpr-{short}" if label == "full" else f"gpr-{short}-{label}"
    return {
        "revision": revision, "short": short, "record": str(record),
        "source_record": str(record / "source.json"),
        "build_record": str(record / "build.json"),
        "build_log": str(record / "build.log"),
        # scripts/variant_source.py names the worktree after the commit.
        "worktree_root": str(scratch / "src"),
        "worktree": str(scratch / "src" / f"src-{short}"),
        "build": str(build), "gprn": str(build / "gprn"), "gprd": str(build / "gprd"),
        "validation": str(scratch / "validation" / manifest),
        "validation_log": str(scratch / "validation" / f"{manifest}.log"),
    }


def plan(settings: dict, overrides: dict | None = None, repro=None) -> dict:
    """Every value and path of a revision campaign."""
    if not is_parametric(settings):
        raise PlanError("the profile has no [revision] table")
    merged = effective(settings, overrides)
    revision = merged["revision"]
    gpridge = revision_id(revision.get("gpridge"), "revision.gpridge")
    optbench = revision_id(revision.get("optbench"), "revision.optbench")
    for field in ("gpridge_source", "optbench_source"):
        if not revision.get(field):
            raise PlanError(f"revision.{field} names where the commit is fetched from")
    validation = validation_plan(merged)
    template = str(revision.get("campaign", "optbench-pt-{gpridge9}"))
    campaign = template.format(
        gpridge9=gpridge[:SHORT], optbench9=optbench[:SHORT], label=validation["label"])
    if validation["label"] != "full" and "{label}" not in template:
        # A campaign on fewer suites never shares a directory with a full one.
        campaign += "-" + validation["label"]
    if not SLUG.fullmatch(campaign):
        raise PlanError(f"campaign name {campaign!r} must match [A-Za-z0-9._-]")
    scratch = expand((merged.get("roots") or {}).get("scratch", ""))
    if not (merged.get("roots") or {}).get("scratch"):
        raise PlanError("roots.scratch names the one root the campaign writes under")
    runtime = merged.get("runtime") or {}
    for field in ("environment", "uv", "pixi"):
        if not runtime.get(field):
            raise PlanError(f"runtime.{field} is required")
    campaign_dir = scratch / "campaigns" / campaign
    roots = [scratch]
    record_setting = (merged.get("record") or {}).get("directory")
    if record_setting:
        if repro is None:
            raise PlanError("record.directory is relative to the repository checkout")
        relative = Path(str(record_setting).format(
            gpridge9=gpridge[:SHORT], optbench9=optbench[:SHORT],
            campaign=campaign, label=validation["label"]))
        if relative.is_absolute() or ".." in relative.parts:
            raise PlanError("record.directory must stay inside the repository")
        record_dir = Path(repro) / relative
        roots.append(record_dir)
    else:
        record_dir = campaign_dir / "record"
    build = merged.get("build") or {}
    result = {
        "scratch": str(scratch), "roots": [str(root) for root in roots],
        "gpridge_revision": gpridge, "gpridge_source": str(revision["gpridge_source"]),
        "optbench_revision": optbench, "optbench_source": str(revision["optbench_source"]),
        "campaign": campaign, "campaign_dir": str(campaign_dir),
        "stores": {"gpridge": str(scratch / "git" / "gpridge.git"),
                   "optbench": str(scratch / "git" / "optbench.git")},
        "cargo_home": str(scratch / "cargo-home"),
        "environment": str(expand(runtime["environment"])),
        "uv": str(expand(runtime["uv"])), "pixi": str(expand(runtime["pixi"])),
        "certificate": certificate_setting(
            (merged.get("search") or {}).get("force_stop_certificate", "off")),
        "build_feature": str(build.get("feature", "scalapack")),
        "build_task": str(build.get("task", "build-scalapack-real")),
        "build_jobs": int(build.get("jobs", 8)),
        "build_mem_mb": int(build.get("mem_mb", 16000)),
        "base_path": str(build.get("base_path", "/usr/local/sbin:/usr/local/bin:/usr/bin:/bin")),
        # The cells of the campaign, one directory per cell.
        "results": str(campaign_dir / "cells"),
        "overlay": str(campaign_dir / "optbench"),
        "overlay_archive": str(campaign_dir / "optbench-overlay.tar.gz"),
        "overlay_record": str(campaign_dir / "optbench-overlay.json"),
        "campaign_record": str(campaign_dir / "campaign.json"),
        "validation_plan": validation,
        "record_dir": str(record_dir),
        "table": str(record_dir / table_name(validation["label"])),
        **revision_paths(scratch, gpridge, validation["label"]),
    }
    result["validation_status"] = str(Path(result["validation"]) / "validation-status.json")
    result["bisect"] = bisect_plan(merged, scratch, optbench)
    return result


def bisect_plan(merged: dict, scratch: Path, optbench: str) -> dict | None:
    section = merged.get("bisect")
    if not section:
        return None
    name = str(section.get("name", "")) or "bisect"
    if not SLUG.fullmatch(name):
        raise PlanError(f"bisect.name {name!r} must match [A-Za-z0-9._-]")
    for field in ("problem", "template", "start"):
        if not section.get(field):
            raise PlanError(f"bisect.{field} is required")
    directory = scratch / "bisect" / name
    return {
        "name": name, "directory": str(directory),
        "good": str(section.get("good", "")), "bad": str(section.get("bad", "")),
        "problem": str(section["problem"]), "template": str(section["template"]),
        "start": str(section["start"]),
        "max_calls": int(section.get("max_calls", 200)),
        "round_cap": int(section.get("round_cap", 400)),
        "timeout": int(section.get("timeout", 1800)),
        "verify_endpoints": bool(section.get("verify_endpoints", True)),
        "overlay": str(directory / "optbench"),
        "overlay_archive": str(directory / "optbench-overlay.tar.gz"),
        "overlay_record": str(directory / "optbench-overlay.json"),
        "runs": str(directory / "runs"),
        "table": str(directory / "table.tsv"),
        "first_bad": str(directory / "first-bad.json"),
    }


def classic_settings(settings: dict, overrides: dict | None = None, repro=None) -> tuple[dict, dict]:
    """The profile in the shape the campaign rules read, every path derived."""
    merged = effective(settings, overrides)
    derived = plan(settings, overrides, repro)
    shaped = copy.deepcopy(merged)
    shaped["paths"] = {"optbench": derived["overlay"], "results": derived["results"]}
    shaped["runtime"] = {**(merged.get("runtime") or {}),
                         "gprn": derived["gprn"], "gprd": derived["gprd"],
                         "validation": derived["validation"],
                         "optbench_revision": derived["optbench_revision"]}
    shaped.pop("record", None)
    return shaped, derived


# --- path containment ---------------------------------------------------------------


def static_prefix(pattern: str) -> str:
    """The part of a rule path that does not depend on a wildcard."""
    return str(pattern).split("{", 1)[0]


def contained(path, roots) -> bool:
    """Whether a path resolves inside one of the roots."""
    target = Path(os.path.realpath(expand(path)))
    for root in roots:
        base = Path(os.path.realpath(expand(root)))
        if target == base or base in target.parents:
            return True
    return False


def outside(patterns, roots, relative_to=None) -> list[str]:
    """Rule paths that resolve outside every configured root."""
    escaped = []
    for pattern in patterns:
        prefix = static_prefix(str(pattern))
        candidate = Path(os.path.expandvars(os.path.expanduser(prefix)))
        if not candidate.is_absolute():
            if relative_to is None:
                escaped.append(str(pattern))
                continue
            candidate = Path(relative_to) / candidate
        # A wildcard that follows a partial name still lies under its directory.
        if not prefix.endswith("/") and "{" in str(pattern):
            candidate = candidate.parent
        if not contained(candidate, roots):
            escaped.append(str(pattern))
    return escaped


# --- the build configuration of a revision ------------------------------------------


def build_options(manifest_text: str, feature: str, task: str, read_script=None) -> list[str]:
    """The meson options of a pixi build task, in the order the task states them.

    A task either carries its meson invocation or runs a script of the source
    tree (`bash scripts/NAME.sh`); read_script(path) returns that script.
    """
    data = tomllib.loads(manifest_text)
    try:
        entry = data["feature"][feature]["tasks"][task]
    except KeyError as error:
        raise PlanError(f"pixi.toml has no task {task} in feature {feature}") from error
    command = entry["cmd"] if isinstance(entry, dict) else entry
    if "meson setup" not in command:
        script = re.search(r"bash\s+(scripts/[\w.\-]+\.sh)", command)
        if not script or read_script is None:
            raise PlanError(f"task {task} names no meson setup and no script")
        command = read_script(script.group(1))
    start = command.rfind('"${MESON_SETUP[@]}"')
    if start < 0:
        start = command.find("meson setup")
    end = command.find("ninja -C", start)
    options = re.findall(r"-D[A-Za-z0-9_:\-]+=[^\s\\']+", command[start:end if end > 0 else None])
    if not options:
        raise PlanError(f"task {task} states no meson options")
    return options


def wrap_directory(source: Path, name: str) -> str:
    """The subproject directory a wrap file names."""
    parser = configparser.ConfigParser(interpolation=None)
    parser.read(Path(source) / "subprojects" / f"{name}.wrap", encoding="utf-8")
    for section in parser.sections():
        if section.startswith("wrap-"):
            return parser[section].get("directory", name)
    return name


def check_subprojects(source: Path, tracked) -> list[dict]:
    """The subprojects a build populated, each verified against its wrap.

    scripts/source_wraps.py verifies them: a git checkout sits at the wrap's
    revision with the wrap's patches, an archive carries the wrap's hash and
    its members unchanged. A populated subproject that differs from its wrap
    is an error, because the build would not be the build of this revision.
    A wrap that module does not read (an archive with a build-system patch)
    is listed as unverified. tracked names the wrap files of the commit, so a
    redirect that meson wrote for a nested subproject is not taken for a pin.
    """
    from source_wraps import WrapError, ensure, read_wrap

    source = Path(source)
    records = []
    for name in sorted(Path(path).stem for path in tracked if str(path).endswith(".wrap")):
        try:
            wrap = read_wrap(source, name)
        except WrapError as error:
            if (source / "subprojects" / wrap_directory(source, name)).is_dir():
                records.append({"name": name, "verified": False, "reason": str(error)})
            continue
        if not (source / "subprojects" / wrap["directory"]).is_dir():
            continue
        try:
            records.extend({**record, "verified": True}
                           for record in ensure(source, [name], populate_missing=False))
        except WrapError as error:
            raise PlanError(str(error)) from error
    return records


def clean_environment(base_path: str, extra: dict | None = None) -> dict:
    """The environment a build or validation starts from: nothing inherited
    that could change what is compiled."""
    env = {"HOME": os.environ.get("HOME", ""), "PATH": base_path,
           "LANG": os.environ.get("LANG", "C.UTF-8")}
    for name in ("USER", "LOGNAME", "TMPDIR", "SLURM_JOB_ID", "SLURM_CPUS_PER_TASK",
                 "SSH_AUTH_SOCK", "GIT_SSH_COMMAND", "GPR_REPRO_REVISION"):
        if os.environ.get(name):
            env[name] = os.environ[name]
    env.update(extra or {})
    return env


def run_logged(command: list[str], env: dict, cwd, log: Path) -> int:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as stream:
        stream.write("$ " + " ".join(shlex.quote(part) for part in command) + "\n")
        stream.flush()
        return subprocess.run(command, cwd=cwd, env=env, stdout=stream,
                              stderr=subprocess.STDOUT).returncode


def build(args) -> int:
    """Configure and build gprd and gprn of one revision; write the build record."""
    source = json.loads(args.source.read_text())
    worktree = Path(source["worktree"])
    manifest = (worktree / "pixi.toml").read_text(encoding="utf-8")
    options = build_options(manifest, args.feature, args.task,
                            lambda name: (worktree / name).read_text(encoding="utf-8"))
    build_dir = args.build_dir.resolve()
    build_dir.parent.mkdir(parents=True, exist_ok=True)
    options_file = build_dir.parent / "meson-options.txt"
    options_file.write_text("\n".join(options) + "\n")
    script = args.repro / "scripts/revision_build.sh"
    command = ["bash", str(script), str(worktree), str(build_dir), str(args.prefix),
               str(args.pixi), str(args.cargo_home), str(options_file), str(args.jobs)]
    started = time.time()
    code = run_logged(command, clean_environment(args.base_path), worktree, args.log)
    if code != 0:
        print(f"revision build failed (exit {code}); log: {args.log}", file=sys.stderr)
        return code
    tracked = subprocess.run(
        ["git", "-C", str(worktree), "ls-files", "subprojects"], capture_output=True,
        text=True, check=True).stdout.split()
    try:
        subprojects = check_subprojects(worktree, tracked)
    except PlanError as error:
        print(f"revision build: {error}", file=sys.stderr)
        return 1
    from revision_compare import fingerprint, shared_library

    programs = {name: build_dir / name for name in ("gprn", "gprd")}
    library = shared_library(build_dir)
    missing = [name for name, path in programs.items() if not path.is_file()]
    if library is None:
        missing.append("shared library")
    if missing:
        print("revision build produced no " + ", ".join(missing), file=sys.stderr)
        return 1
    packages = sorted(p.name for p in (args.prefix / "conda-meta").glob("*.json"))
    # The environment belongs to a pixi project; its lock is compared with the
    # lock of the built revision, so a build in a foreign environment shows.
    locks = {"revision": worktree / "pixi.lock",
             "environment": args.prefix.resolve().parents[2] / "pixi.lock"}
    lock_hashes = {name: digest(path) if path.is_file() else None
                   for name, path in locks.items()}
    record = {
        "schema": "gpridge-repro.revision-build/v1",
        "revision": source["revision"], "tree": source.get("tree"),
        "worktree": str(worktree), "build_dir": str(build_dir),
        "task": {"feature": args.feature, "name": args.task, "meson_options": options},
        "environment": str(args.prefix),
        "environment_packages_sha256": hashlib.sha256("\n".join(packages).encode()).hexdigest(),
        "pixi_lock_sha256": lock_hashes,
        "environment_lock_matches_revision": (
            lock_hashes["revision"] is not None
            and lock_hashes["revision"] == lock_hashes["environment"]),
        "programs": {name: {"path": str(path), "sha256": digest(path)}
                     for name, path in programs.items()},
        "library_sha256": digest(library),
        # What decides whether a count of this build compares with another.
        "fingerprint": fingerprint(build_dir, args.prefix),
        "subprojects": subprojects,
        "build_script_sha256": digest(script),
        "log": str(args.log), "jobs": args.jobs,
        "seconds": round(time.time() - started, 1),
        "built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    options_json = build_dir / "meson-info/intro-buildoptions.json"
    if options_json.is_file():
        record["build_options_sha256"] = digest(options_json)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"build_dir": str(build_dir), "seconds": record["seconds"]}))
    return 0


# --- validation status ---------------------------------------------------------------


def suite_name(test: str) -> str:
    """A meson test name without its project prefix."""
    return str(test).rsplit(":", 1)[-1].strip()


def validation_status(manifest: Path, expected: dict, revision: str) -> dict:
    """What the validation manifest proves, as data.

    Reads the validator's own files: the suites it selected, the result of
    each test it ran, its exit status and the revision it recorded. The status
    is `full` when every required suite ran and passed, `partial` when the
    configured subset ran and passed, and `failed` otherwise.
    """
    manifest = Path(manifest)
    problems = []

    def load(name):
        path = manifest / name
        if not path.is_file():
            problems.append(f"{name} is missing")
            return None
        return path.read_text()

    result = json.loads(load("result.json") or "{}")
    provenance = json.loads(load("provenance.json") or "{}")
    selected = [suite_name(line) for line in (load("selected-tests.txt") or "").splitlines()
                if line.strip()]
    ran = []
    for line in (load("testlog.json") or "").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        ran.append({"suite": suite_name(row.get("name", "")),
                    "result": str(row.get("result")),
                    "duration": row.get("duration")})
    ran.sort(key=lambda row: row["suite"])
    names = [row["suite"] for row in ran]
    failed = sorted(row["suite"] for row in ran if row["result"] != "OK")
    if result.get("exit_code") != 0:
        problems.append(f"the validator exited with {result.get('exit_code')}")
    if failed:
        problems.append("suites did not pass: " + ", ".join(failed))
    if sorted(names) != sorted(expected["run"]):
        problems.append("suites run (%s) differ from the configured ones (%s)"
                        % (", ".join(sorted(names)) or "none",
                           ", ".join(sorted(expected["run"]))))
    if sorted(selected) != sorted(names):
        problems.append("the selected suites differ from the suites with a result")
    recorded = provenance.get("source_revision")
    checkout = provenance.get("source_checkout_revision")
    if recorded != revision:
        problems.append(f"the manifest records revision {recorded}, not {revision}")
    if checkout not in (None, revision):
        problems.append(f"the validated checkout is at {checkout}, not {revision}")
    missing = sorted(set(expected["required"]) - set(names))
    if problems:
        status, label = "failed", "failed"
    elif missing:
        status, label = "partial", f"partial-{len(names)}of{len(expected['required'])}"
    else:
        status, label = "full", "full"
    if not problems and label != expected["label"]:
        problems.append(f"label {label} differs from the configured {expected['label']}")
        status, label = "failed", "failed"
    programs = {}
    for line in (load("programs.sha256") or "").splitlines():
        if line.strip():
            checksum, name = line.split(maxsplit=1)
            programs[Path(name).name] = checksum
    return {
        "schema": "gpridge-repro.validation-status/v1",
        "source_revision": recorded, "source_checkout_revision": checkout,
        "required": list(expected["required"]), "excluded": dict(expected["excluded"]),
        "ran": ran, "not_run": missing, "failed": failed,
        "status": status, "label": label, "quality": expected["quality"],
        "release_quality": status == "full" and expected["quality"] == "release",
        "exit_code": result.get("exit_code"), "problems": problems,
        "programs_sha256": programs, "manifest": str(manifest),
    }


def with_build_facts(status: dict, build: dict) -> dict:
    """The status with the facts of the build that decide a comparison."""
    return {**status, "build_fingerprint": build.get("fingerprint"),
            "build_subprojects": build.get("subprojects"),
            "meson_options": (build.get("task") or {}).get("meson_options")}


def validate(args) -> int:
    """Run the validation suites of a build and write the manifest status."""
    settings = tomllib.loads(args.profile.read_text())
    expected = validation_plan(effective(settings, dict(args.config or [])))
    record = json.loads(args.build.read_text())
    manifest = args.manifest_dir.resolve()
    manifest.mkdir(parents=True, exist_ok=True)
    env = clean_environment(args.base_path, {
        "GPR_REPRO_ROOT": str(args.repro), "GPR_SOURCE_ROOT": record["worktree"],
        "GPR_ENV_PREFIX": str(args.prefix), "GPR_BUILD_DIR": record["build_dir"],
        "GPR_VALIDATION_ID": record["revision"][:SHORT],
        "GPR_VALIDATION_DIR": str(manifest),
        "GPR_SOURCE_REVISION": record["revision"],
        "GPR_REVISION_CARGO_HOME": str(args.cargo_home),
        "SLURM_CPUS_PER_TASK": str(args.jobs),
    })
    command = ["bash", str(args.repro / "scripts/validate_native_terra.sbatch"), *expected["run"]]
    code = run_logged(command, env, record["worktree"], args.log)
    status = with_build_facts(validation_status(manifest, expected, record["revision"]), record)
    if code != 0 and status["status"] != "failed":
        status["problems"].append(f"the validator exited with {code}")
        status.update(status="failed", label="failed", release_quality=False)
    text = json.dumps(status, indent=2) + "\n"
    if status["status"] == "failed":
        # The rule's outputs go with a failed job; this record stays.
        (manifest / "validation-status.failed.json").write_text(text)
        print("validation failed: " + "; ".join(status["problems"]), file=sys.stderr)
        return 1
    (manifest / "validation-status.json").write_text(text)
    print(json.dumps({"status": status["status"], "label": status["label"]}))
    return 0


# --- the OptBench overlay ------------------------------------------------------------

COMMIT_LINE = re.compile(r'^(\s*commit\s*=\s*)"([0-9a-f]{40})"(\s*(?:#.*)?)$')
TABLE_LINE = re.compile(r"^\s*\[")


def pin_template(text: str, revision: str, code: str = "gpridge"):
    """A template with its top-level commit replaced, or None for another code."""
    if tomllib.loads(text).get("code") != code:
        return None
    lines = text.split("\n")
    for index, line in enumerate(lines):
        if TABLE_LINE.match(line):
            break
        found = COMMIT_LINE.match(line)
        if found:
            lines[index] = f'{found.group(1)}"{revision}"{found.group(3)}'
            return "\n".join(lines), found.group(2)
    raise PlanError("a template of the code has no top-level commit")


def pin_registry(text: str, revision: str, code: str = "gpridge"):
    """The code registry with the commit of one code entry replaced."""
    lines = text.split("\n")
    starts = [index for index, line in enumerate(lines) if TABLE_LINE.match(line)]
    blocks = list(zip(starts, starts[1:] + [len(lines)]))
    wanted = re.compile(r'^\s*id\s*=\s*"%s"\s*(?:#.*)?$' % re.escape(code))
    matches = [(begin, end) for begin, end in blocks
               if lines[begin].strip() == "[[code]]"
               and any(wanted.match(line) for line in lines[begin:end])]
    if len(matches) != 1:
        raise PlanError(f"the registry has {len(matches)} entries for {code}, not one")
    begin, end = matches[0]
    hits = [index for index in range(begin, end) if COMMIT_LINE.match(lines[index])]
    if len(hits) != 1:
        raise PlanError(f"the registry entry of {code} has {len(hits)} commit lines, not one")
    found = COMMIT_LINE.match(lines[hits[0]])
    lines[hits[0]] = f'{found.group(1)}"{revision}"{found.group(3)}'
    return "\n".join(lines), found.group(2)


BAND_ENGINE = "gpridge"
BAND_RUNNER = "optbench/gpridge_band.py"
CERTIFICATE_OPTION = "force_stop_certificate"
CERTIFICATE_ANCHOR = '''        "--seed-full-chain", str(options.get("seed_full_chain", False)).lower(),\n'''
CERTIFICATE_ARGUMENT = (
    '''        "--force-stop-certificate", '''
    '''str(options.get("force_stop_certificate", False)).lower(),\n''')


def state_certificate(text: str, certificate: str):
    """A band template whose [gpridge] table states the certificate setting."""
    data = tomllib.loads(text)
    if data.get("engine") != BAND_ENGINE or "gpridge" not in data:
        return None
    value = "true" if certificate == "on" else "false"
    lines = text.split("\n")
    header = next(index for index, line in enumerate(lines) if line.strip() == "[gpridge]")
    end = next((index for index in range(header + 1, len(lines))
                if TABLE_LINE.match(lines[index])), len(lines))
    stated = [index for index in range(header + 1, end)
              if re.match(r"^\s*%s\s*=" % CERTIFICATE_OPTION, lines[index])]
    if stated:
        lines[stated[0]] = f"{CERTIFICATE_OPTION} = {value}"
    else:
        lines.insert(header + 1, f"{CERTIFICATE_OPTION} = {value}")
    return "\n".join(lines)


def pass_certificate(text: str) -> str:
    """The band runner with the certificate setting on every command line.

    The runner of an OptBench revision that already passes the argument is
    left as it is; otherwise the argument joins the fixed part of the command,
    read from the template option with the certificate off when unset.
    """
    if "--force-stop-certificate" in text:
        return text
    if text.count(CERTIFICATE_ANCHOR) != 1:
        raise PlanError(f"{BAND_RUNNER} has no place for the certificate argument")
    return text.replace(CERTIFICATE_ANCHOR, CERTIFICATE_ANCHOR + CERTIFICATE_ARGUMENT)


BAND_FILE = "optbench/gpridge_band_file.py"
BAND_FILE_SOURCE = Path(__file__).resolve().parent / "optbench_band_file.py"
BAND_FILE_EDITS = (
    ("from .failures import classify_failure\n",
     "from .gpridge_band_file import band_layout, driver_arguments\n"),
    ('''        "--output", str(directory / "band.h5"),\n''',
     "        *driver_arguments(binary),\n"),
)
BAND_READER_EDIT = ('''    with h5py.File(path, "r") as handle:\n''',
                    "        handle = band_layout(handle)\n")


def use_band_file(text: str) -> str:
    """The band runner that asks for the band file of the driver and reads both layouts.

    Each edit adds one line below an anchor. The runner of an OptBench revision
    that asks for the whole band itself is left as it is, and one that reads the
    rows under path keeps its reader.
    """
    if "--full-h5" in text:
        return text
    reader = () if '"path/images"' in text else (BAND_READER_EDIT,)
    for anchor, line in BAND_FILE_EDITS + reader:
        if text.count(anchor) != 1:
            raise PlanError(f"{BAND_RUNNER} has no place for the band file below {anchor.strip()}")
        text = text.replace(anchor, anchor + line)
    return text


def write_overlay(base, optbench_revision: str, gpridge_revision: str, output: Path,
                  code: str = "gpridge", registry: str = "codes/registry.toml",
                  certificate: str = "off") -> dict:
    """An OptBench source archive whose registry and templates pin one revision.

    base is the tar stream of the OptBench revision (git archive). The output
    holds the same members with the registry entry and every template of the
    code rewritten, the certificate setting stated in every band template and
    passed by the band runner, the band file of the driver requested and read
    through one added module (optbench_band_file.py), and a
    source-provenance.json that names the OptBench revision and lists each
    rewritten file. The bytes depend only on the two revisions, the certificate
    setting and that module.
    """
    revision_id(optbench_revision, "the OptBench revision")
    revision_id(gpridge_revision, "the GPRidge revision")
    certificate = certificate_setting(certificate)
    rewritten = {}
    added = {}
    members = 0
    stamp = 0
    output.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=base, mode="r:*") as source, output.open("wb") as raw, \
            gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed, \
            tarfile.open(fileobj=packed, mode="w", format=tarfile.PAX_FORMAT,
                         pax_headers={"comment": optbench_revision}) as target:
        for entry in source:
            if entry.name in ("source-provenance.json", BAND_FILE):
                raise PlanError(f"the OptBench revision already carries {entry.name}")
            stamp = max(stamp, int(entry.mtime))
            entry.uid = entry.gid = 0
            entry.uname = entry.gname = ""
            entry.pax_headers = {}
            payload = source.extractfile(entry) if entry.isfile() else None
            name = entry.name
            is_template = name.startswith("templates/") and name.endswith(".toml")
            if payload is not None and name == BAND_RUNNER:
                original = payload.read()
                certified = pass_certificate(original.decode("utf-8"))
                data = use_band_file(certified).encode("utf-8")
                edits = []
                if certified.encode("utf-8") != original:
                    edits.append("passes --force-stop-certificate")
                if data != certified.encode("utf-8"):
                    edits.append(f"asks for and reads the band file with {BAND_FILE}")
                    added[BAND_FILE] = BAND_FILE_SOURCE.read_bytes()
                if edits:
                    rewritten[name] = {"edit": "; ".join(edits),
                                       "base_sha256": hashlib.sha256(original).hexdigest(),
                                       "sha256": hashlib.sha256(data).hexdigest()}
                entry.size = len(data)
                payload = io.BytesIO(data)
            elif payload is not None and (name == registry or is_template):
                original = payload.read()
                text = original.decode("utf-8")
                pinned = (pin_registry(text, gpridge_revision, code) if name == registry
                          else pin_template(text, gpridge_revision, code))
                data = original
                if pinned is not None:
                    text = pinned[0]
                    change = {"from": pinned[1], "to": gpridge_revision}
                    stated = state_certificate(text, certificate) if is_template else None
                    if stated is not None:
                        text = stated
                        change[CERTIFICATE_OPTION] = certificate
                    data = text.encode("utf-8")
                    rewritten[name] = {**change,
                                       "base_sha256": hashlib.sha256(original).hexdigest(),
                                       "sha256": hashlib.sha256(data).hexdigest()}
                entry.size = len(data)
                payload = io.BytesIO(data)
            target.addfile(entry, payload)
            members += 1
        if registry not in rewritten:
            raise PlanError(f"the OptBench revision has no {registry}")
        if not any(name.startswith("templates/") for name in rewritten):
            raise PlanError(f"the OptBench revision has no template of {code}")
        for name, data in added.items():
            rewritten[name] = {"edit": "added", "sha256": hashlib.sha256(data).hexdigest()}
        provenance = {
            "source_revision": optbench_revision,
            "overlay": {"schema": "gpridge-repro.optbench-overlay/v1", "code": code,
                        "commit": gpridge_revision, CERTIFICATE_OPTION: certificate,
                        "rewritten": rewritten},
        }
        added["source-provenance.json"] = (
            json.dumps(provenance, indent=2, sort_keys=True) + "\n").encode()
        for name, data in added.items():
            entry = tarfile.TarInfo(name)
            entry.size = len(data)
            entry.mtime = stamp
            entry.mode = 0o644
            target.addfile(entry, io.BytesIO(data))
            members += 1
    return {"schema": "gpridge-repro.optbench-overlay/v1",
            "optbench_revision": optbench_revision, "gpridge_revision": gpridge_revision,
            "code": code, CERTIFICATE_OPTION: certificate,
            "rewritten": rewritten, "members": members,
            "archive": str(output), "archive_sha256": digest(output)}


def ensure_commit(store: Path, source: str, revision: str) -> None:
    """Make an exact commit available in a bare object store of this campaign."""
    from variant_source import SourceError, obtain

    if not (store / "HEAD").is_file():
        store.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "init", "-q", "--bare", str(store)], check=True)
    remote = str(expand(source)) if Path(os.path.expanduser(source)).exists() else source
    try:
        obtain(store, revision, "revision", None, remote)
    except SourceError as error:
        raise PlanError(str(error)) from error


def overlay(args) -> int:
    """Fetch the OptBench revision, write the pinned archive and stage its tree."""
    from optbench_source import verify_source
    from stage_native_source import stage

    ensure_commit(args.store, args.source, args.optbench_revision)
    with tempfile.TemporaryFile() as base:
        subprocess.run(["git", "-C", str(args.store), "archive", "--format=tar",
                        args.optbench_revision], stdout=base, check=True)
        base.seek(0)
        record = write_overlay(base, args.optbench_revision, args.gpridge_revision, args.archive,
                               certificate=args.certificate)
    record["staged_files"] = stage(args.archive, args.root)
    record["identity"] = verify_source(args.root, args.optbench_revision, args.archive,
                                       record["archive_sha256"])
    record["root"] = str(args.root.resolve())
    for name in record["rewritten"]:
        found = digest(args.root / name)
        if found != record["rewritten"][name]["sha256"]:
            raise PlanError(f"staged {name} differs from the overlay")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"root": record["root"], "rewritten": len(record["rewritten"]),
                      "archive_sha256": record["archive_sha256"]}))
    return 0


# --- the record table ----------------------------------------------------------------


def label_table(table: Path, cells: dict, record: Path, status: dict, certificate: str,
                output: Path) -> int:
    """The start table with the certificate and the validation label on every row.

    certificate is the setting each command line states and certificate_calls
    the oracle calls the search spent on it. A start whose command line does
    not state the configured setting, or that spent certificate calls with the
    certificate off, stops the record.
    """
    from revision_compare import certificate_calls
    from revision_compare import certificate_setting as stated_certificate

    with table.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise PlanError(f"{table} has no rows")
    fields = list(rows[0]) + ["certificate", "certificate_calls", "validation"]
    problems = []
    for row in rows:
        start = record / "campaign" / cells[(row["set"], row["method"])] / "starts" / row["start"]
        stated = stated_certificate(json.loads((start / "command.json").read_text())["argv"])
        log = start / "search.log"
        calls = certificate_calls(log.read_text(errors="replace")) if log.is_file() else None
        if stated != certificate:
            problems.append(f"{start.parent.parent.name} {row['start']}: the command line "
                            f"states certificate {stated}, the campaign sets {certificate}")
        if certificate == "off" and calls:
            problems.append(f"{start.parent.parent.name} {row['start']}: {calls} certificate "
                            "calls with the certificate off")
        row.update(certificate=stated, certificate_calls="" if calls is None else calls,
                   validation=status["label"])
    if problems:
        raise PlanError("the certificate setting does not hold:\n  " + "\n  ".join(problems))
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def load_cells(script: Path) -> dict:
    """(set, method) -> cell directory, as the table program lists them."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("pt_cells_table", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return {(set_name, method): cell for set_name, method, cell in module.CELLS}


def table(args) -> int:
    """Write the record table of a campaign under the name its validation allows."""
    from revision_compare import comparability

    status = json.loads(args.validation.read_text())
    if status.get("status") not in ("full", "partial"):
        raise PlanError("the validation manifest did not pass")
    if args.quality == "release" and status["status"] != "full":
        raise PlanError("a release-quality record needs the full validation manifest green")
    expected = args.record / table_name(status["label"])
    if expected != args.out:
        raise PlanError(f"the table of a {status['label']} campaign is {expected.name}")
    plain = args.record / "pt_cells.csv"
    subprocess.run([sys.executable, str(args.script), str(args.record)], check=True)
    labelled = args.out.with_suffix(".labelled")
    count = label_table(plain, load_cells(args.script), args.record, status,
                        args.certificate, labelled)
    labelled.replace(args.out)
    if plain != args.out:
        plain.unlink()
    (args.record / "validation-status.json").write_text(json.dumps(status, indent=2) + "\n")
    build = args.record / "build.json"
    facts = comparability(
        args.record, json.loads(build.read_text()).get("fingerprint") if build.is_file() else None,
        {"gpridge_revision": status.get("source_revision"), "certificate": args.certificate,
         "validation": status["label"]})
    (args.record / "comparability.json").write_text(
        json.dumps(facts, indent=2, sort_keys=True) + "\n")
    print(f"{count} starts, validation {status['label']}, certificate {args.certificate} "
          f"-> {args.out}")
    return 0


# --- bisection -------------------------------------------------------------------------


def ancestors(parents: dict, tip: str) -> set:
    """A commit and everything it descends from, within the known graph."""
    seen, stack = set(), [tip]
    while stack:
        commit = stack.pop()
        if commit in seen or commit not in parents:
            continue
        seen.add(commit)
        stack.extend(parents[commit])
    return seen


class Bisection:
    """Find the first bad commit of a history with merges.

    parents maps each commit of the range to its parents. The candidates are
    the commits the bad one descends from that no good commit descends from.
    Each step tests the candidate that splits them most evenly; a good verdict
    removes the commit and its ancestors, a bad one keeps only them.
    """

    def __init__(self, parents: dict, good: list, bad: str, order: list | None = None):
        self.parents = parents
        self.good, self.bad = list(good), bad
        self.order = {commit: index for index, commit in enumerate(order or sorted(parents))}
        cleared = set()
        for commit in self.good:
            cleared |= ancestors(parents, commit) | {commit}
        if bad in cleared:
            raise PlanError("the bad commit is an ancestor of a good one")
        if bad not in parents:
            raise PlanError("the bad commit is not in the range")
        self.candidates = ancestors(parents, bad) - cleared
        self.skipped: set = set()
        self.tested: list = []

    def next(self) -> str | None:
        """The commit to test, or None when the search ended."""
        open_set = self.candidates - {self.bad} - self.skipped
        if not open_set:
            return None
        total = len(self.candidates)

        def score(commit):
            below = len(ancestors(self.parents, commit) & self.candidates)
            return (-min(below, total - below), self.order.get(commit, 0), commit)

        return min(open_set, key=score)

    def mark(self, commit: str, verdict: str) -> None:
        if commit not in self.candidates:
            raise PlanError(f"{commit} is not a candidate")
        self.tested.append((commit, verdict))
        if verdict == "good":
            self.candidates -= ancestors(self.parents, commit)
        elif verdict == "bad":
            self.candidates &= ancestors(self.parents, commit)
            self.bad = commit
        elif verdict == "skip":
            self.skipped.add(commit)
        else:
            raise PlanError(f"unknown verdict {verdict}")

    def result(self) -> dict:
        """The first bad commit, or the commits it is among when skips hide it."""
        undecided = sorted(self.candidates & self.skipped, key=lambda c: self.order.get(c, 0))
        return {"first_bad": self.bad if not undecided else None,
                "decided": not undecided,
                "candidates": sorted(self.candidates, key=lambda c: self.order.get(c, 0)),
                "skipped": undecided}


def run_bisection(parents: dict, good: list, bad: str, test, order=None) -> tuple[dict, list]:
    """Drive a bisection with test(commit) -> good, bad or skip."""
    search = Bisection(parents, good, bad, order)
    while (commit := search.next()) is not None:
        search.mark(commit, test(commit))
    return search.result(), search.tested


def verdict_of(result: dict | None, built: bool, max_calls: int) -> str:
    """Good when the start converged within the call budget."""
    if not built or not result:
        return "skip"
    calls = result.get("calls")
    if result.get("converged") == "yes" and calls is not None:
        return "good" if calls <= max_calls else "bad"
    if result.get("converged") == "no":
        return "bad"
    return "skip"


def git_out(store: Path, *argv: str) -> str:
    return subprocess.run(["git", "-C", str(store), *argv], capture_output=True, text=True,
                          check=True).stdout.strip()


def resolve_ref(store: Path, source: str, ref: str) -> str:
    """The commit a ref names at the source, fetched into the store."""
    if not (store / "HEAD").is_file():
        store.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "init", "-q", "--bare", str(store)], check=True)
    remote = str(expand(source)) if Path(os.path.expanduser(source)).exists() else source
    known = subprocess.run(["git", "-C", str(store), "rev-parse", "--verify", "--quiet",
                            f"{ref}^{{commit}}"], capture_output=True, text=True)
    if known.returncode == 0 and FULL_SHA.fullmatch(ref):
        return known.stdout.strip()
    subprocess.run(["git", "-C", str(store), "fetch", "-q", remote, ref], check=True)
    return git_out(store, "rev-parse", "--verify", "FETCH_HEAD^{commit}")


def history(store: Path, good: str, bad: str) -> tuple[dict, list]:
    """Parents of every commit of bad that good does not contain, newest first."""
    lines = git_out(store, "rev-list", "--parents", "--topo-order", bad, f"^{good}").splitlines()
    parents, order = {}, []
    for line in lines:
        commit, *rest = line.split()
        parents[commit] = rest
        order.append(commit)
    return parents, order


def bisect(args) -> int:
    """Bisect between two refs with the workflow's own build and start rules."""
    settings = tomllib.loads(args.profile.read_text())
    overrides = dict(args.config or [])
    derived = plan(settings, overrides, args.repro)
    spec = derived["bisect"]
    if spec is None or not spec["good"] or not spec["bad"]:
        raise PlanError("bisect.good and bisect.bad name the range")
    store = Path(derived["stores"]["gpridge"])
    good = resolve_ref(store, derived["gpridge_source"], spec["good"])
    bad = resolve_ref(store, derived["gpridge_source"], spec["bad"])
    parents, order = history(store, good, bad)
    directory = Path(spec["directory"])
    verdicts = directory / "verdicts"
    verdicts.mkdir(parents=True, exist_ok=True)
    predicate = {"problem": spec["problem"], "template": spec["template"],
                 "start": spec["start"], "max_calls": spec["max_calls"],
                 "round_cap": spec["round_cap"]}
    rows = []

    def test(commit: str) -> str:
        cache = verdicts / f"{commit}.json"
        if cache.is_file():
            row = json.loads(cache.read_text())
            if row.get("predicate") == predicate:
                rows.append(row)
                return row["verdict"]
        target = Path(spec["runs"]) / commit[:SHORT] / spec["start"] / "result.json"
        # The OptBench tree of the starts stays pinned at the bad end, so one
        # tree serves every tested revision.
        command = [*args.runner, "--config", f"profile={args.profile}",
                   *[f"{key}={value}" for key, value in overrides.items()
                     if key != "gpridge_revision"],
                   f"gpridge_revision={commit}", f"bisect_pin={bad}", "--", str(target)]
        log = directory / "logs" / f"{commit[:SHORT]}.log"
        code = run_logged(command, dict(os.environ), args.workdir, log)
        result = json.loads(target.read_text()) if target.is_file() else None
        built = Path(revision_paths(Path(derived["scratch"]), commit)["build_record"]).is_file()
        row = {
            "hash": commit,
            "date": git_out(store, "log", "-1", "--format=%ad", "--date=short", commit),
            "subject": git_out(store, "log", "-1", "--format=%s", commit),
            "build": "ok" if built else "failed", "exit": code,
            "start": spec["start"],
            "converged": (result or {}).get("converged"),
            "calls": (result or {}).get("calls"), "rounds": (result or {}).get("rounds"),
            "verdict": verdict_of(result, built, spec["max_calls"]),
            "predicate": predicate, "log": str(log),
        }
        cache.write_text(json.dumps(row, indent=2) + "\n")
        rows.append(row)
        return row["verdict"]

    endpoints = {}
    if spec["verify_endpoints"]:
        endpoints = {"good": test(good), "bad": test(bad)}
    if endpoints and (endpoints["good"] != "good" or endpoints["bad"] != "bad"):
        outcome = {"first_bad": None, "decided": False, "candidates": [], "skipped": [],
                   "problem": "the endpoints do not behave as named: good is %s, bad is %s"
                              % (endpoints["good"], endpoints["bad"])}
    else:
        outcome, _ = run_bisection(parents, [good], bad, test, order)
    fields = ["hash", "date", "subject", "build", "start", "converged", "calls", "rounds",
              "verdict"]
    table_path = Path(spec["table"])
    with table_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for row in rows:
            writer.writerow(["" if row[name] is None else row[name] for name in fields])
    first = outcome["first_bad"]
    summary = {
        "schema": "gpridge-repro.bisection/v1", "good": good, "bad": bad,
        "good_ref": spec["good"], "bad_ref": spec["bad"], "predicate": predicate,
        "range_commits": len(parents), "tested": len(rows), "endpoints": endpoints,
        **outcome,
        "first_bad_subject": git_out(store, "log", "-1", "--format=%s", first) if first else None,
        "first_bad_date": (git_out(store, "log", "-1", "--format=%ad", "--date=short", first)
                           if first else None),
        "table": str(table_path),
    }
    Path(spec["first_bad"]).write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({"first_bad": first, "decided": outcome["decided"], "tested": len(rows)}))
    # An undecided search is still a result: the table and the reason are written.
    return 0


# --- command line --------------------------------------------------------------------


def pair(text: str) -> tuple[str, str]:
    key, separator, value = text.partition("=")
    if not separator or key not in OVERRIDES:
        raise argparse.ArgumentTypeError(
            f"expected one of {', '.join(sorted(OVERRIDES))} as key=value, not {text!r}")
    return key, value


def paths(args) -> int:
    settings = tomllib.loads(args.profile.read_text())
    derived = plan(settings, dict(args.config or []), args.repro)
    if args.shell:
        for name in ("scratch", "campaign_dir", "environment", "gpridge_revision",
                     "optbench_revision", "campaign"):
            print(f"REVISION_{name.upper()}={shlex.quote(derived[name])}")
    else:
        print(json.dumps(derived, indent=2, sort_keys=True))
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    def profile_arguments(sub):
        sub.add_argument("--profile", type=Path, required=True)
        sub.add_argument("--repro", type=Path, default=Path(__file__).resolve().parents[1])
        sub.add_argument("--config", type=pair, action="append")

    sub = commands.add_parser("paths", help="print the plan of a profile")
    profile_arguments(sub)
    sub.add_argument("--shell", action="store_true")
    sub.set_defaults(run=paths)

    sub = commands.add_parser("build", help="build the drivers of one revision")
    sub.add_argument("--source", type=Path, required=True)
    sub.add_argument("--build-dir", type=Path, required=True)
    sub.add_argument("--prefix", type=Path, required=True)
    sub.add_argument("--pixi", type=Path, required=True)
    sub.add_argument("--cargo-home", type=Path, required=True)
    sub.add_argument("--feature", default="scalapack")
    sub.add_argument("--task", default="build-scalapack-real")
    sub.add_argument("--jobs", type=int, default=8)
    sub.add_argument("--base-path", default="/usr/local/sbin:/usr/local/bin:/usr/bin:/bin")
    sub.add_argument("--repro", type=Path, default=Path(__file__).resolve().parents[1])
    sub.add_argument("--log", type=Path, required=True)
    sub.add_argument("--out", type=Path, required=True)
    sub.set_defaults(run=build)

    sub = commands.add_parser("validate", help="run the suites and write the manifest status")
    profile_arguments(sub)
    sub.add_argument("--build", type=Path, required=True)
    sub.add_argument("--manifest-dir", type=Path, required=True)
    sub.add_argument("--prefix", type=Path, required=True)
    sub.add_argument("--cargo-home", type=Path, required=True)
    sub.add_argument("--jobs", type=int, default=2)
    sub.add_argument("--base-path", default="/usr/local/sbin:/usr/local/bin:/usr/bin:/bin")
    sub.add_argument("--log", type=Path, required=True)
    sub.set_defaults(run=validate)

    sub = commands.add_parser("overlay", help="stage OptBench pinned at a GPRidge revision")
    sub.add_argument("--store", type=Path, required=True)
    sub.add_argument("--source", required=True)
    sub.add_argument("--optbench-revision", required=True)
    sub.add_argument("--gpridge-revision", required=True)
    sub.add_argument("--root", type=Path, required=True)
    sub.add_argument("--archive", type=Path, required=True)
    sub.add_argument("--certificate", choices=("on", "off"), default="off")
    sub.add_argument("--out", type=Path, required=True)
    sub.set_defaults(run=overlay)

    sub = commands.add_parser("table", help="write the labelled record table")
    sub.add_argument("--record", type=Path, required=True)
    sub.add_argument("--validation", type=Path, required=True)
    sub.add_argument("--quality", choices=QUALITIES, required=True)
    sub.add_argument("--certificate", choices=("on", "off"), required=True)
    sub.add_argument("--script", type=Path, required=True)
    sub.add_argument("--out", type=Path, required=True)
    sub.set_defaults(run=table)

    sub = commands.add_parser("bisect", help="find the first bad revision")
    profile_arguments(sub)
    sub.add_argument("--workdir", type=Path, required=True)
    sub.add_argument("runner", nargs="+",
                     help="the workflow command that builds a target, without its config")
    sub.set_defaults(run=bisect)

    args = parser.parse_args()
    try:
        return args.run(args)
    except PlanError as error:
        print(f"revision_campaign: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
