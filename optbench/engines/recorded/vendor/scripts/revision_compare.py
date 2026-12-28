#!/usr/bin/env python3
"""What decides whether two campaigns may be compared, and the comparison.

A call count belongs to a build and a run configuration. Two campaigns are
comparable only when they agree on the facts that change the arithmetic:

  build   the linear-algebra backend, the BLAS libraries the drivers load and
          the BLAS packages of the environment, whether the build defines
          EIGEN_USE_BLAS or EIGEN_USE_LAPACKE, the compilers and the flags
  run     the thread settings of every search and the certificate setting

fingerprint(BUILD, PREFIX) reads the build facts from a meson build directory;
the campaign rules store them in build.json, in the validation status and in
comparability.json of the record. compare refuses two records that differ in
any of these facts, or that do not state them, unless --flag-only is given;
then it prints the differences and marks the comparison as not comparable.

usage: revision_compare.py fingerprint --build DIR --prefix ENV
       revision_compare.py compare REFERENCE CANDIDATE [--flag-only]
           [--reference-build DIR --reference-prefix ENV]
           [--candidate-build DIR --candidate-prefix ENV] [--out JSON]
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

BLAS_LIBRARY = re.compile(r"(blas|lapack|mkl|flexiblas|blis|flame|atlas)", re.IGNORECASE)
BLAS_PACKAGE = re.compile(
    r"^(libblas|libcblas|liblapack|liblapacke|libopenblas|openblas|scalapack|mkl|blis|"
    r"libflame|flexiblas|eigen)-")
EIGEN_DEFINE = re.compile(r"-D(EIGEN_USE_\w+)")
# Meson options of the main project that change the generated arithmetic.
FLAG_OPTIONS = ("buildtype", "optimization", "debug", "b_ndebug", "b_lto", "cpp_std",
                "c_args", "cpp_args", "c_link_args", "cpp_link_args")
PROJECT_OPTIONS = ("linalg_backend", "use_openblas", "use_mkl", "use_mpi", "use_openmp",
                   "use_highway", "use_stdpar", "deterministic_reductions", "simd_baseline")
THREAD_VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
THREAD_FLAGS = ("--linalg-threads", "--linalg-mode")
CERTIFICATE_FLAG = "--force-stop-certificate"
CERTIFICATE_LINE = re.compile(r"^Oracle calls \(certificate\): (\d+)", re.MULTILINE)
CONVERGENCE_LINE = re.compile(r"^Oracle calls \(to convergence\): \d+\s*\((.*)\)", re.MULTILINE)


class CompareError(ValueError):
    pass


# --- the build ---------------------------------------------------------------------

# GPRidge named its library libgpr_optim before 1.0.0.
LIBRARY_NAMES = ("libgpridge.so", "libgpr_optim.so")


def shared_library(build: Path) -> Path | None:
    """The GPRidge library of a meson build directory."""
    paths = (Path(build) / name for name in LIBRARY_NAMES)
    return next((path for path in paths if path.is_file()), None)


def neutral(value, prefix: str):
    """A flag list with the environment prefix written as $PREFIX."""
    if isinstance(value, list):
        return [neutral(item, prefix) for item in value]
    if isinstance(value, str) and prefix:
        return value.replace(prefix, "$PREFIX")
    return value


def linked_blas(program: Path) -> list[str]:
    """The BLAS and LAPACK libraries a program loads, by their real file names."""
    listing = subprocess.run(["ldd", str(program)], capture_output=True, text=True)
    libraries = set()
    for line in listing.stdout.splitlines():
        name, _, rest = line.strip().partition(" => ")
        if not BLAS_LIBRARY.search(name):
            continue
        target = rest.split(" (", 1)[0].strip()
        libraries.add(Path(os.path.realpath(target)).name if target and target != "not found"
                      else name)
    return sorted(libraries)


def fingerprint(build, prefix) -> dict:
    """The facts of a meson build that decide its arithmetic."""
    build, prefix = Path(build), Path(prefix)
    info = build / "meson-info"
    options = json.loads((info / "intro-buildoptions.json").read_text())
    main = {entry["name"]: entry["value"] for entry in options if not entry.get("subproject")}
    compilers = json.loads((info / "intro-compilers.json").read_text()).get("host", {})
    commands = json.loads((build / "compile_commands.json").read_text())
    defines = sorted({name for entry in commands
                      for name in EIGEN_DEFINE.findall(
                          entry.get("command") or " ".join(entry.get("arguments", [])))})
    packages = sorted(path.name.removesuffix(".json")
                      for path in (prefix / "conda-meta").glob("*.json")
                      if BLAS_PACKAGE.match(path.name))
    programs = {name: build / name for name in ("gprn", "gprd") if (build / name).is_file()}
    library = shared_library(build)
    if library:
        programs["library"] = library
    return {
        "schema": "gpridge-repro.build-fingerprint/v1",
        "linalg": {name: main.get(name) for name in PROJECT_OPTIONS},
        "eigen": {"defines": defines,
                  "use_blas": "EIGEN_USE_BLAS" in defines,
                  "use_lapacke": "EIGEN_USE_LAPACKE" in defines},
        "blas": {"linked": {name: linked_blas(path) for name, path in programs.items()},
                 "packages": packages},
        "compilers": {language: {"id": entry.get("id"), "version": entry.get("version"),
                                 "full_version": entry.get("full_version")}
                      for language, entry in sorted(compilers.items())
                      if language in ("c", "cpp", "fortran")},
        "flags": {name: neutral(main.get(name), str(prefix)) for name in FLAG_OPTIONS},
    }


# --- the runs ----------------------------------------------------------------------


def flag_value(argv: list, flag: str):
    for index, word in enumerate(argv[:-1]):
        if word == flag:
            return argv[index + 1]
    return None


def certificate_setting(argv: list) -> str:
    """on or off as the command line states it; default when it does not."""
    value = flag_value(argv, CERTIFICATE_FLAG)
    if value is None:
        return "default"
    return "on" if str(value).lower() == "true" else "off"


def certificate_calls(log: str):
    """Oracle calls a search spent on its certificate, or None when not printed."""
    found = CERTIFICATE_LINE.findall(log)
    if found:
        return int(found[-1])
    lines = CONVERGENCE_LINE.findall(log)
    if lines:
        part = re.search(r"certificate=(\d+)", lines[-1])
        if part:
            return int(part.group(1))
    return None


def cells_of(record: Path) -> Path:
    """The directory of a record that holds one directory per cell."""
    record = Path(record)
    return record / "campaign" if (record / "campaign").is_dir() else record


def run_settings(record: Path) -> dict:
    """Thread and certificate settings of every search of a record, per cell."""
    settings = {}
    for command in sorted(cells_of(record).glob("*/starts/*/command.json")):
        data = json.loads(command.read_text())
        argv = data.get("argv", [])
        entry = {**{name: (data.get("environment") or {}).get(name) for name in THREAD_VARIABLES},
                 **{flag: flag_value(argv, flag) for flag in THREAD_FLAGS},
                 "certificate": certificate_setting(argv)}
        cell = command.parents[2].name
        known = settings.setdefault(cell, entry)
        if known != entry:
            raise CompareError(f"cell {cell} ran its starts with different settings")
    return settings


def comparability(record: Path, build: dict | None, identity: dict | None = None) -> dict:
    """Everything a later comparison needs to know about a record."""
    return {"schema": "gpridge-repro.comparability/v1", "build": build,
            "runs": run_settings(record), **(identity or {})}


def load_comparability(record: Path, build=None, prefix=None) -> dict:
    """The stored facts of a record, or what its files still state."""
    record = Path(record)
    stored = record / "comparability.json"
    if stored.is_file():
        return {**json.loads(stored.read_text()), "source": "recorded by the campaign"}
    found = fingerprint(build, prefix) if build and prefix else None
    return {**comparability(record, found),
            "source": ("read from the build directory as it is now" if found
                       else "no build facts recorded")}


def differences(reference: dict, candidate: dict) -> list[str]:
    """The facts on which two records disagree or which one of them lacks."""
    found = []
    left, right = reference.get("build"), candidate.get("build")
    if left is None or right is None:
        found.append("build facts are missing for "
                     + " and ".join(name for name, side in
                                    (("the reference", left), ("the candidate", right))
                                    if side is None))
    else:
        for section in ("linalg", "eigen", "blas", "compilers", "flags"):
            for key in sorted(set(left.get(section, {})) | set(right.get(section, {}))):
                a, b = left.get(section, {}).get(key), right.get(section, {}).get(key)
                if a != b:
                    found.append(f"build {section}.{key}: {json.dumps(a)} against {json.dumps(b)}")
    runs_left, runs_right = reference.get("runs", {}), candidate.get("runs", {})
    for cell in sorted(set(runs_left) & set(runs_right)):
        for key in sorted(set(runs_left[cell]) | set(runs_right[cell])):
            a, b = runs_left[cell].get(key), runs_right[cell].get(key)
            if a != b:
                found.append(f"run {cell} {key}: {json.dumps(a)} against {json.dumps(b)}")
    return found


# --- the comparison ----------------------------------------------------------------


def starts(record: Path) -> dict:
    """force_calls and success of every start, by cell."""
    cells = {}
    for path in sorted(cells_of(record).glob("*/benchmark.starts.jsonl")):
        rows = [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
        cells[path.parent.name] = {row["start"]: {"calls": row["force_calls"],
                                                  "success": bool(row["success"])}
                                   for row in rows}
    return cells


def compare(reference: Path, candidate: Path, flag_only: bool = False,
            reference_build=None, reference_prefix=None,
            candidate_build=None, candidate_prefix=None) -> dict:
    """Compare the call counts of two records start by start."""
    facts = (load_comparability(reference, reference_build, reference_prefix),
             load_comparability(candidate, candidate_build, candidate_prefix))
    differing = differences(*facts)
    if differing and not flag_only:
        raise CompareError("the records are not comparable:\n  " + "\n  ".join(differing))
    left, right = starts(reference), starts(candidate)
    rows = []
    for cell in sorted(set(left) | set(right)):
        for start in sorted(set(left.get(cell, {})) | set(right.get(cell, {}))):
            a, b = left.get(cell, {}).get(start), right.get(cell, {}).get(start)
            rows.append({"cell": cell, "start": start,
                         "reference_calls": a and a["calls"], "candidate_calls": b and b["calls"],
                         "reference_success": a and a["success"],
                         "candidate_success": b and b["success"],
                         "equal": a is not None and b is not None and a == b})
    cells = {}
    for cell in sorted(set(left) & set(right)):
        subset = [row for row in rows if row["cell"] == cell]
        cells[cell] = {
            "starts": len(subset), "equal": sum(row["equal"] for row in subset),
            "reference_sum": sum(row["reference_calls"] or 0 for row in subset),
            "candidate_sum": sum(row["candidate_calls"] or 0 for row in subset)}
    return {"schema": "gpridge-repro.comparison/v1",
            "reference": str(reference), "candidate": str(candidate),
            "comparable": not differing, "differences": differing,
            "facts": {"reference": facts[0]["source"], "candidate": facts[1]["source"]},
            "cells": cells, "rows": rows,
            "identical": bool(rows) and all(row["equal"] for row in rows)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    sub = commands.add_parser("fingerprint")
    sub.add_argument("--build", type=Path, required=True)
    sub.add_argument("--prefix", type=Path, required=True)
    sub = commands.add_parser("compare")
    sub.add_argument("reference", type=Path)
    sub.add_argument("candidate", type=Path)
    sub.add_argument("--flag-only", action="store_true")
    sub.add_argument("--reference-build", type=Path)
    sub.add_argument("--reference-prefix", type=Path)
    sub.add_argument("--candidate-build", type=Path)
    sub.add_argument("--candidate-prefix", type=Path)
    sub.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.command == "fingerprint":
        print(json.dumps(fingerprint(args.build, args.prefix), indent=2, sort_keys=True))
        return 0
    try:
        result = compare(args.reference, args.candidate, args.flag_only,
                         args.reference_build, args.reference_prefix,
                         args.candidate_build, args.candidate_prefix)
    except CompareError as error:
        print(f"revision_compare: {error}", file=sys.stderr)
        return 2
    if args.out:
        args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    if not result["comparable"]:
        print("NOT COMPARABLE: the records differ in what decides a count")
        for line in result["differences"]:
            print("  " + line)
    print(f"{'cell':20} {'start':12} {'reference':>10} {'candidate':>10}  equal")
    for row in result["rows"]:
        print(f"{row['cell']:20} {row['start']:12} {str(row['reference_calls']):>10} "
              f"{str(row['candidate_calls']):>10}  {'yes' if row['equal'] else 'NO'}")
    for cell, total in result["cells"].items():
        print(f"{cell}: {total['equal']} of {total['starts']} starts equal, call sums "
              f"{total['reference_sum']} and {total['candidate_sum']}")
    return 0 if result["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
