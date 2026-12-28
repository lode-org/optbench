#!/usr/bin/env python3
"""Write the campaign configuration of a GPRidge revision from the 0.5.0 protocol.

usage: release_candidate_config.py shakedown REVISION [--run-tree DIR]
       release_candidate_config.py candidate REVISION [--run-tree DIR]
       release_candidate_config.py diagnostic REVISION --exclude-suite NAME
           [--exclude-suite NAME ...] [--boards shakedown|repetitions] [--run-tree DIR]

Every file is derived from umaRuns/config/release_0_5_0.yaml, so the build
targets, suites, package flags and board settings are those of the 0.5.0
record. The variant name, the revision and the source, worktree and software
roots differ; a diagnostic also drops the named suites from the test gate.

  shakedown   release_shakedown_<sha9>.yaml: variant gpridge-shakedown-<sha9>,
              boards shakedown-<sha9>-{baker,birkholz} with one reaction each
              (01_hcn, 03_hcn).
  candidate   release_candidate_<sha9>.yaml: variant gpridge-candidate-<sha9>,
              boards gpridge-candidate-<sha9>-{baker,birkholz}-r{1,2,3}; and
              release_records_candidate_<sha9>.yaml for the release rules.
  diagnostic  release_diagnostic_<sha9>.yaml: variant gpridge-diagnostic-<sha9>
              without the excluded suites; boards
              diagnostic-<sha9>-shakedown-{baker,birkholz} (the default) or
              gpridge-diagnostic-<sha9>-{baker,birkholz}-r{1,2,3} with
              release_records_diagnostic_<sha9>.yaml.

REVISION is the full 40-character commit. The run tree holds the GPRidge
clone (gpridge), the source worktrees (src) and the packaged runtimes
(software); it is written as given, so $HOME stays unexpanded in the file.
The written paths are printed, one per line.
"""

from __future__ import annotations

import argparse
import copy
import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "umaRuns/config"
BASE = "release_0_5_0.yaml"
RUN_TREE = "$HOME/var/scratch/2026-11/gpridge-release-candidate"
PANELS = ("baker", "birkholz")
SHAKEDOWN_LABELS = {"baker": "01_hcn", "birkholz": "03_hcn"}


def derive(base: dict, kind: str, revision: str, run_tree: str,
           excluded: list[str], boards: str,
           irc_certificate: bool | None = None) -> tuple[dict, str]:
    """The configuration of one kind and the release label of its boards."""
    short = revision[:9]
    release = f"{kind}-{short}"
    config = copy.deepcopy(base)
    variant = config["variant"]
    variant.update(name=f"gpridge-{release}", revision=revision,
                   source_repo=f"{run_tree}/gpridge", worktree_root=f"{run_tree}/src",
                   software=f"{run_tree}/software")
    suites = variant["tests"]["suites"]
    unknown = [name for name in excluded if name not in suites]
    if unknown:
        raise SystemExit(f"not in the suite list of {BASE}: {', '.join(unknown)}")
    variant["tests"]["suites"] = [name for name in suites if name not in excluded]
    reference = base["native_boards"]
    selected = {}
    if boards == "repetitions":
        for panel in PANELS:
            for repetition in (1, 2, 3):
                selected[f"gpridge-{release}-{panel}-r{repetition}"] = copy.deepcopy(
                    reference[f"gpridge-0.5.0-{panel}-r{repetition}"])
    else:
        for panel in PANELS:
            board = copy.deepcopy(reference[f"gpridge-0.5.0-{panel}-r1"])
            board["labels"] = [SHAKEDOWN_LABELS[panel]]
            name = (f"shakedown-{short}-{panel}" if kind == "shakedown"
                    else f"{release}-shakedown-{panel}")
            selected[name] = board
    if irc_certificate is not None:
        if not isinstance(irc_certificate, bool):
            raise ValueError("irc_certificate must be boolean")
        for board in selected.values():
            board.setdefault("band_extra_args", []).extend(
                ["--irc-certificate", str(irc_certificate).lower()])
        required = variant.setdefault("package", {}).setdefault("require_flags", {}).setdefault("gprn", [])
        if "--irc-certificate" not in required:
            required.append("--irc-certificate")
    config["native_boards"] = selected
    return config, release


def header(kind: str, revision: str, excluded: list[str], boards: str) -> str:
    short = revision[:9]
    lines = {
        "shakedown": [f"Shake-down {short}: one Baker and one Birkholz reaction under the 0.5.0",
                      f"publication protocol on a runtime built from GPRidge revision",
                      f"{revision}. Not a release record."],
        "candidate": [f"Release candidate {short}: the 0.5.0 publication protocol on a runtime",
                      f"built from GPRidge revision {revision}.",
                      "The primary record is repetition 1."],
        "diagnostic": [f"DIAGNOSTIC {short}: the 0.5.0 publication protocol on a runtime built from",
                       f"GPRidge revision {revision}.",
                       "Not a release record: the variant test gate runs the suite list of",
                       f"{BASE} without {', '.join(excluded)}; DIAGNOSTIC.txt in the",
                       "variant's record directory states why."],
    }[kind]
    if boards == "shakedown" and kind != "shakedown":
        lines.append("The boards run one reaction of each panel (01_hcn, 03_hcn).")
    kept = "the other suites" if excluded else "suites"
    lines += [f"Written by scripts/release_candidate_config.py from {BASE}: build",
              f"targets, {kept}, package flags and board settings are those of the",
              "0.5.0 record; the variant name, the revision and the source, worktree",
              "and software roots differ."]
    return "".join(f"# {line}\n" for line in lines)


def records(kind: str, release: str, short: str) -> str:
    note = "DIAGNOSTIC: freeze" if kind == "diagnostic" else "Freeze"
    return (f"# {note} the gpridge-{release} boards into analysis/releases/{release}.\n"
            f"# Layered after release_{kind}_{short}.yaml; target release_all.\n"
            "# No comparator campaigns, fit reports or figures are declared, so\n"
            "# release_all covers the record archives and the tables derived from them.\n"
            f"release_records:\n  release: \"{release}\"\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("kind", choices=("shakedown", "candidate", "diagnostic"))
    parser.add_argument("revision")
    parser.add_argument("--exclude-suite", action="append", default=[], metavar="NAME")
    parser.add_argument("--boards", choices=("shakedown", "repetitions"))
    parser.add_argument("--run-tree", default=RUN_TREE)
    parser.add_argument("--irc-certificate", choices=("true", "false"),
                        help="explicit band IRC setting; requires a supporting runtime")
    parser.add_argument("--config-dir", type=Path, default=CONFIG)
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9a-f]{40}", args.revision):
        parser.error("REVISION must be the full 40-character commit")
    if (args.kind == "diagnostic") != bool(args.exclude_suite):
        parser.error("a diagnostic names the suites it excludes; other kinds exclude none")
    boards = args.boards or ("repetitions" if args.kind == "candidate" else "shakedown")
    if (args.kind == "shakedown" and boards != "shakedown") or \
            (args.kind == "candidate" and boards != "repetitions"):
        parser.error(f"{args.kind} has no {boards} boards")
    base = yaml.safe_load((args.config_dir / BASE).read_text())
    config, release = derive(base, args.kind, args.revision, args.run_tree.rstrip("/"),
                             args.exclude_suite, boards,
                             None if args.irc_certificate is None else args.irc_certificate == "true")
    short = args.revision[:9]
    written = [args.config_dir / f"release_{args.kind}_{short}.yaml"]
    irc_note = ("" if args.irc_certificate is None else
                f"# Band IRC certificate is explicitly {args.irc_certificate}; force and Hessian criteria are inherited.\n")
    written[0].write_text(header(args.kind, args.revision, args.exclude_suite, boards)
                          + irc_note
                          + yaml.safe_dump(config, sort_keys=False, default_flow_style=False,
                                           width=1000))
    if boards == "repetitions":
        written.append(args.config_dir / f"release_records_{args.kind}_{short}.yaml")
        written[1].write_text(records(args.kind, release, short))
    for path in written:
        print(path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
