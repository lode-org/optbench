#!/usr/bin/env python3
"""Cost of a dimer refinement over starts that differ at rounding level.

A refinement that crosses a long plateau with a second soft mode selects its
path by the last digits of its measurements, so one search is one sample of
its cost. This program repeats the gprd stage of cases of a finished board.
Sample 0 starts from the highest image of the case's band, as the board did.
Every other sample moves each free coordinate of that start by at most the
amplitude; the sample number seeds the displacement, so a sample is the same
start for every release. The command, its parameters and the observations that
seed the surrogate are those the board recorded.

The board is the directory of one panel below the --work of module_search.py,
for example results/scalapack-r1/birkholz. With several --cpu-list, one
refinement runs on each list at a time. A row that is in the table already is
not measured again, so an interrupted run resumes.

usage: refinement_spread.py --board DIR --runtime DIR --data DIR --work DIR
           --output FILE [--samples 12] [--amplitude 1e-6]
           [--cpu-list 0-7 --cpu-list 8-15 ...] CASE ...
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import queue
import random
import re
import shutil
import statistics
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import readcon

REPRO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPRO / "umaRuns/workflow/scripts"))

from con_positions import write_positions
from run_native_case import band_peak, dimer_calls_complete, execute, oracle_calls

KEY = ("revision", "linalg_mode", "case", "sample")
COLUMNS = (
    *KEY, "returncode", "converged", "calls", "certificate_calls", "stencils",
    "refused_stencils", "rfo_steps", "second_curvature_lower", "wall_s",
)
TRACKING = {
    "--mlflow-store", "--mlflow-experiment", "--mlflow-run-name", "--mlflow-tag",
    "--mlflow-tracking-uri",
}


def recorded_command(case):
    return [str(word) for word in json.loads((case / "saddle/gprd.argv.json").read_text())]


def flag(argv, name, default):
    return argv[argv.index(name) + 1] if name in argv else default


def repeated_command(argv, model, runtime, data, place):
    """The recorded command with this runtime and data directory, on the files
    of one sample, without the tracking flags. model is the path of the oracle
    package below the data directory, as the case records it."""
    recorded_runtime = str(Path(next(w for w in argv if Path(w).name == "gprd")).parent)
    recorded_data = flag(argv, "--model", "").removesuffix("/" + model)
    if recorded_data == flag(argv, "--model", ""):
        raise ValueError(f"the recorded command does not evaluate {model}")
    own = {
        "--pos": place / "saddle/pos.con",
        "--orient": place / "saddle/direction.dat",
        "--config": place / "saddle/params.bin",
        "--oracle-stencil": place / "saddle/oracle-stencil.json",
        "--gp-seed-archive": place / "band/obs-archive",
    }
    command, words = [], iter(argv)
    for word in words:
        if word in TRACKING:
            next(words)
        elif word in own:
            next(words)
            command += [word, str(own[word])]
        else:
            for old, new in ((recorded_runtime, runtime), (recorded_data, data)):
                if word.startswith(old + "/"):
                    word = str(new) + word.removeprefix(old)
            command.append(word)
    return command


def board_start(case, destination):
    """Write the start of the board's refinement. The board's own
    saddle/pos.con holds the refined geometry once the search has ended, so
    the start comes from the band again; its direction has to be the one the
    board refined along."""
    band_peak(case / "band", case / "saddle/pos.con", destination)
    if (destination / "direction.dat").read_bytes() != (case / "saddle/direction.dat").read_bytes():
        raise ValueError(f"{case.name}: the band does not give the recorded direction")


def displace(start, amplitude, sample):
    """Move every free coordinate of the start by at most the amplitude."""
    if sample == 0:
        return
    draw = random.Random(sample)
    moved = [
        [value if held else value + draw.uniform(-amplitude, amplitude)
         for value, held in zip((atom.x, atom.y, atom.z), atom.fixed)]
        for atom in readcon.read_first_frame(str(start)).atoms
    ]
    write_positions(start, moved, start)


def measurements(text):
    """The entries of one refinement log. Every rank prints the log, so equal
    lines count once. The calls stay empty without the driver's total."""
    lines = list(dict.fromkeys(text.splitlines()))
    stencils = [line for line in lines if line.startswith("Cartesian saddle certificate:")]
    converged = re.findall(r"^Converged:\s*(yes|no)", text, re.M)
    certificate = re.findall(r"^Oracle calls \(certificate\):\s*(\d+)", text, re.M)
    lower = re.findall(r"positive_lower=(\S+)", stencils[-1]) if stencils else []
    return {
        "converged": converged[-1] if converged else "",
        "calls": oracle_calls(text, "gprd") if dimer_calls_complete(text, require_total=True) else "",
        "certificate_calls": certificate[-1] if certificate else "",
        "stencils": len(stencils),
        "refused_stencils": sum("first_order=0" in line for line in stencils),
        "rfo_steps": sum(line.startswith("Measured partitioned RFO step") for line in lines),
        "second_curvature_lower": lower[0] if lower else "",
    }


def refine(options, revision, case, sample, cpus):
    argv = recorded_command(case)
    place = Path(tempfile.mkdtemp(prefix=f"{case.name}-{sample}-", dir=options.work))
    saddle = place / "saddle"
    saddle.mkdir()
    shutil.copy(case / "saddle/params.bin", saddle)
    if "--gp-seed-archive" in argv:
        shutil.copytree(case / "band/obs-archive", place / "band/obs-archive")
    board_start(case, saddle)
    displace(saddle / "pos.con", options.amplitude, sample)
    model = json.loads((case / "result.json").read_text())["case"]["model"]
    command = repeated_command(argv, model, options.runtime, options.data, place)
    if cpus:
        command = ["env", f"PRTE_MCA_hwloc_default_cpu_list={cpus}", *command]
    run = execute(command, saddle, "gprd", options.timeout)
    return {
        "revision": revision, "linalg_mode": flag(argv, "--linalg-mode", "default"),
        "case": case.name, "sample": sample, "returncode": run["returncode"],
        **measurements((saddle / "gprd.log").read_text(errors="replace")),
        "wall_s": f"{run['wall_s']:.1f}",
    }


def key(row):
    return (*(row[name] for name in KEY[:3]), int(row["sample"]))


def read_table(path):
    if not path.exists():
        return []
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_table(path, rows):
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", newline="") as stream:
        table = csv.DictWriter(stream, COLUMNS, delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(sorted(rows, key=key))
    temporary.replace(path)


def summary(rows):
    for group, members in itertools.groupby(sorted(rows, key=key), key=lambda row: key(row)[:3]):
        members = list(members)
        calls = [int(row["calls"]) for row in members if row["calls"] != ""]
        spread = (f"calls {min(calls)} to {max(calls)}, median {statistics.median(calls):g}"
                  if calls else "no complete count")
        converged = sum(row["converged"] == "yes" for row in members)
        yield f"{' '.join(group)}: {converged} of {len(members)} converged, {spread}"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    for name in ("board", "runtime", "data", "work", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--samples", type=int, default=12)
    parser.add_argument("--amplitude", type=float, default=1e-6, help="in Angstrom")
    parser.add_argument("--cpu-list", action="append", help="processors of one lane, for Open MPI 5")
    parser.add_argument("--timeout", type=int, default=14400, help="wall limit of one refinement in seconds")
    parser.add_argument("cases", nargs="+", metavar="CASE")
    options = parser.parse_args(argv)
    for name in ("board", "runtime", "data", "work", "output"):
        setattr(options, name, getattr(options, name).resolve())
    options.work.mkdir(parents=True, exist_ok=True)
    cases = [options.board / name for name in options.cases]
    recorded = recorded_command(cases[0])
    revision = json.loads((options.runtime / "runtime.json").read_text())["source_revision"][:9]
    # The environment in which module_search.py starts the drivers.
    os.environ.pop("LD_LIBRARY_PATH", None)
    os.environ["GPR_DRIVER_THREADS"] = flag(recorded, "--linalg-threads", "1")
    os.environ["RGSADDLE_LIBRARY"] = str(options.runtime / "lib/librgsaddle.so")
    os.environ["GPR_BUILD_DIR"] = str(options.runtime)
    if flag(recorded, "--device", "cpu") == "cpu":
        os.environ["CUDA_VISIBLE_DEVICES"] = "-1"

    rows = read_table(options.output)
    done = {key(row) for row in rows}
    jobs = [
        (case, sample) for sample in range(options.samples) for case in cases
        if (revision, flag(recorded_command(case), "--linalg-mode", "default"), case.name, sample) not in done
    ]
    lanes = queue.SimpleQueue()
    for cpus in options.cpu_list or [""]:
        lanes.put(cpus)

    def run(case, sample):
        cpus = lanes.get()
        try:
            return refine(options, revision, case, sample, cpus)
        finally:
            lanes.put(cpus)

    with ThreadPoolExecutor(len(options.cpu_list or [""])) as pool:
        for finished in as_completed([pool.submit(run, *job) for job in jobs]):
            rows.append(finished.result())
            write_table(options.output, rows)
            print("DONE", json.dumps(rows[-1]), flush=True)
    for line in summary(rows):
        print(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
