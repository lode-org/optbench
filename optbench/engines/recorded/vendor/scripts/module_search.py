#!/usr/bin/env python3
"""Complete saddle searches of paper reactions from one installed module.

The runtime is a module_runtime.py directory over an installed GPRidge, so
the drivers, the oracle engine and the saddle library are those of the
module. Every search starts from the checked inputs, fits its own GP from
its first observation, and is validated independently by the case runner.

Gates. A runtime named kokkos-* must print the residency report of its
posterior in every search, and kokkos-cuda must report the Cuda execution
space; a search that does not stops the job. With --oracle-packages, the
oracle of the search evaluates on the device from a package traced for it,
and the independent validation keeps the CPU package of the cell.

usage: module_search.py --runtime DIR --backend kokkos-cuda --repro DIR
           --record DIR --work DIR [--oracle-packages DIR] CASE ...
"""
from __future__ import annotations

import argparse
import json
import os
import random
import re
import subprocess
import sys
from pathlib import Path

REPORT = re.compile(r"Device posterior: execution (\w+), device fits (\d+) .*?host fallbacks (\d+)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--backend", required=True)
    parser.add_argument("--repro", type=Path, required=True)
    parser.add_argument("--record", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--repetitions", type=int, default=1)
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--linalg-mode", default="")
    parser.add_argument("--oracle-packages", default="")
    parser.add_argument("--manifest-tag", default="3ddd83b77")
    parser.add_argument("--params", default="paper_c555918f7.toml")
    parser.add_argument("cases", nargs="+", help="PANEL:LABEL, or PANEL:* for a whole panel")
    args = parser.parse_args()
    runtime, repro, record, work = (p.resolve() for p in (args.runtime, args.repro, args.record, args.work))
    manifest = json.loads((runtime / "runtime.json").read_text())
    selected = [tuple(c.split(":")) for c in args.cases]
    panels = sorted({panel for panel, _ in selected})
    source = {panel: json.loads((repro / f"umaRuns/config/native_{panel}_verified_{args.manifest_tag}.json").read_text())
              for panel in panels}
    selected = [(panel, cell["label"]) for panel, label in selected for cell in source[panel]["cells"]
                if (label == "*" and cell.get("set", panel) == panel) or cell["label"] == label]
    oracle_device = "cpu"
    if args.oracle_packages:
        oracle_device = "cuda"
        link = repro / "data" / "uma_device"
        if not link.exists():
            link.symlink_to(args.oracle_packages)
        wanted = {label for _, label in selected}
        for panel in panels:
            for cell in source[panel]["cells"]:
                if cell["label"] not in wanted:
                    continue
                rebuilt = json.loads((Path(args.oracle_packages) / cell["label"] / "result.json").read_text())
                assert rebuilt.get("exit_code") == 0 and rebuilt.get("device") == "cuda", (cell["label"], rebuilt)
                cell["validation_model"], cell["validation_sha256"] = cell["model"], cell["sha256"]
                cell["model"] = f"uma_device/{cell['label']}/{cell['label']}.pt2"
                cell["sha256"] = rebuilt["package_sha256"]
                if isinstance(cell.get("input_sha256"), dict):
                    cell["input_sha256"][cell["model"]] = rebuilt["package_sha256"]
    mode_args = ["--linalg-mode", args.linalg_mode] if args.linalg_mode else []
    protocol = {
        "source_revision": manifest["source_revision"], "runtime": manifest["environment"],
        "runtime_files": manifest["files"], "backends": [args.backend], "mpi_ranks": args.ranks,
        "host_threads": args.threads, "oracle_device": oracle_device, "repetitions": args.repetitions,
        "linalg_mode": args.linalg_mode or "default", "cases": selected,
        "timings_include": "complete search process startup, oracle, GP covariance and factorization, "
                           "solves, search and independent Hessian validation",
        "runs": [],
    }
    configs = {}
    for panel in source:
        c = json.loads(json.dumps(source[panel]))
        c.update(linalg_threads=args.threads, kernel_threads=1, band_hssvd=False, dimer_hssvd=False,
                 ci_index_certificate=False, sidpp_geodesic=True,
                 band_extra_args=["--irc-certificate", "false"] + mode_args,
                 dimer_extra_args=list(mode_args), oracle_device=oracle_device)
        path = record / f"{panel}-{args.backend}.json"
        path.write_text(json.dumps(c, indent=2) + "\n")
        configs[panel] = path
    runs = [(rep, panel, label) for rep in range(1, args.repetitions + 1) for panel, label in selected]
    random.Random(42).shuffle(runs)
    env = {k: v for k, v in os.environ.items() if k != "LD_LIBRARY_PATH"}
    # Keep the Python harness single-threaded so OpenBLAS (numpy) and
    # libtorch's bundled libgomp (libuma_engine.so) cannot deadlock on
    # reference energy evaluation; run_native_case.py restores the
    # requested thread count on gprn/gprd child processes via
    # GPR_DRIVER_THREADS.
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["FLEXIBLAS_NUM_THREADS"] = "1"
    env["GPR_DRIVER_THREADS"] = str(args.threads)
    env["RGSADDLE_LIBRARY"] = str(runtime / "lib/librgsaddle.so")
    env["GPR_BUILD_DIR"] = str(runtime)
    if not (args.backend == "kokkos-cuda" or args.oracle_packages):
        env["CUDA_VISIBLE_DEVICES"] = "-1"
    for rep, panel, label in runs:
        c = json.loads(configs[panel].read_text())
        index = next(i for i, x in enumerate(c["cells"]) if x["label"] == label)
        out = work / "results" / f"{args.backend}-r{rep}"
        case = out / c["cells"][index].get("set", panel) / label
        command = [sys.executable, str(repro / "umaRuns/workflow/scripts/run_native_case.py"),
                   "--manifest", str(configs[panel]), "--index", str(index), "--data", str(repro / "data"),
                   "--build", str(runtime), "--params", str(repro / "umaRuns/params" / args.params),
                   "--output", str(out), "--timeout", "14400", "--mpi-ranks", str(args.ranks)]
        print("RUN", args.backend, rep, panel, label, flush=True)
        subprocess.run(command, env=env, check=True)
        result = json.loads((case / "result.json").read_text())
        v = result["validation"]
        residency = []
        for log in sorted(case.rglob("*.log")):
            lines = [line.strip() for line in log.read_text(errors="replace").splitlines()
                     if "Device posterior" in line or "fallback" in line.lower() or line.startswith("GP phase times")]
            if lines:
                residency.append({"log": str(log.relative_to(out)), "lines": lines})
        reports = [m for entry in residency for line in entry["lines"] for m in [REPORT.search(line)] if m]
        if args.backend.startswith("kokkos"):
            assert reports, "no residency report from " + args.backend
            spaces = {m.group(1) for m in reports}
            assert (spaces == {"Cuda"}) if args.backend == "kokkos-cuda" else ("Cuda" not in spaces), spaces
        row = {"backend": args.backend, "repetition": rep, "panel": panel, "label": label,
               "passed": bool(result["passed"]), "status": result["status"], "certified": v.get("certified"),
               "max_force_eV_per_A": v.get("max_force_eV_per_A"),
               "force_tolerance": result["settings"]["force_tolerance"],
               "search_calls": result["search_calls"], "validation_calls": result["validation_calls"],
               "search_wall_s": result["search_wall_s"], "pipeline_wall_s": result["pipeline_wall_s"],
               "device_fits": sum(int(m.group(2)) for m in reports),
               "host_fallbacks": sum(int(m.group(3)) for m in reports), "residency": residency}
        protocol["runs"].append(row)
        (record / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n")
        print("DONE", json.dumps({k: row[k] for k in row if k != "residency"}), flush=True)
    failed = [(r["label"], r["repetition"]) for r in protocol["runs"] if not r["passed"]]
    print("SEARCHES", len(runs), "NOT ACCEPTED", failed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
