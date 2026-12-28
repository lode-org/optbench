# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Copy a campaign's per-cell evidence into the tracked provenance tree.

A number in the manuscript is only checkable if the record it came from
is in the repository. The results tree is working state and is not
tracked; this lifts the small, durable part of it -- the per-cell
result.json and the argv that produced it -- into provenance/, together
with a manifest carrying a digest per file and the aggregate the paper
quotes. Re-running this against the same results reproduces the tree
byte for byte, so a reviewer can recompute the table from what is
committed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from campaign_summary import normalize  # noqa: E402


def _digest(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=pathlib.Path, required=True,
                    help="campaign results directory holding <label>/result.json")
    ap.add_argument("--campaign", required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True,
                    help="tracked provenance directory")
    ap.add_argument("--calls-key", default="calls",
                    help="record key the campaign's cost is quoted from")
    a = ap.parse_args()

    cells = sorted(p for p in a.root.glob("*/result.json"))
    if not cells:
        print(f"no result.json under {a.root}", file=sys.stderr)
        return 1

    dest = a.out / a.campaign
    (dest / "cells").mkdir(parents=True, exist_ok=True)

    entries, costs, converged = [], [], 0
    for path in cells:
        label = path.parent.name
        text = path.read_text()
        # A native campaign record carries its stages and validation under
        # its own keys; the summary's normalisation maps them onto ok,
        # converged, and total_calls, the keys this manifest counts.
        rec = normalize(json.loads(text))
        (dest / "cells" / f"{label}.json").write_text(text)

        argv_src = path.parent / "argv.txt"
        argv_sha = None
        if argv_src.exists():
            argv_text = argv_src.read_text()
            (dest / "cells" / f"{label}.argv.txt").write_text(argv_text)
            argv_sha = _digest(argv_text)
        else:
            native_argv = [
                p for p in (path.parent / "band" / "gprn.argv.json",
                            path.parent / "saddle" / "gprd.argv.json")
                if p.exists()
            ]
            if native_argv:
                argv_text = "".join(p.read_text() for p in native_argv)
                (dest / "cells" / f"{label}.argv.txt").write_text(argv_text)
                argv_sha = _digest(argv_text)

        ok = bool(rec.get("ok") and rec.get("converged", rec.get("ok")))
        if ok:
            converged += 1
            c = rec.get(a.calls_key)
            if isinstance(c, int):
                costs.append(c)
        entries.append({"label": label, "ok": ok,
                        a.calls_key: rec.get(a.calls_key),
                        "result_sha256": _digest(text),
                        "argv_sha256": argv_sha})

    summary = {"cells": len(entries), "converged": converged,
               "calls_key": a.calls_key}
    if costs:
        summary.update({"calls_mean": round(statistics.mean(costs), 1),
                        "calls_median": statistics.median(costs),
                        "calls_min": min(costs), "calls_max": max(costs),
                        "counted": len(costs)})
    # A mean taken over fewer cells than converged is a mean of a subset
    # wearing the whole campaign's label. Say so rather than emit it.
    if costs and len(costs) != converged:
        summary["incomplete"] = True
        print(f"{a.campaign}: {converged} converged but only {len(costs)} "
              f"carry {a.calls_key}; the aggregate covers a subset",
              file=sys.stderr)

    manifest = {"campaign": a.campaign, "summary": summary, "cells": entries}
    (dest / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")

    print(json.dumps(summary, sort_keys=True))
    return 2 if summary.get("incomplete") else 0


if __name__ == "__main__":
    raise SystemExit(main())
