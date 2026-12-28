#!/usr/bin/env -S uv run --script
# SPDX-License-Identifier: MIT
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Parse standalone DL-FIND GPRTS stdout into cell JSON."""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path


def grab(text: str, pat: str):
    m = re.search(pat, text)
    return m.group(1) if m else None


def main() -> int:
    log_path = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    label = sys.argv[3]
    text = log_path.read_text(errors="replace")
    evals = grab(text, r"Number of energy evaluations on this processor \.+\s+(\d+)")
    if evals is None:
        hits = re.findall(
            r"Included\s+(\d+)\s+number of energy calculations until now",
            text,
        )
        evals = hits[-1] if hits else None
    rec = {
        "label": label,
        "engine": "dlfind_gprts",
        "algo": (grab(text, r"Optimisation algorithm: (.+)") or "").strip(),
        "coords": (grab(text, r"Coordinate system: (.+)") or "").strip(),
        "ok": "Optimisation converged" in text,
        "calls": int(evals) if evals else None,
        "calls_mode_hunt": text.count("Eigenmode not converged yet"),
        "energy_ha": float(e) if (e := grab(text, r"Final converged energy:\s+([0-9.eE+-]+)")) else None,
        "rms_grad_target_ha_bohr": float(t) if (t := grab(text, r"RMS grad\s+[0-9.E+-]+ Target:\s+([0-9.E+-]+)")) else None,
        "count": "stat%pene every dlf_get_gradient including eigenmode hunt",
    }
    if rec["calls"] is not None:
        rec["calls_after_eigenmode"] = rec["calls"] - rec["calls_mode_hunt"]
    out_path.write_text(json.dumps(rec, indent=2) + "\n")
    print(json.dumps(rec))
    return 0 if rec["ok"] and rec["calls"] is not None else 1


if __name__ == "__main__":
    raise SystemExit(main())
