#!/usr/bin/env python3
"""Self-check for the matrix join. Run: python3 test_endpoint_matrix.py

The property under test is that a cell one arm cannot finish stays
visible and does not quietly shrink the other arm's average.
"""

import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from endpoint_matrix import load, summarize  # noqa: E402


def cell(root, eset, arm, label, **kw):
    d = root / eset / arm / label
    d.mkdir(parents=True, exist_ok=True)
    rec = {"endpoint_set": eset, "arm": arm, "label": label}
    rec.update(kw)
    (d / "result.json").write_text(json.dumps(rec))


def main() -> int:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        # fsm finishes A and B, dies on C; gp finishes all three.
        for lbl, calls in (("A", 100), ("B", 200)):
            cell(root, "pinned", "fsm", lbl, ok=True, calls=calls,
                 forward_barrier_eV=1.0, reverse_barrier_eV=1.0)
        cell(root, "pinned", "fsm", "C", ok=False,
             reason="Back transformation did not converge")
        for lbl, calls in (("A", 50), ("B", 60), ("C", 70)):
            cell(root, "pinned", "gp", lbl, ok=True, calls=calls,
                 forward_barrier_eV=1.0, reverse_barrier_eV=1.0)

        rows = load(root)
        assert len(rows) == 6, rows
        s = summarize(rows)
        blk = s["cells"]["pinned"]

        assert blk["fsm"]["did_not_finish"] == 1
        assert blk["fsm"]["dnf_labels"] == ["C"]
        assert blk["gp"]["did_not_finish"] == 0

        # C is excluded from BOTH paired averages, so gp is not credited
        # with a cheap cell its competitor never ran.
        assert blk["_paired_labels"] == ["A", "B"], blk["_paired_labels"]
        assert blk["gp"]["paired_cells"] == 2
        assert blk["gp"]["calls_mean_over_paired"] == 55.0, blk["gp"]
        assert blk["fsm"]["calls_mean_over_paired"] == 150.0, blk["fsm"]

        # The disagreement is reported, which is the row the table exists for.
        assert s["arms_disagree_on"] == [
            {"endpoint_set": "pinned", "label": "C",
             "finished": {"fsm": False, "gp": True}}
        ], s["arms_disagree_on"]

        # A finished cell with a negative barrier counts as finished but
        # not as a located barrier.
        cell(root, "pinned", "gp", "D", ok=True, calls=10,
             forward_barrier_eV=-0.5, reverse_barrier_eV=1.0)
        s2 = summarize(load(root))
        g = s2["cells"]["pinned"]["gp"]
        assert g["finished"] == 4 and g["positive_barrier"] == 3, g

    print("endpoint matrix self-check passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
