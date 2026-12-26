"""Atom counts for clusters that state a size and ship no geometry."""

import re
from pathlib import Path

from optbench.problems import load_all
from optbench.site_pages import atom_text

ROOT = Path(__file__).resolve().parents[1]


def test_a_cluster_without_a_geometry_shows_the_stated_size():
    problems = load_all(ROOT / "problems")
    idents = ["globalopt/lj55"]
    idents.extend(ident for ident in problems if ident.startswith("globalopt/morse-"))
    assert len(idents) == 20
    for ident in idents:
        found = re.search(r"\bN=(\d+)\b", str(problems[ident].get("remark") or ""))
        assert found, ident
        assert atom_text(problems[ident], ROOT) == found.group(1)
