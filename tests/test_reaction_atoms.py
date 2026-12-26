"""Atom ranges for reaction sets whose endpoints state a count."""

from pathlib import Path

from optbench.problems import load_all
from optbench.site_pages import atom_text

ROOT = Path(__file__).resolve().parents[1]


def test_reaction_atom_counts_span_the_stored_endpoints():
    problems = load_all(ROOT / "problems")
    assert atom_text(problems["double-ended-saddle-search/baker-chan"], ROOT) == "3-16"
    assert atom_text(problems["double-ended-saddle-search/birkholz-schlegel"], ROOT) == "3-37"
