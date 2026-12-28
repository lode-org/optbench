"""Write a rescore into the overlay only.

A result log is never opened for writing. The raw logs stay as they are.
"""
from __future__ import annotations

import csv
from pathlib import Path

OVERLAY_NAME = "rescore-overlay.tsv"
RULING = "h2h/campaign.py:85@51ea6e51213dd0910f5933ca887bef8928a990ad"
COLUMNS = (
    "cell", "old_verdict", "new_verdict", "ruling",
    "wall_source_path", "wall_source_commit", "wall_source_sha256", "wall_provenance",
)
SRC = "edbf2228c767ac52fea374bc333588af8318118e"

# The result logs for these cells were rewritten in place. Their original
# bytes are not in git history, a checkpoint, or a bundle. The wall is cited
# from a write-once file when one still holds it.
ROWS = (
    ("birkholz/14_hydro mlfsm 0", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/watcher-sidecars/14_hydro_mlfsm_s0.json.timeout-record", SRC,
     "efdf10da160b8acbaf15f156b8121c931809bc971b402ce11ed3187ce4f98465", "watcher record"),
    ("birkholz/14_hydro mlfsm 1", "unrecovered", "timeout at 600 s; watcher sent no signal; no replacement", RULING,
     "h2h/wall-sources/mlfsm-birkholz-14_hydro-s1.log", SRC,
     "75f896afb982582570813e08ae696f420f4e4966b4c7f0e151cb88a4d0349a18", "frame log"),
    ("birkholz/14_hydro mlfsm 2", "unrecovered", "timeout: signaled at the cap", RULING,
     "", "", "", "wall-from-rewritten-log"),
    ("birkholz/14_hydro mlfsm 3", "unrecovered", "timeout: signaled at the cap", RULING,
     "", "", "", "wall-from-rewritten-log"),
    ("birkholz/14_hydro mlfsm 4", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/wall-sources/mlfsm-birkholz-14_hydro-s4.log", SRC,
     "5b79e427a9804fd28f5b727836eb9e9de07838d62f2da00714469be640601bc5", "frame log"),
    ("birkholz/14_hydro mlfsm 5", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/wall-sources/mlfsm-birkholz-14_hydro-s5.log", SRC,
     "6d630ad773df826996cf1496281c9b05440952041873761e54e6045a7ab78931", "frame log"),
    ("birkholz/10_ene pygsm-de 0", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/wall-sources/pygsm-de-birkholz-10_ene-s0.log", SRC,
     "5a69fd786ba693fd8db1264283a58d0170e5e319ef3ece6fd735b50f8d5e5bd7", "frame log"),
    ("birkholz/10_ene pygsm-de 1", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/wall-sources/pygsm-de-birkholz-10_ene-s1.log", SRC,
     "362205c30d389be3ba5e32e3424cea229181a8e7f814b4c57df57a2746369d6b", "frame log"),
    ("birkholz/10_ene pygsm-de 2", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/wall-sources/pygsm-de-birkholz-10_ene-s2.log", SRC,
     "4ae67ff0bf53f72ff6b6dda29847e2136667189c81b5df6a299cc5cf6f49993a", "frame log"),
    ("birkholz/10_ene pygsm-de 3", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/wall-sources/pygsm-de-birkholz-10_ene-s3.log", SRC,
     "9bcd92f955bd716c40e6bb8e5457b25a3478ebb162995b06dbf620981ec26707", "frame log"),
    ("birkholz/10_ene pygsm-de 4", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/wall-sources/pygsm-de-birkholz-10_ene-s4.log", SRC,
     "571f69edea09f743cd44276a35397dbf392f29c3bdbfabffbf26a00d7abfc0fa", "frame log"),
    ("birkholz/10_ene pygsm-de 5", "unrecovered", "timeout: full wall above 600 s", RULING,
     "h2h/wall-sources/pygsm-de-birkholz-10_ene-s5.log", SRC,
     "053dff48e1fba49f1fdd73dfc4e598a877ff5879ae515170a7506775d84396e9", "frame log"),
)


class ResultLogWrite(Exception):
    """A rescore tried to open a result log for writing."""


def _is_result_log(path: Path) -> bool:
    name = path.name
    return name.endswith(".json") or name.endswith(".original") or name.endswith(".log")


def write_overlay(path: Path, rows: list[tuple[str, str, str, str]]) -> None:
    """Write the overlay file. A result log path is refused."""
    if _is_result_log(path) or path.name != OVERLAY_NAME:
        raise ResultLogWrite(path)
    lines = ["\t".join(COLUMNS)]
    for row in rows:
        if len(row) != len(COLUMNS):
            raise ValueError("overlay row does not match the columns")
        lines.append("\t".join(row))
    path.write_text("\n".join(lines) + "\n")


def load_overlay(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        found = {}
        for row in reader:
            found[row["cell"]] = row
    return found


def verdict_for(cell: str, path: Path) -> dict[str, str]:
    """Read one overlay row. This does not open a result log."""
    return load_overlay(path)[cell]


def main() -> int:
    destination = Path(__file__).resolve().parent / OVERLAY_NAME
    write_overlay(destination, list(ROWS))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
