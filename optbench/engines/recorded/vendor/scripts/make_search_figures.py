# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "rgpycrumbs @ git+https://github.com/HaoZeke/rgpycrumbs@e86d455651eb7eaa28a8b9d7b3fa058a805dc92b",
#   "click>=8.1",
# ]
# ///
"""Draw the figures of a campaign record and write a manifest of what drew them.

A record is a campaign tree ``<record>/<set>/<cell>/result.json`` with the
band and saddle artifacts beside it (``scripts/launch_native_campaign.py``
writes it). This step runs the ``rgpycrumbs surrogate`` commands:

- per cell with a band: ``plt-band`` and ``plt-history``;
- per cell with a dimer run: ``plt-dimer``;
- per record: ``plt-campaign`` (calls, pass matrix, wall time);
- with ``--against RECORD``: ``plt-history --against`` for each cell label
  both records hold, which is the view that shows where one run spent calls
  the other did not.

Figures go to ``<record>/figures/`` (``cells/<set>/<cell>/`` and
``campaign/``) and ``<record>/figures/manifest.json`` lists, for every
command, the argument vector, the SHA-256 of its inputs, of its outputs and
the tool versions the figure itself records. A record is not modified
anywhere else.

    uv run --script scripts/make_search_figures.py --record results/clean-3ad8e8eb2-baker
    uv run --script scripts/make_search_figures.py --record results/clean-2087ed3c7b-baker \
        --against results/clean-3ad8e8eb2-baker --baseline "ASE ML-NEB=baselines/mlneb.json"

Pins. ``rgpycrumbs`` is pinned above to a commit, and its commands pin
``chemparseplot`` to a commit in their own inline metadata. Both are replaced
by version ranges (``rgpycrumbs>=1.12``, ``chemparseplot>=1.12``) once those
releases carry ``rgpycrumbs surrogate`` and ``chemparseplot.plot.surrogate``.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import click

MANIFEST = "manifest.json"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_result(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return {}


def plan(record: Path, out: Path, against: Path | None, baselines: dict, fmt: str):
    """Return ``[(name, argv, skipped_reason)]`` for the record.

    Each ``argv`` is the ``rgpycrumbs surrogate`` argument vector. A cell
    without the artifact a command needs is listed with a reason instead of
    a command, so the manifest says what was not drawn and why.
    """
    steps = []
    for res in sorted(record.glob("*/*/result.json")):
        cell = res.parent
        label = f"{cell.parent.name}/{cell.name}"
        prefix = out / "cells" / cell.parent.name / cell.name / cell.name
        result = read_result(res)
        if (cell / "band" / "band.h5").is_file() and (cell / "band" / "gprn.log").is_file():
            steps.append((f"{label} band", ["plt-band", str(cell), "-o", str(prefix), "--format", fmt], None))
            steps.append((f"{label} history", ["plt-history", str(cell), "-o", str(prefix), "--format", fmt], None))
            other = against / cell.parent.name / cell.name if against else None
            if other is not None and (other / "band" / "gprn.log").is_file():
                steps.append((
                    f"{label} comparison",
                    ["plt-history", str(cell), "--against", str(other),
                     "--label", record.name, "--against-label", against.name,
                     "-o", str(prefix) + "-vs-" + against.name, "--format", fmt],
                    None,
                ))
        else:
            steps.append((f"{label} band", None, f"no band/band.h5 and band/gprn.log (status {result.get('status', 'unknown')})"))
        if result.get("method") == "gprd":
            if (cell / "saddle" / "mlflow.run.json").is_file() and (record / "mlruns").is_dir():
                steps.append((f"{label} dimer", ["plt-dimer", str(cell), "-o", str(prefix), "--format", fmt], None))
            else:
                steps.append((f"{label} dimer", None, "no saddle/mlflow.run.json or record/mlruns"))
    campaign = ["plt-campaign", str(record), "-o", str(out / "campaign" / record.name), "--format", fmt]
    for name, path in baselines.items():
        campaign += ["--baseline", f"{name}={path}"]
    steps.append(("campaign", campaign, None) if any(True for _ in record.glob("*/*/result.json"))
                 else ("campaign", None, "no <set>/<cell>/result.json"))
    return steps


def run_step(argv: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "rgpycrumbs.cli", "surrogate", *argv],
        capture_output=True, text=True, check=False,
    )


def collect(out: Path, stdout: str) -> list[dict]:
    """Outputs a command printed: file, sha256 and the provenance it embeds."""
    found = []
    for line in stdout.splitlines():
        figure = Path(line.strip())
        side = figure.with_name(figure.name + ".provenance.json")
        if not (figure.is_file() and side.is_file()):
            continue
        prov = json.loads(side.read_text())
        found.append({
            "file": str(figure.relative_to(out)),
            "sha256": sha256(figure),
            "inputs": prov["inputs"],
            "tools": prov["tools"],
        })
    return found


@click.command()
@click.option("--record", required=True, type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--out", type=click.Path(path_type=Path), default=None,
              help="Figure directory; default <record>/figures.")
@click.option("--against", type=click.Path(exists=True, file_okay=False, path_type=Path), default=None,
              help="A second record to compare cells with.")
@click.option("--baseline", "baselines", multiple=True,
              help="NAME=FILE comparison method for the campaign figure (JSON {label: calls}).")
@click.option("--format", "fmt", type=click.Choice(["png", "pdf", "svg"]), default="png", show_default=True)
@click.option("--dry-run", is_flag=True, help="Print the commands and exit.")
def main(record: Path, out: Path | None, against: Path | None, baselines: tuple[str, ...], fmt: str, dry_run: bool):
    """Draw every figure of RECORD and write figures/manifest.json."""
    out = out or record / "figures"
    base = {}
    for item in baselines:
        name, sep, path = item.partition("=")
        if not sep:
            raise click.BadParameter(f"{item!r}: expected NAME=FILE")
        base[name] = Path(path)
    steps = plan(record, out, against, base, fmt)
    if dry_run:
        for name, argv, why in steps:
            click.echo(f"{name}: " + (" ".join(["rgpycrumbs", "surrogate", *argv]) if argv else f"skip ({why})"))
        return
    out.mkdir(parents=True, exist_ok=True)
    entries, failed = [], 0
    for name, argv, why in steps:
        if argv is None:
            entries.append({"name": name, "skipped": why})
            continue
        proc = run_step(argv)
        entry = {"name": name, "argv": ["rgpycrumbs", "surrogate", *argv], "returncode": proc.returncode}
        if proc.returncode:
            failed += 1
            entry["stderr_tail"] = proc.stderr.strip().splitlines()[-5:]
        else:
            entry["outputs"] = collect(out, proc.stdout)
        entries.append(entry)
        click.echo(f"{'ok  ' if not proc.returncode else 'FAIL'} {name}")
    campaign = record / "campaign.json"
    manifest = {
        "record": record.name,
        "campaign_json_sha256": sha256(campaign) if campaign.is_file() else None,
        "against": against.name if against else None,
        "steps": entries,
    }
    (out / MANIFEST).write_text(json.dumps(manifest, indent=1, sort_keys=True) + "\n")
    click.echo(f"{sum('outputs' in e for e in entries)} commands drawn, "
               f"{sum('skipped' in e for e in entries)} skipped, {failed} failed -> {out / MANIFEST}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
