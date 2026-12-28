"""Recorded pyGSM double-ended string panel campaign."""

from __future__ import annotations

from pathlib import Path

ENGINE = "recorded-string-pygsm-de"


def available() -> str | None:
    """None: the campaign names its own interpreter in the cell file."""
    return None


def run(
    root: Path,
    problem_name: str,
    template_name: str,
    *,
    output: Path,
    workers: int = 1,
    work: Path | None = None,
    limit: int = 0,
    reaction: str | None = None,
    seed: int | None = None,
    cell: Path | None = None,
) -> dict:
    from optbench.engines.recorded.campaign import run as run_recorded

    return run_recorded(
        root,
        problem_name,
        template_name,
        output=output,
        workers=workers,
        work=work,
        limit=limit,
        reaction=reaction,
        seed=seed,
        cell=cell,
        engine=ENGINE,
    )
