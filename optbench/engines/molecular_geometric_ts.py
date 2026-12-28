"""geomeTRIC 1.1.1 transition-state optimizer on the Baker-Chan and Birkholz-Schlegel reactions."""

from __future__ import annotations

from pathlib import Path

from optbench.engines.molecular.availability import reason

ENGINE = "molecular-geometric-ts"
ARM = "geometric_ts"


def available() -> str | None:
    """None when geomeTRIC 1.1.1 transition-state optimizer can start, else the missing piece."""
    return reason(ARM)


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
) -> dict:
    from optbench.campaign import load_template
    from optbench.engines.molecular.campaign import run as run_molecular

    template = load_template(Path(root), template_name)
    if (template.get("molecular") or {}).get("arm") != ARM:
        raise ValueError(f"{template_name} is not the {ARM} arm")
    return run_molecular(
        root,
        problem_name,
        template_name,
        output=output,
        workers=workers,
        work=work,
        limit=limit,
        reaction=reaction,
        seed=seed,
    )
