"""One molecular cell inside the OptBench child process."""

from __future__ import annotations

import json
import sys
from pathlib import Path


def runner(arm: str):
    from optbench.engines.molecular import arms

    table = {
        "sella": arms.run_sella,
        "ase_dimer": arms.run_ase_dimer,
        "pysis_prfo": arms.run_pysis_prfo,
        "pysis_dimer": arms.run_pysis_dimer,
        "geometric_ts": arms.run_geometric_ts,
        "geometric_neb": arms.run_geometric_neb,
    }
    if arm in table:
        return table[arm]
    if arm == "gpridge":
        from optbench.engines.molecular.gpridge_arm import run_gpridge

        return run_gpridge
    if arm == "catlearn":
        from optbench.engines.molecular.catlearn_arm import run_catlearn

        return run_catlearn
    if arm == "optim":
        from optbench.engines.molecular.optim_arm import run_optim

        return run_optim
    if arm == "eon_neb":
        from optbench.engines.molecular.eon_arm import run_eon_neb

        return run_eon_neb
    if arm == "eon_dimer":
        from optbench.engines.molecular.eon_arm import run_eon_dimer

        return run_eon_dimer
    raise ValueError(f"unknown molecular arm {arm}")


def main(argv: list[str]) -> int:
    from optbench.engines.molecular.inputs import endpoints
    from optbench.engines.molecular.potential import UmaPackageCalculator
    from optbench.engines.molecular.protocol import pin_one_thread

    job = json.loads(Path(argv[1]).read_text(encoding="utf-8"))
    pin_one_thread()
    reaction = job["reaction"]
    reactant, product = endpoints(reaction)
    base = UmaPackageCalculator(
        Path(job["package"]), int(reaction["charge"]), int(reaction["spin"])
    )
    work = Path(job["work"])
    row = runner(str(job["arm"]))(
        reactant,
        product,
        base,
        int(reaction["charge"]),
        int(reaction["spin"]),
        int(job["seed"]),
        work,
        str(reaction["panel"]),
    )
    (work / "row.json").write_text(json.dumps(row, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
