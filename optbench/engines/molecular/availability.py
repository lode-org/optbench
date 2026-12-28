"""Whether a molecular arm's published release can be found."""

from __future__ import annotations

import importlib.metadata
import importlib.util

PINS = {
    "sella": (("ase", "3.26.0"), ("sella", "2.6.0")),
    "ase_dimer": (("ase", "3.26.0"),),
    "pysis_prfo": (("ase", "3.26.0"), ("pysisyphus", "1.0.0")),
    "pysis_dimer": (("ase", "3.26.0"), ("pysisyphus", "1.0.0")),
    "geometric_ts": (("ase", "3.26.0"), ("geometric", "1.1.1")),
    "geometric_neb": (("ase", "3.26.0"), ("geometric", "1.1.1")),
    "catlearn": (("ase", "3.26.0"), ("CatLearn", "0.6.2")),
    "gpridge": (("ase", "3.26.0"),),
    "optim": (("ase", "3.26.0"),),
    "eon_neb": (("ase", "3.26.0"),),
    "eon_dimer": (("ase", "3.26.0"),),
}
MODULES = {
    "ase": "ase",
    "sella": "sella",
    "pysisyphus": "pysisyphus",
    "geometric": "geometric",
    "CatLearn": "catlearn",
}


def installed(distribution: str) -> str | None:
    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return None


def reason(arm: str) -> str | None:
    if arm not in PINS:
        return f"unknown molecular arm {arm}"
    missing = []
    for distribution, wanted in PINS[arm]:
        found = installed(distribution)
        if found is None or importlib.util.find_spec(MODULES[distribution]) is None:
            missing.append(f"{distribution} {wanted} is not installed")
        elif found != wanted:
            missing.append(f"{distribution} is {found}, the pin is {wanted}")
    if arm == "gpridge":
        from optbench.engines.molecular.gpridge_arm import locate_gprn

        if locate_gprn() is None:
            missing.append("gprn of GPRidge v1.6.0 is not under GPR_NATIVE_BUILD")
    if arm == "optim":
        from optbench.engines.molecular.optim_arm import find_optim

        if find_optim() is None:
            missing.append("OPTIM with the ASE relay is not OPTIM_BIN")
    if arm in {"eon_neb", "eon_dimer"}:
        from optbench.engines.molecular.eon_arm import eon_client, eon_engine

        if eon_client() is None:
            missing.append("eOn 3.9.0 eonclient is not EON_CLIENT")
        if eon_engine() is None:
            missing.append("the rgpot 3.8.0 UMA engine is not EON_ENGINE")
    return "; ".join(missing) if missing else None
