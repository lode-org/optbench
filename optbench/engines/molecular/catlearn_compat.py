# SPDX-License-Identifier: MIT
"""Shared pieces for the public GP baseline adapters.

Call counting lives on one box shared by calculator copies. Several of
these codes copy the ASE calculator before they evaluate, and a copied
integer counter would drop those calls.
"""
from __future__ import annotations

import copy
import os
from pathlib import Path


# The statements of CatLearn's force loop that store an array of one element in
# a single element, and the same statements with scalars.
CATLEARN_SCALARS = (
    (
        "pos[i] = pos_flatten[index_force] + self.fs",
        "pos[i] = float(pos_flatten[int(np.ravel(index_force)[0])]) + self.fs",
    ),
    (
        "pos[i] = pos_flatten[index_force] - self.fs",
        "pos[i] = float(pos_flatten[int(np.ravel(index_force)[0])]) - self.fs",
    ),
    (
        "gradients[index_force] = gradients_list[i]",
        "gradients[int(np.ravel(index_force)[0])] = float(np.ravel(gradients_list[i])[0])",
    ),
)


def catlearn_scalar_source(text: str) -> str:
    """Squeeze mask indices and finite-difference values to scalars.

    create_mask uses np.argwhere, so each index is a length-1 array, and the
    GP prediction row is a length-1 array. The force loop stores the same
    number either way. NumPy 2.4 and later refuse the arrays.
    """
    for array, scalar in CATLEARN_SCALARS:
        text = text.replace(array, scalar)
    return text


def ensure_catlearn_scalar_indices(root: Path) -> None:
    """Rewrite the force loop in the CatLearn checkout of a campaign."""
    path = Path(root) / "catlearn" / "optimize" / "mlneb.py"
    if not path.is_file():
        return
    text = path.read_text()
    updated = catlearn_scalar_source(text)
    if updated != text:
        path.write_text(updated)


def patch_catlearn_scalars() -> None:
    """Rewrite the force loop of the imported CatLearn. Its files stay as they are."""
    import inspect

    import catlearn.optimize.mlneb as mlneb

    if getattr(mlneb.ASECalc, "_gpridge_scalars", False):
        return
    lines, start = inspect.getsourcelines(mlneb.ASECalc)
    source = catlearn_scalar_source("\n" * (start - 1) + "".join(lines))
    if any(scalar not in source for _, scalar in CATLEARN_SCALARS):
        raise RuntimeError("the force loop of this CatLearn is not the one of 0.6.2")
    exec(compile(source, mlneb.__file__, "exec"), mlneb.__dict__)
    mlneb.ASECalc._gpridge_scalars = True


def patch_catlearn_neb() -> None:
    """Allow CatLearn's surrogate calculator to serve every band image."""
    import ase.mep.neb as nebmod
    import catlearn.optimize.mlneb as mlneb

    if getattr(mlneb.NEB, "_gpridge_single", False):
        return
    original = nebmod.NEB

    def NEB(images, *args, **kwargs):
        named = {
            "k": 0.1,
            "climb": False,
            "parallel": False,
            "remove_rotation_and_translation": False,
            "world": None,
            "method": "aseneb",
            "allow_shared_calculator": True,
            "precon": None,
        }
        named.update(kwargs)
        named["allow_shared_calculator"] = True
        return original(images, *args, **named)

    NEB._gpridge_single = True
    mlneb.NEB = NEB


def patch_catlearn_mask() -> None:
    """create_mask returns argwhere columns. The force loop needs integer indices."""
    import numpy as np
    import catlearn.optimize.constraints as constraints
    import catlearn.optimize.mlneb as mlneb

    if getattr(constraints.create_mask, "_gpridge_ravel", False):
        return
    original = constraints.create_mask

    def create_mask(*args, **kwargs):
        return np.ravel(original(*args, **kwargs))

    create_mask._gpridge_ravel = True
    constraints.create_mask = create_mask
    mlneb.create_mask = create_mask




def alias_legacy_ase() -> None:
    """Expose ase.mep objects under the module names older GP codes import."""
    import sys

    try:
        import ase.mep.neb as neb
    except ImportError:
        neb = None
    else:
        sys.modules.setdefault("ase.neb", neb)
    try:
        import ase.mep.dimer as dimer
    except ImportError:
        dimer = None
    else:
        sys.modules.setdefault("ase.dimer", dimer)
