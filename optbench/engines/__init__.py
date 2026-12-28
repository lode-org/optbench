"""Runner table for saddle-search and kMC codes.

A template ``engine`` string selects a module in this package. The module
exposes ``ENGINE``, ``available``, and ``run``. ``available`` returns
``None`` when a search can start, and a reason when it cannot. ``run``
writes the campaign files or raises that reason. No row is invented.
A module may also expose ``build_stamp``. It returns the ``wales_sha256``
and ``wales_svnrev`` of the build, ``plan`` returns them as ``wales``, and
the asv classes keep them in each record.

Adding a code is three pieces: a module here, a pin in
``codes/registry.toml``, and templates under ``templates/``. The list in
this package is the codes named for this lane. It is not a closed survey.
"""

from __future__ import annotations

from . import (
    compass_search,
    dlfind_search,
    lammps_min,
    molecular_ase_dimer,
    molecular_catlearn,
    molecular_eon_dimer,
    molecular_eon_neb,
    molecular_geometric_neb,
    molecular_geometric_ts,
    molecular_gpridge,
    molecular_optim,
    molecular_pysis_dimer,
    molecular_pysis_prfo,
    molecular_sella,
    optim_search,
    partn,
    pykmc_search,
    pysis_search,
    tsase_search,
    recorded_string_mlfsm,
    recorded_string_fsm,
    recorded_string_pygsm_de,
    recorded_string_pygsm_se,
    recorded_endpoint_matrix,
    recorded_native_boards,
    recorded_public_baselines,
    recorded_birkholz_dimer,
    recorded_classical_baselines,
    recorded_ase_cineb,
    recorded_hermes_h2h,
    recorded_hermes_uma,
    recorded_fsm_guess,
    recorded_slate_thread_scaling,
    recorded_t1x_perturb,
    recorded_band_replay,
)

_MODULES = (
    partn,
    tsase_search,
    optim_search,
    pykmc_search,
    lammps_min,
    dlfind_search,
    compass_search,
    pysis_search,
    molecular_gpridge,
    molecular_catlearn,
    molecular_optim,
    molecular_eon_neb,
    molecular_eon_dimer,
    molecular_sella,
    molecular_ase_dimer,
    molecular_pysis_prfo,
    molecular_pysis_dimer,
    molecular_geometric_ts,
    molecular_geometric_neb,
    recorded_string_mlfsm,
    recorded_string_fsm,
    recorded_string_pygsm_de,
    recorded_string_pygsm_se,
    recorded_endpoint_matrix,
    recorded_native_boards,
    recorded_public_baselines,
    recorded_birkholz_dimer,
    recorded_classical_baselines,
    recorded_ase_cineb,
    recorded_hermes_h2h,
    recorded_hermes_uma,
    recorded_fsm_guess,
    recorded_slate_thread_scaling,
    recorded_t1x_perturb,
    recorded_band_replay,
)
ENGINES = {module.ENGINE: module for module in _MODULES}


def find(engine: str):
    """The module for ``engine``, or ``None`` when this table does not own it."""
    return ENGINES.get(engine)


def reasons() -> dict[str, str | None]:
    """``available`` for every engine in the table."""
    return {name: module.available() for name, module in ENGINES.items()}
