"""One in-process search per competitor, timed from engine-ready to return."""
from __future__ import annotations

import shutil
import traceback
from pathlib import Path

import numpy as np

from optbench.engines.molecular.protocol import (
    FMAX_EV_A,
    WALL_S,
    CountingCalculator,
    WallBudget,
    atomic_fmax,
    campaign_accepted,
    force_deadline,
    index_one_report,
    DISPLACEMENT_SIGMA_A,
    midpoint,
    pin_one_thread,
    seeded_displacement,
)


def _attach(atoms, base, charge: int, spin: int) -> CountingCalculator:
    counter = CountingCalculator(base)
    atoms.info.update({"charge": charge, "spin": spin})
    atoms.calc = counter.calc
    return counter


def _recorded_on(atoms, counter) -> bool:
    """True when the calculator result was produced on this geometry.

    A missing geometry record keeps the stored result. pysisyphus evaluates
    dimer endpoints through the same calculator, and that result is not the
    center being scored.
    """
    results = getattr(counter.calc, "results", None) or {}
    if "forces" not in results:
        return False
    cached = getattr(counter.calc, "atoms", None)
    if cached is None:
        return True
    cached_positions = np.asarray(cached.get_positions(), dtype=float)
    positions = np.asarray(atoms.get_positions(), dtype=float)
    return (
        cached_positions.shape == positions.shape
        and np.allclose(cached_positions, positions, rtol=0.0, atol=1e-8)
    )


def _finish(panel, atoms, counter, search_calls, wall, stopped, stop_reason, **extra):
    """Index-one check only when the protocol force is already met.

    The Hessian is outside ``search_calls`` and outside the search timer.
    A force result recorded on another geometry is recalculated first, and
    that recalculation counts as a validation call.
    """
    before = counter.n_calls
    if not _recorded_on(atoms, counter):
        atoms.get_forces()
    forces = counter.calc.results.get("forces")
    if forces is None:
        atoms.get_forces()
        forces = counter.calc.results["forces"]
    fmax = atomic_fmax(forces)
    report = None
    if fmax < FMAX_EV_A:
        report = index_one_report(atoms)
        stopped = True
        fmax = report["max_force_eV_per_A"]
    validation_calls = counter.n_calls - before
    accepted = False
    if report is not None:
        accepted = campaign_accepted(panel, report, True)
    row = {
        "accepted": bool(accepted),
        "optimizer_stopped": bool(stopped),
        "stop_reason": stop_reason,
        "wall_s": round(float(wall), 6),
        "force_calls": int(search_calls),
        "validation_calls": int(validation_calls),
        "fmax_eV_A": None if fmax is None else float(fmax),
        "n_imaginary": None if report is None else report["n_imaginary"],
        "n_unresolved": None if report is None else report["n_unresolved_vibrational_modes"],
    }
    row.update(extra)
    return row


def _failed(exc, wall, calls, **extra):
    row = {
        "accepted": False,
        "optimizer_stopped": False,
        "stop_reason": f"{type(exc).__name__}: {exc}",
        "wall_s": None if wall is None else round(float(wall), 6),
        "force_calls": None if calls is None else int(calls),
        "validation_calls": 0,
        "fmax_eV_A": None,
        "n_imaginary": None,
        "n_unresolved": None,
        "traceback": traceback.format_exc(),
    }
    row.update(extra)
    return row


def run_sella(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    """Sella has no seed argument. Its eigensolver draws ``np.random.normal``.

    The reference runner seeds NumPy's global generator. This arm does that
    with the cell seed and leaves the midpoint unperturbed, which is the
    ``sella_mid`` start.
    """
    from sella import Sella

    atoms = midpoint(reactant, product)
    atoms.set_positions(
        atoms.get_positions() + seeded_displacement(atoms.positions.shape, seed),
        apply_constraint=False,
    )
    counter = _attach(atoms, base, charge, spin)
    np.random.seed(int(seed))
    note = (
        "numpy global seed before Sella; midpoint plus the "
        f"{DISPLACEMENT_SIGMA_A} A seeded displacement"
    )
    try:
        with WallBudget(WALL_S) as clock:
            opt = Sella(
                atoms,
                restart=None,
                logfile=str(work / "sella.log"),
                trajectory=None,
                master=None,
                delta0=0.1,
                sigma_inc=1.15,
                sigma_dec=0.65,
                rho_dec=5.0,
                rho_inc=1.035,
                order=1,
                eig=True,
                eta=0.0001,
                method="prfo",
                gamma=0.1,
                threepoint=False,
                constraints=None,
                constraints_tol=1e-05,
                v0=None,
                internal=True,
                append_trajectory=False,
                rs="mis",
                nsteps_per_diag=3,
                diag_every_n=None,
                hessian_progress=False,
                hessian_function=None,
                optimize_cell=False,
                cell_mask=None,
                exp_cell_factor=None,
                scalar_pressure=0.0,
                smax=None,
                allow_fragments=False,
                niggli=False,
                refine_initial_hessian=False,
                save_hessian=None,
                exact_geodesic=True,
                max_cpu_threads=1,
                hessian_delta=0.0001,
            )
            stopped = bool(opt.run(fmax=FMAX_EV_A, steps=100000))
        return _finish(
            panel, atoms, counter, counter.n_calls, clock.elapsed, stopped,
            "sella fmax" if stopped else "sella steps",
            geometry_note=note, library="sella",
        )
    except TimeoutError as exc:
        return _failed(exc, WALL_S, counter.n_calls, geometry_note=note, library="sella")
    except Exception as exc:
        elapsed = getattr(locals().get("clock", None), "elapsed", None)
        return _failed(exc, elapsed, counter.n_calls, geometry_note=note, library="sella")


def run_ase_dimer(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    """ASE dimer exposes ``random_seed``. The start is the unperturbed midpoint."""
    from ase.mep.dimer import DimerControl, MinModeAtoms, MinModeTranslate

    from ase.parallel import world

    atoms = midpoint(reactant, product)
    counter = _attach(atoms, base, charge, spin)
    note = (
        "ASE MinModeAtoms random_seed; gauss_std is the "
        f"{DISPLACEMENT_SIGMA_A} A start displacement"
    )
    try:
        with WallBudget(WALL_S) as clock:
            with DimerControl(
                logfile=str(work / "dimer.log"),
                eigenmode_logfile=None,
                comm=world,
                eigenmode_method="dimer",
                f_rot_min=0.1,
                f_rot_max=1.00,
                max_num_rot=1,
                trial_angle=float(np.pi / 4.0),
                trial_trans_step=0.001,
                maximum_translation=0.1,
                cg_translation=True,
                use_central_forces=True,
                dimer_separation=0.0001,
                initial_eigenmode_method="displacement",
                extrapolate_forces=False,
                displacement_method="gauss",
                gauss_std=DISPLACEMENT_SIGMA_A,
                order=1,
                mask=None,
                displacement_center=None,
                displacement_radius=None,
                number_of_displacement_atoms=None,
            ) as control:
                mode = MinModeAtoms(
                    atoms,
                    control,
                    eigenmodes=None,
                    random_seed=int(seed),
                    comm=world,
                )
                mode.displace(
                    displacement_vector=None,
                    mask=None,
                    method="gauss",
                    displacement_center=None,
                    radius=None,
                    number_of_atoms=None,
                    gauss_std=DISPLACEMENT_SIGMA_A,
                    mic=False,
                    log=True,
                )
                with MinModeTranslate(
                    mode,
                    logfile=str(work / "dimer_opt.log"),
                    trajectory=None,
                ) as opt:
                    stopped = bool(opt.run(fmax=FMAX_EV_A, steps=100000))
                atoms = mode.atoms
                atoms.calc = counter.calc
        return _finish(
            panel, atoms, counter, counter.n_calls, clock.elapsed, stopped,
            "ase dimer fmax" if stopped else "ase dimer steps",
            geometry_note=note, library="ase",
        )
    except TimeoutError as exc:
        return _failed(exc, WALL_S, counter.n_calls, geometry_note=note, library="ase")
    except Exception as exc:
        elapsed = getattr(locals().get("clock", None), "elapsed", None)
        return _failed(exc, elapsed, counter.n_calls, geometry_note=note, library="ase")


def _ev_a_per_ha_bohr() -> float:
    from pysisyphus.constants import AU2EV, BOHR2ANG

    return float(AU2EV) / float(BOHR2ANG)


class _TrueForce:
    """pysisyphus calculator that remembers the true atomic force norm."""

    def __init__(self, ase_calc, charge, spin):
        from pysisyphus.calculators.Calculator import Calculator

        outer = self

        class Bridge(Calculator):
            def __init__(self):
                super().__init__(charge=charge, mult=spin, pal=1, check_mem=False)
                self.record = {}

            def get_energy(self, atoms, coords, **kwargs):
                return self.get_forces(atoms, coords, **kwargs)

            def get_forces(self, atoms, coords, **kwargs):
                from ase import Atoms

                coords = np.asarray(coords, dtype=float)
                positions = coords.reshape(-1, 3) * _b2a()
                symbols = [str(symbol).capitalize() for symbol in atoms]
                probe = Atoms(
                    symbols=symbols,
                    positions=positions,
                    cell=[0.0, 0.0, 0.0],
                    pbc=[False, False, False],
                )
                probe.info.update({"charge": charge, "spin": spin})
                probe.calc = ase_calc
                energy = float(probe.get_potential_energy())
                forces = np.asarray(probe.get_forces(), dtype=float)
                key = tuple(np.round(coords, 6))
                self.record[key] = atomic_fmax(forces)
                scale = _ev_a_per_ha_bohr()
                return {
                    "energy": energy / (scale * _b2a()),
                    "forces": (forces / scale).reshape(-1),
                }

        self.calc = Bridge()
        self._outer = outer

    def fmax_at(self, coords) -> float | None:
        key = tuple(np.round(np.asarray(coords, dtype=float), 6))
        return self.calc.record.get(key)


def _b2a() -> float:
    from pysisyphus.constants import BOHR2ANG

    return float(BOHR2ANG)


def _protocol_stop(optimizer, bridge: _TrueForce):
    """Replace the component-wise Hartree/Bohr test with the atomic norm."""
    original = optimizer.check_convergence

    def check_convergence(*args, **kwargs):
        library_ok, info = original(*args, **kwargs)
        measured = bridge.fmax_at(optimizer.geometry.coords)
        if measured is not None and measured < FMAX_EV_A:
            return True, info
        return library_ok, info

    optimizer.check_convergence = check_convergence


def _pysis_geometry(atoms, bridge: _TrueForce):
    from pysisyphus.Geometry import Geometry

    coords = atoms.get_positions().reshape(-1) / _b2a()
    geom = Geometry(
        atoms.get_chemical_symbols(),
        coords,
        fragments=None,
        coord_type="cart",
        coord_kwargs=None,
        isotopes=None,
        freeze_atoms=None,
        remove_com=False,
        remove_centroid=False,
        comment="",
        name="",
    )
    geom.set_calculator(bridge.calc)
    return geom


def _pysis_optimizer_options() -> dict:
    """The pysisyphus Optimizer options the arms do not otherwise name."""
    import logging

    return {
        "min_step_norm": 1e-08,
        "assert_min_step": True,
        "rms_force": None,
        "rms_force_only": False,
        "force_only": False,
        "converge_to_geom_rms_thresh": 0.05,
        "align": False,
        "align_factor": 1.0,
        "dump_restart": False,
        "print_every": 1,
        "dump_ascii": False,
        "prefix": "",
        "reparam_thresh": 0.001,
        "reparam_check_rms": True,
        "reparam_when": "after",
        "overachieve_factor": 0.0,
        "check_eigval_structure": False,
        "restart_info": None,
        "check_coord_diffs": True,
        "coord_diff_thresh": 0.01,
        "fragments": None,
        "monitor_frag_dists": 0,
        "h5_fn": "optimization.h5",
        "h5_group_name": "opt",
        "image_opt_kwargs": None,
        "logging_level": logging.INFO,
    }


def _pysis_common(note, library):
    return {"geometry_note": note, "library": library,
            "threshold_note": (
                "pysisyphus 1.0.0 thresh is a named set and max(|force|) is the "
                "maximum absolute Cartesian component in Hartree/Bohr. The stop "
                "used here is the maximum atomic force norm at 0.0514 eV/A, "
                "checked on the true Cartesian forces. Coordinates are Cartesian "
                "because internal-coordinate forces are not that norm."
            )}


def run_pysis_prfo(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    """P-RFO has no seed. The midpoint is shifted by ``seeded_displacement``."""
    from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer

    atoms = midpoint(reactant, product)
    atoms.set_positions(
        atoms.get_positions() + seeded_displacement(atoms.positions.shape, seed),
        apply_constraint=False,
    )
    counter = CountingCalculator(base)
    bridge = _TrueForce(counter.calc, charge, spin)
    note = "midpoint plus seeded_displacement; P-RFO exposes no seed"
    extra = _pysis_common(note, "pysisyphus")
    try:
        geom = _pysis_geometry(atoms, bridge)
        with WallBudget(WALL_S) as clock:
            opt = RSPRFOptimizer(
                geom,
                roots=None,
                root=0,
                hessian_ref=None,
                rx_modes=None,
                prim_coord=None,
                rx_coords=None,
                hessian_init="calc",
                hessian_update="bofill",
                hessian_recalc_reset=True,
                max_micro_cycles=50,
                trust_radius=0.3,
                trust_max=0.5,
                augment_bonds=False,
                min_line_search=False,
                max_line_search=False,
                assert_neg_eigval=False,
                thresh="gau_vtight",
                max_force_only=True,
                max_cycles=100000,
                out_dir=str(work),
                dump=False,
                **_pysis_optimizer_options(),
            )
            _protocol_stop(opt, bridge)
            opt.run()
            stopped = bool(opt.is_converged)
        final = atoms.copy()
        final.set_positions(geom.coords.reshape(-1, 3) * _b2a(), apply_constraint=False)
        final.calc = counter.calc
        return _finish(
            panel, final, counter, counter.n_calls, clock.elapsed, stopped,
            "protocol fmax" if stopped else "pysisyphus return",
            **extra,
        )
    except TimeoutError as exc:
        return _failed(exc, WALL_S, counter.n_calls, **extra)
    except Exception as exc:
        elapsed = getattr(locals().get("clock", None), "elapsed", None)
        return _failed(exc, elapsed, counter.n_calls, **extra)


def run_pysis_dimer(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    """pysisyphus dimer takes ``seed`` and applies it to NumPy's global RNG."""
    from pysisyphus.calculators.Dimer import Dimer
    from pysisyphus.optimizers.LBFGS import LBFGS

    atoms = midpoint(reactant, product)
    atoms.set_positions(
        atoms.get_positions() + seeded_displacement(atoms.positions.shape, seed),
        apply_constraint=False,
    )
    counter = CountingCalculator(base)
    bridge = _TrueForce(counter.calc, charge, spin)
    note = (
        "pysisyphus Dimer seed; midpoint plus the "
        f"{DISPLACEMENT_SIGMA_A} A seeded displacement"
    )
    extra = _pysis_common(note, "pysisyphus")
    try:
        dimer = Dimer(
            bridge.calc,
            N_raw=None,
            length=0.0189,
            rotation_max_cycles=15,
            rotation_method="fourier",
            rotation_thresh=0.0001,
            rotation_tol=1,
            rotation_max_element=0.001,
            rotation_interpolate=True,
            rotation_disable=False,
            rotation_disable_pos_curv=True,
            rotation_remove_trans=True,
            trans_force_f_perp=True,
            bonds=None,
            N_hessian=None,
            bias_rotation=False,
            bias_translation=False,
            bias_gaussian_dot=0.1,
            seed=int(seed),
            write_orientations=False,
            forward_hessian=True,
        )
        geom = _pysis_geometry(atoms, bridge)
        geom.set_calculator(dimer)
        with WallBudget(WALL_S) as clock:
            opt = LBFGS(
                geom,
                keep_last=7,
                beta=1,
                max_step=0.2,
                double_damp=True,
                gamma_mult=False,
                line_search=False,
                mu_reg=None,
                max_mu_reg_adaptions=10,
                control_step=True,
                thresh="gau_vtight",
                max_force_only=True,
                max_cycles=100000,
                out_dir=str(work),
                dump=False,
                **_pysis_optimizer_options(),
            )
            _protocol_stop(opt, bridge)
            opt.run()
            stopped = bool(opt.is_converged)
        final = atoms.copy()
        final.set_positions(geom.coords.reshape(-1, 3) * _b2a(), apply_constraint=False)
        final.calc = counter.calc
        return _finish(
            panel, final, counter, counter.n_calls, clock.elapsed, stopped,
            "protocol fmax" if stopped else "pysisyphus dimer return",
            **extra,
        )
    except TimeoutError as exc:
        return _failed(exc, WALL_S, counter.n_calls, **extra)
    except Exception as exc:
        elapsed = getattr(locals().get("clock", None), "elapsed", None)
        return _failed(exc, elapsed, counter.n_calls, **extra)


def _ha_bohr(fmax_ev_a: float) -> float:
    from ase import units

    return float(fmax_ev_a) * float(units.Bohr) / float(units.Hartree)


def _geometric_ts_params(work: Path):
    from geometric.params import OptParams

    # gmax is the maximum per-atom Cartesian gradient norm in Hartree/Bohr
    # (geometric.optimize.Optimizer.calcGradNorm). The other four criteria
    # are also required. They are set loose so the protocol force is the stop.
    return OptParams(
        transition=True,
        irc=False,
        irc_direction="both",
        meci=False,
        enforce=0.0,
        epsilon=1e-5,
        check=0,
        verbose=False,
        trust=0.01,
        tmax=0.03,
        tmin=1.0e-4,
        usedmax=False,
        write_cart_hess=None,
        qdata=False,
        bothre=0.6,
        hessian="first",
        bigchem=False,
        frequency=True,
        thermo=[300.0, 1.0],
        wigner=0,
        ignore_modes=0,
        reset=False,
        subfrctor=1,
        maxiter=100000,
        convergence_gmax=_ha_bohr(FMAX_EV_A),
        convergence_grms=1.0e3,
        convergence_energy=1.0e3,
        convergence_drms=1.0e3,
        convergence_dmax=1.0e3,
        xyzout=str(work / "geometric_ts.xyz"),
    )


def run_geometric_ts(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    """geomeTRIC's TS optimizer has no seed. The midpoint is perturbed."""
    from geometric.ase_engine import EngineASE
    from geometric.internal import DelocalizedInternalCoordinates
    from geometric.molecule import Molecule
    from geometric.nifty import ang2bohr
    from geometric.optimize import Optimize

    atoms = midpoint(reactant, product)
    atoms.set_positions(
        atoms.get_positions() + seeded_displacement(atoms.positions.shape, seed),
        apply_constraint=False,
    )
    counter = _attach(atoms, base, charge, spin)
    note = (
        "midpoint plus seeded_displacement; geomeTRIC TS has no seed. "
        "convergence_gmax is the maximum atomic gradient norm in Hartree/Bohr "
        "and is set to 0.0514 eV/A. energy, grms, drms and dmax are set to "
        "1e3 so they do not bind; the library otherwise requires all five."
    )
    xyz = work / "start.xyz"
    _write_xyz(xyz, atoms)
    try:
        molecule = Molecule(fnm=str(xyz), ftype="xyz", top=None, ttype=None)
        molecule.build_topology(force_bonds=True, bond_order=0.0, metal_bo_factor=0.5)
        engine = EngineASE(molecule, calculator=counter.calc)
        engine.ase_atoms.set_cell([0.0, 0.0, 0.0], scale_atoms=False, apply_constraint=False)
        engine.ase_atoms.set_pbc([False, False, False])
        engine.ase_atoms.info.update({"charge": charge, "spin": spin})
        internals = DelocalizedInternalCoordinates(
            molecule,
            imagenr=0,
            build=True,
            connect=False,
            addcart=False,
            constraints=None,
            cvals=None,
            rigid=False,
            remove_tr=False,
            cart_only=False,
            conmethod=0,
            connect_isolated=True,
        )
        coords = molecule.xyzs[0].flatten() * ang2bohr
        with WallBudget(WALL_S) as clock:
            Optimize(
                coords, molecule, internals, engine, str(work / "geometric_ts"),
                _geometric_ts_params(work), print_info=False,
            )
        final = engine.ase_atoms.copy()
        final.calc = counter.calc
        return _finish(
            panel, final, counter, counter.n_calls, clock.elapsed, True,
            "geometric gmax",
            geometry_note=note, library="geometric",
        )
    except TimeoutError as exc:
        return _failed(exc, WALL_S, counter.n_calls, geometry_note=note, library="geometric")
    except Exception as exc:
        from geometric.errors import GeomOptNotConvergedError

        elapsed = getattr(locals().get("clock", None), "elapsed", None)
        if isinstance(exc, GeomOptNotConvergedError) and "engine" in locals():
            final = engine.ase_atoms.copy()
            final.calc = counter.calc
            return _finish(
                panel, final, counter, counter.n_calls, elapsed or 0.0, False,
                f"geometric did not converge: {exc}",
                geometry_note=note, library="geometric",
            )
        return _failed(exc, elapsed, counter.n_calls, geometry_note=note, library="geometric")


def _write_xyz(path: Path, atoms, comment: str = "") -> None:
    symbols = atoms.get_chemical_symbols()
    positions = atoms.get_positions()
    lines = [str(len(symbols)), comment]
    for symbol, (x, y, z) in zip(symbols, positions):
        lines.append(f"{symbol} {x:.10f} {y:.10f} {z:.10f}")
    path.write_text("\n".join(lines) + "\n")


def _write_band(path: Path, frames) -> None:
    chunks = []
    for index, frame in enumerate(frames):
        symbols = frame.get_chemical_symbols()
        lines = [str(len(symbols)), f"image {index}"]
        for symbol, (x, y, z) in zip(symbols, frame.get_positions()):
            lines.append(f"{symbol} {x:.10f} {y:.10f} {z:.10f}")
        chunks.append("\n".join(lines))
    path.write_text("\n".join(chunks) + "\n")


class _SvdRetry(Exception):
    def __init__(self, call_args: tuple, call_kwargs: dict):
        super().__init__(call_args)
        self.call_args = call_args
        self.call_kwargs = call_kwargs


def _call_without_ht_dumps(action):
    # geomeTRIC 1.1.1 writes HT.v_*.txt from the bare except around invert_svd.
    real = np.savetxt

    def savetxt(fname, *args, **kwargs):
        if Path(str(fname)).name.startswith("HT.v_"):
            return None
        return real(fname, *args, **kwargs)

    np.savetxt = savetxt
    try:
        return action()
    finally:
        np.savetxt = real


def _trust_step_until_the_wall(step_module, neb_module, step_original, neb_original):
    def invoke(original, args, kwargs):
        while True:
            force_deadline.check()

            def again(*retry_args, **retry_kwargs):
                raise _SvdRetry(retry_args, retry_kwargs)

            step_module.get_delta_prime_trm = again
            try:
                return _call_without_ht_dumps(
                    lambda current_args=args, current_kwargs=kwargs: original(
                        *current_args, **current_kwargs
                    )
                )
            except _SvdRetry as retry:
                args = retry.call_args
                kwargs = retry.call_kwargs
            finally:
                step_module.get_delta_prime_trm = step_call
                neb_module.get_delta_prime_trm = neb_call

    def step_call(*args, **kwargs):
        return invoke(step_original, args, kwargs)

    def neb_call(*args, **kwargs):
        return invoke(neb_original, args, kwargs)

    step_module.get_delta_prime_trm = step_call
    neb_module.get_delta_prime_trm = neb_call


def _search_clocks(clock) -> dict:
    """Monotonic and realtime length of the search, even after a timeout.

    The wall is the monotonic clock. A realtime excess is a frozen machine,
    not stepping. Chain-file mtimes are realtime.
    """
    if clock is None or getattr(clock, "elapsed", None) is None:
        return {}
    return {
        "search_elapsed_s": round(float(clock.elapsed), 6),
        "search_realtime_s": round(float(clock.elapsed_realtime), 6),
    }


def run_geometric_neb(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    """geomeTRIC 1.1 NEB. Its stop is an RMS gradient in eV/A, not atomic fmax.

    The band is the Cartesian interpolation of the endpoints. Internal images
    are shifted by ``seeded_displacement`` because the NEB exposes no seed.
    ``OptimizeChain`` returns the band it stepped, and that band is scored.
    ``maxg`` is the library RMS threshold. It is not set to 0.0514.
    """
    pin_one_thread()
    from geometric.ase_engine import EngineASE
    from geometric.molecule import Molecule
    from geometric.neb import ElasticBand, OptimizeChain
    from geometric.params import NEBParams

    n_images = 11
    frames = []
    displacement = seeded_displacement(reactant.positions.shape, seed)
    for image in range(n_images):
        weight = image / (n_images - 1)
        frame = reactant.copy()
        frame.set_positions(
            (1.0 - weight) * reactant.get_positions() + weight * product.get_positions(),
            apply_constraint=False,
        )
        if 0 < image < n_images - 1:
            frame.set_positions(frame.get_positions() + displacement, apply_constraint=False)
        frames.append(frame)
    counter = CountingCalculator(base)
    for frame in frames:
        frame.info.update({"charge": charge, "spin": spin})
    note = (
        "geomeTRIC NEB maxg is the maximum over images of the RMS Cartesian "
        "gradient in eV/A, set to 0.05, and avgg is set to 0.025. "
        "Neither is the maximum atomic force norm. "
        "The cycle cap neb_maxcyc is 100000 so the 600 s wall budget ends the search. "
        "Plain, guess, spring, climb, trust and history options are set explicitly. "
        "Internal images of a "
        f"{n_images}-image Cartesian band were shifted by seeded_displacement. "
        "Success is the protocol index-one check on the highest-energy image "
        "of the chain that OptimizeChain returns."
    )
    band_path = work / "band.xyz"
    _write_band(band_path, frames)
    # A rerun in the same seed directory would otherwise keep the chain
    # files of the earlier attempt, and the chain-file span mixes both runs.
    neb_tmp = work / "neb_tmp"
    if neb_tmp.exists():
        shutil.rmtree(neb_tmp)
    for stale in (work / "neb.tsClimb.xyz", work / "neb_chain.xyz"):
        stale.unlink(missing_ok=True)
    try:
        molecule = Molecule(fnm=str(band_path), ftype="xyz", top=None, ttype=None)
        molecule.build_topology(force_bonds=True, bond_order=0.0, metal_bo_factor=0.5)
        engine = EngineASE(molecule, calculator=counter.calc)
        engine.ase_atoms.set_cell([0.0, 0.0, 0.0], scale_atoms=False, apply_constraint=False)
        engine.ase_atoms.set_pbc([False, False, False])
        engine.ase_atoms.info.update({"charge": charge, "spin": spin})
        # geomeTRIC 1.1.1 defaults, named so the run does not inherit them.
        # neb_maxcyc is the chain cap. Acceptance stays the atomic 0.0514 eV/A check.
        params = NEBParams(
            images=n_images,
            plain=0,
            maxg=0.05,
            avgg=0.025,
            guessk=0.05,
            guessw=0.1,
            nebk=1.0,
            neb_history=1,
            neb_maxcyc=100000,
            climb=0.5,
            ncimg=1,
            optep=False,
            align=True,
            epsilon=1e-5,
            verbose=False,
            trust=0.1,
            tmax=0.3,
            tmin=1.2e-3,
            skip=False,
            bigchem=False,
            prefix=str(work / "neb"),
            xyzout=str(work / "neb_chain.xyz"),
        )
        chain = ElasticBand(
            molecule,
            engine=engine,
            tmpdir=str(work / "neb_tmp"),
            params=params,
            coords=None,
            plain=params.plain,
        )

        def _stop_at_the_wall(_chain):
            # A stored energy skips the calculator, and this callback still runs.
            force_deadline.check()

        # geomeTRIC 1.1.1 catches every error from invert_svd and retries that step.
        # SIGALRM is raised inside that handler, so this search leaves the alarm off.
        import geometric.neb as geometric_neb
        import geometric.step as geometric_step

        step_delta = geometric_step.get_delta_prime_trm
        neb_delta = geometric_neb.get_delta_prime_trm
        real_internal = geometric_neb.ElasticBand.CalcInternalStep

        def _internal_at_the_wall(self, *args, **kwargs):
            force_deadline.check()
            return real_internal(self, *args, **kwargs)

        geometric_neb.ElasticBand.CalcInternalStep = _internal_at_the_wall
        _trust_step_until_the_wall(geometric_step, geometric_neb, step_delta, neb_delta)
        try:
            with WallBudget(WALL_S, alarm=False) as clock:
                # OptimizeChain rebinds its chain argument. The returned object is the stepped band.
                chain, _opt_cycle = OptimizeChain(
                    chain, engine, params, save_callback=_stop_at_the_wall
                )
        finally:
            geometric_step.get_delta_prime_trm = step_delta
            geometric_neb.get_delta_prime_trm = neb_delta
            geometric_neb.ElasticBand.CalcInternalStep = real_internal
        library_converged = (
            float(chain.maxg) < float(params.maxg)
            and float(chain.avgg) < float(params.avgg)
        )
        from geometric.nifty import bohr2ang

        search_calls = counter.n_calls
        energies = []
        chosen = None
        for structure in chain.Structures[1:-1]:
            probe = reactant.copy()
            probe.set_positions(
                np.asarray(structure.get_cartesians(), dtype=float).reshape(-1, 3) * bohr2ang,
                apply_constraint=False,
            )
            probe.calc = counter.calc
            energies.append(float(probe.get_potential_energy()))
            if chosen is None or energies[-1] >= max(energies):
                chosen = probe
        cached = getattr(counter.calc, "results", None)
        if isinstance(cached, dict):
            cached.clear()
        chosen.get_forces()
        return _finish(
            panel, chosen, counter, search_calls, clock.elapsed, library_converged,
            "geometric neb rms gradient" if library_converged else "geometric neb cycle cap",
            geometry_note=note, library="geometric", **_search_clocks(clock),
        )
    except TimeoutError as exc:
        return _failed(
            exc, WALL_S, counter.n_calls, geometry_note=note, library="geometric",
            **_search_clocks(locals().get("clock")),
        )
    except Exception as exc:
        elapsed = getattr(locals().get("clock", None), "elapsed", None)
        calls = counter.n_calls if "counter" in locals() else None
        return _failed(
            exc, elapsed, calls, geometry_note=note, library="geometric",
            **_search_clocks(locals().get("clock")),
        )


RUNNERS = {
    "sella": run_sella,
    "ase_dimer": run_ase_dimer,
    "pysis_prfo": run_pysis_prfo,
    "pysis_dimer": run_pysis_dimer,
    "geometric_ts": run_geometric_ts,
    "geometric_neb": run_geometric_neb,
}
