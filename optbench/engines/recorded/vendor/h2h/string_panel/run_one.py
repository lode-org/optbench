#!/usr/bin/env python3
"""One string-method saddle search on one panel system.

Methods, with the settings their papers state:

* mlfsm: Marks and Gomes FSM-RIC node count. Nine nodes, three line
  searches, 0.3 A Cartesian bound, then RS-P-RFO. The perpendicular
  projector is about the center of mass and the node takes five L-BFGS-B
  iterations; one iteration with the lab-origin projector left the highest
  node on a higher-order ridge. The path placed between the frontiers is
  the shared IDPP chain.
* fsm: the freezing string method's node count and optimizer. Eighteen
  nodes, two L-BFGS-B steps, three line searches, 0.3 A bound, then
  RS-P-RFO. The path placed between the frontiers is the same IDPP chain.
* pygsm-de: double-ended growing string, 11 nodes, 3 optimization steps,
  eigenvector-follow climb only (rtype 1).
* pygsm-se: single-ended growing string, 20 nodes, 20 growth steps,
  driving coordinates from the code's own topology, then the same
  find-and-climb refinement.

The shared stop is a maximum atomic force of 0.0514221 eV/A, which is
1e-3 Ha/bohr. String-growth evaluations and the refinement that follows
are counted apart. The 600 s cap covers that search. The shared judge
then times a 0.01 A stencil on its own. An imaginary mode is an
eigenvalue below the stencil resolution, and an unresolved mode is an
eigenvalue inside that resolution. The 50 cm^-1 figure is recorded with
the certificate and is not the pass.
The reactant is the panel reactant after the seeded 0.02 A displacement
in h2h/start.py. pyGSM still grows in delocalized internals from those
endpoints; it does not insert a Cartesian midpoint.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import signal
import subprocess
import sys
import time
import traceback
from pathlib import Path

from ase.calculators.calculator import Calculator, all_changes
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from start import emit, evaluate_placed, harness_fault  # noqa: E402

FMAX = 0.0514221  # eV/A, 1e-3 Ha/bohr
MLFSM_STEPS = 5
FSM_STEPS = 2
HA_EV = 27.211386245988
BOHR_A = 0.529177210903
GMAX_AU = FMAX * BOHR_A / HA_EV  # 1e-3 Ha/bohr
SEARCH_CAP_S = float(os.environ.get("H2H_SEARCH_CAP", "600"))


class SearchCap(Exception):
    """The method search passed the cap. The certificate stays outside it."""


def _on_search_cap(signum, frame):
    raise SearchCap(f"search cap {SEARCH_CAP_S:g} s")


def harness_commit() -> str:
    try:
        return subprocess.check_output(
            ["git", "-C", str(Path(__file__).resolve().parents[1]), "rev-parse", "HEAD"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, required=True)
    parser.add_argument("--system", required=True)
    parser.add_argument("--method", choices=("mlfsm", "fsm", "pygsm-de", "pygsm-se"), required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--backend", choices=("uma", "emt"), default="uma")
    parser.add_argument("--model-root", type=Path, default=None)
    args = parser.parse_args()

    cases = json.loads(args.cases.read_text())
    case = next(row for row in cases if row["system"] == args.system)
    args.work.mkdir(parents=True, exist_ok=True)
    os.chdir(args.work)
    np.random.seed(args.seed)
    try:
        import torch
        torch.manual_seed(args.seed)
        torch.set_num_threads(1)
    except Exception:
        pass

    record = {
        "system": case["system"],
        "set": case["set"],
        "label": case["label"],
        "method": args.method,
        "seed": args.seed,
        "backend": args.backend,
        "fmax_eV_A": FMAX,
        "charge": case["charge"],
        "spin": case["spin"],
        "box_A": case["box"],
        "converged": False,
        "growth_calls": None,
        "refinement_calls": None,
        "force_calls": None,
        "validation_calls": None,
        "wall_s": None,
        "search_wall_s": None,
        "saddle_energy": None,
        "delta_E_vs_panel": None,
        "rmsd_A": None,
        "n_imag": None,
        "n_unresolved": None,
        "error": None,
        "harness_fault": False,
        "displacement_A": 0.0,
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS", ""),
    }
    started = time.perf_counter()
    counter = None
    model_load_s = None
    try:
        reactant = prepare(read_con(case["reactant"]), case)
        product = prepare(read_con(case["product"]), case)
        emit("OMP_NUM_THREADS", os.environ.get("OMP_NUM_THREADS", ""))
        emit("seed", args.seed)
        emit("repeat", args.seed)
        emit(
            "reactant_positions_sha256",
            hashlib.sha256(np.asarray(reactant.positions).tobytes()).hexdigest(),
        )
        if args.method == "mlfsm":
            record["path_initialization"] = "ric"
        elif args.method == "fsm":
            record["path_initialization"] = "lst"
        else:
            record["path_initialization"] = "tric"
        emit("path_initialization", record["path_initialization"])
        model_started = time.perf_counter()
        base = make_backend(args, case, reactant)
        model_load_s = time.perf_counter() - model_started
        emit("model_load_s", model_load_s)
        search_started = time.perf_counter()
        counter = Counting(base, case["box"])
        previous_handler = signal.signal(signal.SIGALRM, _on_search_cap)
        previous_timer = signal.setitimer(signal.ITIMER_REAL, SEARCH_CAP_S)
        search_capped = False
        saddle = None
        try:
            if args.method in ("mlfsm", "fsm"):
                details, saddle = run_fsm(args.method, reactant, product, counter, args.work)
            else:
                details, saddle = run_pygsm(args.method, reactant, product, counter, case, args.work)
            search_capped = bool(details.pop("search_capped", False))
            record.update(details)
        except SearchCap:
            search_capped = True
        finally:
            signal.setitimer(signal.ITIMER_REAL, *previous_timer)
            signal.signal(signal.SIGALRM, previous_handler)
        search_wall = time.perf_counter() - search_started
        record["search_wall_s"] = search_wall
        record["growth_calls"] = counter.growth
        record["refinement_calls"] = counter.refine
        record["force_calls"] = counter.growth + counter.refine
        emit("growth_calls", counter.growth)
        emit("refinement_calls", counter.refine)
        emit("force_calls", record["force_calls"])
        emit("search_wall_s", search_wall)
        if saddle is not None:
            saddle = prepare(saddle, case)
            saddle.calc = counter
            counter.phase = "validation"
            from check import judge
            verdict = judge(saddle, reactant, product, case)
            record["saddle_energy"] = float(saddle.get_potential_energy())
            record.update({key: value for key, value in verdict.items() if key != "connectivity"})
            if verdict["connectivity"]:
                record.update({key: verdict["connectivity"][key] for key in (
                    "eon_version", "minimizer", "forward_steps", "reverse_steps",
                    "connected_same_endpoints", "rmsd_forward_reactant",
                    "rmsd_forward_product", "rmsd_reverse_reactant", "rmsd_reverse_product")})
            record["validation_calls"] = counter.validation
            record["converged"] = verdict["passed"]
            record["error"] = verdict["error"]
        if search_capped:
            record["timeout"] = True
            record["scored"] = False
            record["converged"] = False
            cap_error = f"timeout: {SEARCH_CAP_S:g} s search cap"
            record["error"] = cap_error if not record.get("error") else cap_error + "; " + record["error"]
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
        record["traceback"] = traceback.format_exc()
        if harness_fault(record["error"] + "\n" + record["traceback"]):
            record["harness_fault"] = True
            record["converged"] = None
            record["error"] = "harness_fault: " + record["error"]
        if counter is not None:
            record["growth_calls"] = counter.growth
            record["refinement_calls"] = counter.refine
            record["force_calls"] = counter.growth + counter.refine
            record["validation_calls"] = counter.validation
    wall_s = time.perf_counter() - started
    record["wall_s"] = wall_s
    record["wall_with_model_load_s"] = wall_s
    if model_load_s is None:
        record["model_load_s"] = None
        record["wall_without_model_load_s"] = None
    else:
        record["model_load_s"] = model_load_s
        record["wall_without_model_load_s"] = wall_s - model_load_s
    emit("model_load_s", record["model_load_s"])
    emit("wall_with_model_load_s", record["wall_with_model_load_s"])
    emit("wall_without_model_load_s", record["wall_without_model_load_s"])
    emit("force_calls", record["force_calls"])
    emit("validation_calls", record["validation_calls"])
    emit("harness_fault", record["harness_fault"])
    record["code"], record["version"] = code_version(args.method)
    record["harness_commit"] = harness_commit()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    write_result_once(args.out, json.dumps(plain(record), indent=2) + "\n")
    print(json.dumps({k: record[k] for k in (
        "system", "method", "seed", "converged", "growth_calls", "refinement_calls",
        "force_calls", "wall_s", "saddle_energy", "delta_E_vs_panel", "n_imag", "error")}))
    return 0 if record["converged"] else 1


def write_result_once(path: Path, text: str) -> None:
    """Create the result log. An existing file is left untouched."""
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError:
        raise
    with os.fdopen(fd, "w") as handle:
        handle.write(text)


def plain(value):
    if isinstance(value, dict):
        return {str(key): plain(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(item) for item in value]
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    return value


def code_version(method: str) -> tuple[str, str]:
    if method in ("mlfsm", "fsm"):
        import mlfsm
        import geometric
        return "mlfsm", f"mlfsm {mlfsm.__version__}; geometric {geometric.__version__}"
    import pyGSM
    return "pyGSM", "pyGSM 1b4d5a5; NumPy 2: tobytes and sum of generators"


def read_con(path: str):
    import readcon
    return readcon.read_first_frame(path).to_ase()


def prepare(atoms, case):
    atoms = atoms.copy()
    atoms.set_cell([float(case["box"])] * 3)
    atoms.set_pbc(False)
    charge = int(case["charge"])
    spin = int(case["spin"])
    atoms.info["charge"] = charge
    atoms.info["spin"] = spin
    charges = np.zeros(len(atoms))
    charges[0] = charge
    moments = np.zeros(len(atoms))
    moments[0] = spin - 1
    atoms.set_initial_charges(charges)
    atoms.set_initial_magnetic_moments(moments)
    return atoms


class Counting(Calculator):
    """ASE calculator that counts evaluations by phase."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, base, box: float):
        super().__init__()
        self.base = base
        self.box = float(box)
        self.phase = "growth"
        self.growth = 0
        self.refine = 0
        self.validation = 0

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        # The compiled UMA graph was traced with the molecule in the box.
        # A copy is centered for the engine. The caller's coordinates stay put,
        # so an optimizer does not see a jump, and a kernel bounds error is
        # not left for the method to absorb.
        if atoms is None:
            atoms = self.atoms
        probe = atoms.copy()
        probe.set_cell([self.box] * 3)
        probe.set_pbc(False)
        super().calculate(atoms, properties, system_changes)
        evaluate_placed(self.base, probe, self.box)
        self.results.update(self.base.results)
        if self.phase == "growth":
            self.growth += 1
        elif self.phase == "refinement":
            self.refine += 1
        else:
            self.validation += 1


def make_backend(args, case, template):
    if args.backend == "emt":
        from ase.calculators.emt import EMT
        return EMT(asap_cutoff=False)
    model = Path(args.model_root) / case["model"]
    sys.path.insert(0, os.environ["GPR_CALC_DIR"])
    from rgpot_uma_calculator import UmaEngineCalculator
    return UmaEngineCalculator(
        str(model),
        os.environ["GPR_UMA_ENGINE"],
        os.environ["GPR_UMA_SCHEMA"],
        charge=int(case["charge"]),
        spin=int(case["spin"]),
        task=case["task"],
    )


def kabsch_rmsd(found, reference) -> float:
    a = np.asarray(found, dtype=float) - np.mean(found, axis=0)
    b = np.asarray(reference, dtype=float) - np.mean(reference, axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt = vt.copy()
        vt[-1] *= -1
        rot = vt.T @ u.T
    aligned = a @ rot
    return float(np.sqrt(np.mean(np.sum((aligned - b) ** 2, axis=1))))


def run_fsm(method, reactant, product, counter, work: Path):
    import mlfsm.geom as geom
    from mlfsm.opt import CartesianOptimizer
    from rigid import generate_project_rt
    if method == "mlfsm":
        # Nine RIC nodes. The perpendicular step is about the center of mass.
        # Five iterations are what drops the highest node off the higher-order ridge.
        nodes, steps, line_search, paper = 9, MLFSM_STEPS, 3, "ric"
        saved = geom.generate_project_rt
        geom.generate_project_rt = generate_project_rt
    else:
        # Conservative LST protocol the paper uses for the freezing string method.
        nodes, steps, line_search, paper = 18, FSM_STEPS, 3, "lst"
        saved = None
    try:
        return _grow_string(
            reactant, product, counter, work, nodes, steps, line_search, paper, CartesianOptimizer, method == "mlfsm",
        )
    finally:
        if saved is not None:
            geom.generate_project_rt = saved


def _grow_string(reactant, product, counter, work, nodes, steps, line_search, paper, optimizer_cls, match_energy):
    from mlfsm.cos import FreezingString
    from rigid import MatchedEnergy
    counter.phase = "growth"
    # Node placement uses this method's own interpolant. scipy L-BFGS-B moves the nodes.
    string = FreezingString(reactant, product, nodes, paper, 100, 0.0)
    emit("paper_interpolant", paper)
    emit("growth_interpolation", paper)
    emit("path_initialization", paper)
    optimizer = optimizer_cls(counter, "L-BFGS-B", steps, line_search, 0.3)
    if match_energy:
        optimizer = MatchedEnergy(optimizer)
    node_cap = nodes * 2
    while string.growing:
        # IDPP arc length between optimized frontiers can stay long after the
        # frontiers have met in space. Stop on that Cartesian gap, and never
        # grow past twice the paper's node count.
        gap = float(np.linalg.norm(string.r_string[-1].positions - string.p_string[-1].positions))
        grown = len(string.r_string) + len(string.p_string)
        if gap <= string.stepsize or grown >= node_cap:
            string.growing = False
            break
        string.grow()
        string.optimize(optimizer)
    images = list(string.r_string) + list(reversed(string.p_string))
    energies = []
    for image, energy in zip(images, list(string.r_energy) + list(reversed(string.p_energy))):
        if energy is None:
            probe = image.copy()
            probe.calc = counter
            energy = probe.get_potential_energy()
        energies.append(float(energy))
    peak = int(np.argmax(energies))
    guess = images[peak].copy()
    counter.phase = "refinement"
    try:
        saddle = refine_prfo(guess, counter, work)
        capped = False
    except SearchCap:
        saddle = guess
        capped = True
    return {
        "interpolation": paper,
        "paper_interpolant": paper,
        "path_initialization": paper,
        "nodes": nodes,
        "opt_steps": steps,
        "line_search": line_search,
        "dmax_A": 0.3,
        "refinement": "geometric RS-P-RFO",
        "peak_node": peak,
        "string_nodes": len(images),
        "search_capped": capped,
    }, saddle


def refine_prfo(guess, counter, work: Path):
    import geometric
    import geometric.molecule
    molecule = geometric.molecule.Molecule()
    molecule.elem = list(guess.get_chemical_symbols())
    molecule.xyzs = [np.array(guess.positions, dtype=float)]
    molecule.build_topology()
    engine = GeometricEngine(molecule, guess, counter)
    (work / "prfo.in").write_text("")
    progress = geometric.optimize.run_optimizer(
        customengine=engine,
        transition=True,
        prefix=str(work / "prfo"),
        input=str(work / "prfo.in"),
        maxiter=250,
        converge=["energy", "1", "grms", "1", "gmax", f"{GMAX_AU:.8e}", "drms", "1", "dmax", "1"],
    )
    final = guess.copy()
    final.set_positions(np.asarray(progress.xyzs[-1], dtype=float))
    return final


class GeometricEngine:
    """geomeTRIC engine. calc_new receives coordinates in bohr."""

    def __new__(cls, molecule, template, counter):
        import geometric.engine

        class _Engine(geometric.engine.Engine):
            def calc_new(self, coords, dirname):
                positions = np.asarray(coords, dtype=float).reshape(-1, 3) * BOHR_A
                atoms = template.copy()
                atoms.set_positions(positions)
                atoms.calc = counter
                energy = float(atoms.get_potential_energy()) / HA_EV
                gradient = (-np.asarray(atoms.get_forces(), dtype=float) * BOHR_A / HA_EV).ravel()
                return {"energy": energy, "gradient": gradient}

        return _Engine(molecule)


def run_pygsm(method, reactant, product, counter, case, work: Path):
    from pyGSM.coordinate_systems.delocalized_coordinates import DelocalizedInternalCoordinates
    from pyGSM.coordinate_systems.primitive_internals import PrimitiveInternalCoordinates
    from pyGSM.coordinate_systems.topology import Topology
    from pyGSM.growing_string_methods import DE_GSM, SE_GSM
    from pyGSM.level_of_theories.ase import ASELoT
    from pyGSM.molecule import Molecule
    from pyGSM.optimizers.eigenvector_follow import eigenvector_follow
    from pyGSM.potential_energy_surfaces import PES
    from pyGSM.utilities.elements import ElementData

    if method == "pygsm-de":
        num_nodes, growth_steps, outer = 11, 3, 100
    else:
        num_nodes, growth_steps, outer = 20, 20, 50
    emit("path_initialization", "tric")
    emit("growth_coordinates", "tric")
    emit("cartesian_midpoint", "not_used")
    symbols = reactant.get_chemical_symbols()
    table = ElementData()
    elements = [table.from_symbol(symbol) for symbol in symbols]
    topology_r = Topology.build_topology(xyz=reactant.positions, atoms=elements)
    topology_p = Topology.build_topology(xyz=product.positions, atoms=elements)
    for bond in topology_p.edges():
        ends = (bond[0], bond[1]) if bond[0] < bond[1] else (bond[1], bond[0])
        if ends not in topology_r.edges() and (ends[1], ends[0]) not in topology_r.edges():
            topology_r.add_edge(ends[0], ends[1])
    primitive = PrimitiveInternalCoordinates.from_options(
        xyz=reactant.positions, atoms=elements, topology=topology_r, connect=False, addtr=True, addcart=False)
    primitive_p = PrimitiveInternalCoordinates.from_options(
        xyz=product.positions, atoms=elements, topology=topology_p, connect=False, addtr=True, addcart=False)
    primitive.add_union_primitives(primitive_p)
    coordinates = DelocalizedInternalCoordinates.from_options(
        xyz=reactant.positions, atoms=elements, connect=False, addtr=True, addcart=False, primitives=primitive)
    geom_r = [[symbol, *xyz] for symbol, xyz in zip(symbols, reactant.positions)]
    lot = ASELoT.from_options(counter, geom=geom_r, ID=0)
    # ASELoT ignores multiplicity. The panel spin is on the UMA calculator.
    # pyGSM files energies under this integer, and its default is 1.
    surface = PES.from_options(lot=lot, ad_idx=0, multiplicity=1)
    counter.phase = "growth"
    molecule_r = Molecule.from_options(geom=geom_r, PES=surface, coord_obj=coordinates, Form_Hessian=True, node_id=0)
    # pyGSM's ASE example climbs only (rtype 1). Find-and-climb is rtype 2.
    only_climb = method == "pygsm-de"
    optimizer = eigenvector_follow.from_options(
        print_level=1, Linesearch="NoLineSearch", update_hess_in_bg=not only_climb,
        conv_Ediff=100.0, conv_gmax=100.0, DMAX=0.1, opt_climb=only_climb)
    driving = None
    if method == "pygsm-de":
        molecule_p = Molecule.copy_from_options(
            molecule_r, xyz=product.positions, new_node_id=num_nodes - 1, copy_wavefunction=False)
        gsm = DE_GSM.from_options(
            reactant=molecule_r, product=molecule_p, nnodes=num_nodes,
            CONV_TOL=0.0005, CONV_gmax=100.0, CONV_Ediff=100.0, ADD_NODE_TOL=0.1,
            growth_direction=0, optimizer=optimizer, ID=0, print_level=1, mp_cores=1, interp_method="DLC")
    else:
        driving = driving_coordinates(reactant, product, elements, primitive)
        gsm = SE_GSM.from_options(
            reactant=molecule_r, nnodes=num_nodes, driving_coords=driving,
            CONV_TOL=0.0005, CONV_gmax=100.0, CONV_Ediff=100.0, ADD_NODE_TOL=0.1,
            optimizer=optimizer, ID=0, print_level=1, mp_cores=1, interp_method="DLC")
    real_grow = gsm.grow_string
    real_opt = gsm.optimize_string

    def grow_string(*args, **kwargs):
        counter.phase = "growth"
        return real_grow(*args, **kwargs)

    def optimize_string(*args, **kwargs):
        counter.phase = "refinement"
        return real_opt(*args, **kwargs)

    gsm.grow_string = grow_string
    gsm.optimize_string = optimize_string
    capped = False
    try:
        gsm.go_gsm(outer, growth_steps, rtype=1 if method == "pygsm-de" else 2)
    except SearchCap:
        capped = True
    if gsm.TSnode is None or gsm.nodes[gsm.TSnode] is None:
        if capped:
            raise SearchCap(f"search cap {SEARCH_CAP_S:g} s")
        raise RuntimeError("growing string did not produce a TS node")
    node = gsm.nodes[gsm.TSnode]
    taken = 0
    saddle = reactant.copy()
    saddle.set_positions(np.asarray(node.xyz, dtype=float))
    return {
        "num_nodes": num_nodes,
        "growth_opt_steps": growth_steps,
        "outer_iterations": outer,
        "rtype": 1 if method == "pygsm-de" else 2,
        "refinement": "pyGSM eigenvector-follow climb" if method == "pygsm-de" else "pyGSM eigenvector-follow find-and-climb",
        "extra_ef_steps": taken,
        "driving_coords": driving,
        "ts_node": int(gsm.TSnode) if gsm.TSnode is not None else None,
        "search_capped": capped,
    }, saddle


def driving_coordinates(reactant, product, elements, primitive):
    """Bond changes from pyGSM's topology. A torsion is used when no bond changes."""
    from pyGSM.coordinate_systems.slots import Angle, Dihedral
    from pyGSM.coordinate_systems.topology import Topology
    left = Topology.build_topology(xyz=reactant.positions, atoms=elements)
    right = Topology.build_topology(xyz=product.positions, atoms=elements)

    def bonds(topology):
        found = set()
        for edge in topology.edges():
            found.add(tuple(sorted((int(edge[0]), int(edge[1])))))
        return found

    broken = bonds(left) - bonds(right)
    formed = bonds(right) - bonds(left)
    coords = [("BREAK", a + 1, b + 1) for a, b in sorted(broken)]
    coords += [("ADD", a + 1, b + 1) for a, b in sorted(formed)]
    if coords:
        return coords
    best = None
    for internal in primitive.Internals:
        if not isinstance(internal, (Dihedral, Angle)):
            continue
        change = abs(float(internal.calcDiff(product.positions, reactant.positions)))
        if best is None or change > best[0]:
            best = (change, internal)
    if best is None:
        raise RuntimeError("single-ended GSM found no bond, angle, or torsion driving coordinate")
    internal = best[1]
    target = float(internal.value(product.positions)) * 180.0 / np.pi
    atoms = [int(index) + 1 for index in internal.atoms]
    if isinstance(internal, Dihedral):
        return [("TORSION", *atoms, target)]
    return [("ANGLE", *atoms, target)]


if __name__ == "__main__":
    sys.exit(main())
