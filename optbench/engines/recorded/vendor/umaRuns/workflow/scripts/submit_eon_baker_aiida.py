#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "aiida-core>=2.9",
#   "ase",
#   "readcon-chemfiles",
#   "aiida-eon",
# ]
#
# [tool.uv.sources]
# aiida-eon = { path = "/users/home/rog32/Git/Github/HaoZeke/aiida-eon", editable = true }
# ///
"""Submit classical eOn+UMA arms through aiida-eon.

Baker bands, kept distinct:

  plain   nudged elastic band, climbing image off
  cineb   climbing-image NEB (climbing_image_method, ci_mmf off)
  ocineb  OCI-NEB (climbing image and ci_mmf)

``climbing_image_method`` alone is CI-NEB. It does not turn on the
hybrid min-mode walk. The ordinary dimer is a separate arm, ``dimer``,
with ``[Dimer] improved = false``. It is not a Baker band.

The band parameter dict is the one ``eon_classical`` writes into config.ini.
The retained-seed dimer runs through the classical-baseline workflow.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from eon_classical import (  # noqa: E402
    NEB_METHODS,
    MethodError,
    aiida_sections,
)

from aiida import load_profile, orm
from aiida.engine import submit
from aiida.plugins import WorkflowFactory


def con_structure(path: Path, box: float, workdir: Path):
    """Load an eOn .con endpoint as ConData, giving it a real cell.

    The Baker endpoints are molecular and carry a 0 0 0 box. The engine
    substitutes a 25 A diagonal for the potential call, but eOn's own
    band geometry still divides by the singular cell and the
    interpolation comes back NaN, which surfaces as vesin refusing a
    non-finite coordinate. gprn applies the same substitution
    internally, so writing it into the file keeps both drivers on one
    convention rather than papering over it in the potential alone.

    Only the box changes; atoms and headers are carried over through
    readcon, at 17 decimals, so the coordinates round-trip exactly.
    """
    import readcon as rc
    from aiida_eon.data.con import ConData

    frame = rc.read_first_frame(str(path))
    if all(length == 0.0 for length in frame.cell):
        boxed = rc.ConFrame([box, box, box], list(frame.angles), frame.atoms,
                            prebox_header=frame.prebox_header,
                            postbox_header=frame.postbox_header)
        workdir.mkdir(parents=True, exist_ok=True)
        out = workdir / f"{path.parent.name}_{path.name}"
        rc.write_con(str(out), [boxed], precision=17)
        path = out
    return ConData(file=str(path.resolve()))


def _sections(method, model, charge, spin, engine, images, fmax, maxit):
    try:
        return aiida_sections(
            method, model=model, engine=engine, charge=charge, spin=spin,
            images=images, fmax=fmax, max_iterations=maxit, max_move=0.1,
            spring=5.0, k_min=0.5, k_max=5.0, task="omol", seed=706253457,
        )
    except MethodError as error:
        raise SystemExit(str(error)) from error


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--endpoints-dir", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--model-template",
                    default="uma-s-1p1-omol-{label}.elja.pt2")
    ap.add_argument("--engine-path", required=True)
    ap.add_argument("--code", default="eonclient-uma")
    ap.add_argument("--images", type=int, default=18)
    ap.add_argument("--converged-force", type=float, default=0.0514221)
    ap.add_argument("--max-iterations", type=int, default=1000)
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--spin", type=int, default=1)
    ap.add_argument("--walltime", type=int, default=3600)
    ap.add_argument("--box", type=float, default=25.0,
                    help="Cell edge written into cell-less molecular .con "
                         "endpoints; must match the packages' molecular box.")
    ap.add_argument("--staging", type=Path,
                    default=Path.home() / ".cache/eon-baker-endpoints")
    ap.add_argument("--partition", default="any_cpu",
                    help="Slurm partition; the cluster has no default.")
    ap.add_argument("--labels", nargs="*", default=None)
    ap.add_argument("--arms", nargs="*", choices=NEB_METHODS,
                    default=["plain", "cineb", "ocineb"],
                    help="Baker band methods")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    load_profile()
    code = orm.load_code(args.code)

    labels = args.labels or sorted(
        d.name for d in args.endpoints_dir.iterdir()
        if d.is_dir() and (d / "reactant.con").exists()
    )

    options = {
        "resources": {"num_machines": 1, "num_mpiprocs_per_machine": 1},
        "max_wallclock_seconds": args.walltime,
        "withmpi": False,
        # This cluster defines no default partition, so sbatch refuses a
        # job that does not name one.
        "queue_name": args.partition,
    }

    submitted = []
    for label in labels:
        endpoints = args.endpoints_dir / label
        model = args.model_dir / args.model_template.format(label=label)
        if not model.exists():
            raise SystemExit(
                f"{label}: no package at {model}. A missing package is a "
                "setup error, not a cell to drop -- skipping it silently "
                "is how a label vanishes from the comparison unnoticed."
            )
        reactant = con_structure(endpoints / "reactant.con", args.box,
                                 args.staging)
        product = con_structure(endpoints / "product.con", args.box,
                                args.staging)

        for arm in args.arms:
            params = _sections(arm, model, args.charge, args.spin,
                               args.engine_path, args.images,
                               args.converged_force, args.max_iterations)
            if arm in NEB_METHODS:
                builder = WorkflowFactory("eon.neb").get_builder()
                builder.calc.reactant = reactant
                builder.calc.product = product
            else:
                raise SystemExit(f"unknown arm {arm}")
            builder.calc.code = code
            builder.calc.metadata.options = options
            builder.parameters = orm.Dict(dict=params)
            builder.metadata.label = f"{label}:eon_{arm}"

            if args.dry_run:
                print(f"DRY {label} {arm}", flush=True)
                continue
            node = submit(builder)
            submitted.append((label, arm, node.pk))
            print(f"SUBMIT {label} {arm} pk={node.pk}", flush=True)

    print(f"DONE submitted={len(submitted)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
