# /// script
# requires-python = ">=3.11"
# dependencies = ["readcon-chemfiles"]
# ///
"""Stage the Birkholz-Schlegel set for the endpoint matrix.

The deposit ships, per system, a two-frame ``initial.xyz`` holding the
reactant then the product, a ``ts.xyz`` reference, and ``chg``/``mult``.
This emits what the matrix consumes: ``<label>/{reactant,product}.con``
endpoints, a census carrying charge and spin, and one xyz per label for
the AOTI exporter to trace on.

Conversion goes through ``readcon-chemfiles`` rather than a general
structure library. readcon is what ``gprn`` reads con with, so writing
the endpoints with anything else means the writer and the reader are
different implementations of the same format, and a disagreement between
them shows up as physics rather than as a parse error. chemfiles brings
the xyz side, so one dependency covers both ends.

The con files carry a 25 Angstrom cell. The zero cell that the Baker
endpoint files use belongs to a pipeline that never hands the geometry
straight to a potential.

The geometry handed to the exporter is the reference transition state,
not an endpoint. A package traces the neighbour graph at one geometry
and is valid while the search stays inside it, so tracing at the saddle
keeps the whole path inside the graph the package was built for.
"""

import argparse
import json
import pathlib
import shutil
import sys

import readcon as rc

# Must equal the molecular_box the packages are traced at: the
# exporter sets its cutoff at 0.4*L from the box, so endpoints
# written in a different box are read against a different graph.
# 11_grignard spans 24.1 A, which a 25 A box does not clear.
CELL = 30.0


def _boxed_centered(frame):
    """A copy of the molecule centered in a CELL cube.

    The cell is fixed at construction (ConFrame takes cell and angles as
    its first arguments and exposes them read-only), so the frame is
    rebuilt rather than mutated. Atoms are shifted onto the box centre
    first; a molecule sitting at the origin corner of a 25 A box is not
    the same input as one in the middle of it.
    """
    xs = [a.x for a in frame.atoms]
    ys = [a.y for a in frame.atoms]
    zs = [a.z for a in frame.atoms]
    dx = CELL / 2.0 - (min(xs) + max(xs)) / 2.0
    dy = CELL / 2.0 - (min(ys) + max(ys)) / 2.0
    dz = CELL / 2.0 - (min(zs) + max(zs)) / 2.0
    for a in frame.atoms:
        a.x += dx
        a.y += dy
        a.z += dz
    return rc.ConFrame([CELL, CELL, CELL], [90.0, 90.0, 90.0], frame.atoms)


def stage_one(src: pathlib.Path, endpoints: pathlib.Path,
              geom_dir: pathlib.Path) -> dict:
    n = rc.read_chemfiles_nsteps(str(src / "initial.xyz"))
    if n != 2:
        raise ValueError(f"expected 2 frames in initial.xyz, got {n}")
    reactant = rc.read_chemfiles_nth(str(src / "initial.xyz"), 0)
    product = rc.read_chemfiles_nth(str(src / "initial.xyz"), 1)
    ts = rc.read_chemfiles_first(str(src / "ts.xyz"))

    charge = int((src / "chg").read_text().strip())
    spin = int((src / "mult").read_text().strip())

    cell = endpoints / src.name
    cell.mkdir(parents=True, exist_ok=True)
    for frame, name in ((reactant, "reactant.con"), (product, "product.con"),
                        (ts, "ts.con")):
        _boxed_centered(frame).write_con(str(cell / name))
    # Unboxed reference kept for structural comparison against a saddle.
    shutil.copyfile(src / "ts.xyz", cell / "ts_reference.xyz")

    geom_dir.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src / "ts.xyz", geom_dir / f"{src.name}.xyz")

    return {"label": src.name, "charge": charge, "spin": spin,
            "natoms": len(ts.atoms),
            "formula": ts.composition_formula,
            "source": f"birkholz/{src.name}/ts.xyz"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=pathlib.Path, required=True,
                    help="vendored bench_data/birkholz")
    ap.add_argument("--endpoints", type=pathlib.Path, required=True)
    ap.add_argument("--geom-dir", type=pathlib.Path, required=True)
    ap.add_argument("--census", type=pathlib.Path, required=True)
    a = ap.parse_args()

    systems = sorted(p for p in a.src.iterdir()
                     if p.is_dir() and (p / "initial.xyz").exists())
    if not systems:
        print(f"no systems under {a.src}", file=sys.stderr)
        return 1

    rows = []
    for s in systems:
        try:
            rows.append(stage_one(s, a.endpoints, a.geom_dir))
        except Exception as exc:
            print(f"  {s.name}: FAILED {type(exc).__name__}: {exc}",
                  file=sys.stderr)

    a.census.parent.mkdir(parents=True, exist_ok=True)
    a.census.write_text(json.dumps(
        {"n_systems": len(rows), "set": "birkholz-schlegel",
         "reference_level": "wB97X-V/def2-TZVP",
         "provenance": "doi:10.5281/zenodo.12735424 (MIT); set from "
                       "doi:10.1002/jcc.23910",
         "systems": rows}, indent=1) + "\n")

    for r in rows:
        print("  %-22s natoms=%-3d charge=%-3d spin=%d"
              % (r["label"], r["natoms"], r["charge"], r["spin"]))
    widest = max(rows, key=lambda r: r["natoms"])
    print(f"staged {len(rows)} of {len(systems)}; largest {widest['label']} "
          f"({widest['natoms']} atoms) -- check molecular_box covers it")
    return 0 if len(rows) == len(systems) else 1


if __name__ == "__main__":
    raise SystemExit(main())
