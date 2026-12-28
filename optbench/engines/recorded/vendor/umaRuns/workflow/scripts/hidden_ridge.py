#!/usr/bin/env python3
"""Detect barriers a converged band skipped between two measured images.

A segment whose measured tangential forces point into it from both ends
contains a stationary point of the energy along the chord. The cubic Hermite
interpolant through the two endpoint energies and tangential derivatives
estimates that interior maximum; an estimate above the highest image says the
climbing image does not sit on the path's maximum. Everything is measured on
the band; no surrogate and no tuned constant enter.
"""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np


def converged_images(band_h5):
    images = []
    with h5py.File(band_h5, "r") as archive:
        if "converged" not in archive:
            return images
        group = archive["converged"]
        for key in sorted(group, key=int):
            item = group[key]
            energy = float(np.asarray(item["energy"]).ravel()[0]) if "energy" in item else np.nan
            gradient = np.asarray(item["gradient"]).ravel() if "gradient" in item else None
            images.append((np.asarray(item["positions"]).ravel(), energy, gradient))
    return images


def hermite_interior_maximum(e0, d0, e1, d1, length):
    """Interior maximum of the cubic Hermite interpolant on a chord of ``length``."""
    a = 6 * e0 + 3 * length * d0 - 6 * e1 + 3 * length * d1
    b = -6 * e0 - 4 * length * d0 + 6 * e1 - 2 * length * d1
    c = length * d0
    roots = np.roots([a, b, c]) if abs(a) > 0 else (np.array([-c / b]) if abs(b) > 0 else np.array([]))
    best = None
    for t in roots:
        if abs(t.imag) > 1e-12 or not (0.0 < t.real < 1.0):
            continue
        t = t.real
        curvature = 2 * a * t + b
        if curvature >= 0:
            continue
        value = (
            (2 * t**3 - 3 * t**2 + 1) * e0
            + (t**3 - 2 * t**2 + t) * length * d0
            + (-2 * t**3 + 3 * t**2) * e1
            + (t**3 - t**2) * length * d1
        )
        if best is None or value > best[1]:
            best = (t, value)
    return best


def analyze(band_h5):
    images = converged_images(band_h5)
    energies = np.array([e for _, e, _ in images])
    if len(images) < 3 or not np.isfinite(energies).any():
        return {"images": len(images), "hidden_ridge": None}
    ci = int(np.nanargmax(energies))
    e_ci = float(energies[ci])
    ridges = []
    for i in range(len(images) - 1):
        x0, e0, g0 = images[i]
        x1, e1, g1 = images[i + 1]
        if g0 is None or g1 is None or not np.isfinite(e0) or not np.isfinite(e1):
            continue
        chord = x1 - x0
        length = float(np.linalg.norm(chord))
        if length <= 0:
            continue
        tau = chord / length
        d0, d1 = float(g0 @ tau), float(g1 @ tau)
        # Energy rises into the segment from both ends: a maximum lies inside.
        if not (d0 > 0 and d1 < 0):
            continue
        estimate = hermite_interior_maximum(e0, d0, e1, d1, length)
        if estimate is None:
            continue
        t, e_max = estimate
        ridges.append({"segment": i, "position": t, "estimate_eV": e_max,
                       "excess_eV": e_max - e_ci, "endpoint_energies_eV": [e0, e1]})
    hidden = max((r for r in ridges if r["excess_eV"] > 0), key=lambda r: r["excess_eV"], default=None)
    return {"images": len(images), "climbing_image": ci, "climbing_energy_eV": e_ci,
            "interior_maxima": ridges, "hidden_ridge": hidden}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaigns", nargs="+", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    report = {}
    for campaign in args.campaigns:
        for band in sorted(campaign.glob("*/*/band/band.h5")):
            cell = band.parent.parent
            try:
                result = analyze(band)
            except Exception as error:  # noqa: BLE001 - report and continue
                result = {"error": str(error)}
            report[f"{campaign.name}/{cell.name}"] = result
            ridge = result.get("hidden_ridge")
            flag = (f"HIDDEN RIDGE seg={ridge['segment']} excess={ridge['excess_eV']:.3f} eV"
                    if ridge else "-")
            print(f"{campaign.name}/{cell.name}: images={result.get('images')} {flag}")
    if args.json:
        args.json.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
