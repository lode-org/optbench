"""One primary failure class for a start.

The order is fixed, so a start lands in one bin:

1. ``crash``: the optimizer raised, or the record says so.
2. ``divergence``: the record says so, or a coordinate, an energy or a
   force is not finite.
3. ``cap``: the search used the whole force-call budget and did not
   blow up.
4. ``wall``: the search stopped at a time limit while calls remained
   under the force cap.
5. ``duplicate``: the saddle repeats one already kept.
6. ``over_barrier``: the barrier is at or above the problem ceiling.
7. ``disconnected``: the minimized endpoints are not the reactant.
8. ``high_energy``: eOn stopped the saddle search with
   ``Saddle Search Terminated High Energy``.
9. ``wrong_stationary``: the force stop, the Hessian index, the
   energy, or the Kabsch RMSD rejects the point.

A record with no reason and no class is ``cap`` at the budget and
``divergence`` under it.

A success has no class. Every failure stays in the PAR-2 mean. The
class says why it is there. ``FAILURES`` is the four bins an asv track
records; an asv benchmark stores a time stop as ``divergence``.
``CATALOG_FAILURES`` are the misses of a saddle catalog.
"""

from __future__ import annotations

FAILURES = ("crash", "divergence", "cap", "wrong_stationary")
CATALOG_FAILURES = ("duplicate", "over_barrier", "disconnected", "high_energy")
ALL_FAILURES = FAILURES + CATALOG_FAILURES
# Every class a record can carry. ``wall`` is counted apart from the others.
CLASSES = (*ALL_FAILURES, "wall")
HIGH_ENERGY_RESULT = "Saddle Search Terminated High Energy"


def classify_failure(reasons: list[str], result: str | None = None) -> str | None:
    """Primary class, or ``None`` when ``reasons`` is empty and ``result`` is not high energy."""
    high = str(result or "") == HIGH_ENERGY_RESULT or "high_energy" in reasons
    if not reasons and not high:
        return None
    if "crash" in reasons:
        return "crash"
    if "divergence" in reasons:
        return "divergence"
    if "cap" in reasons:
        return "cap"
    if "wall" in reasons or "timeout" in reasons:
        return "wall"
    if "duplicate" in reasons:
        return "duplicate"
    if "barrier" in reasons or "over_barrier" in reasons:
        return "over_barrier"
    if "not_connected" in reasons:
        return "disconnected"
    if high:
        return "high_energy"
    return "wrong_stationary"


def failure_of(record: dict, cap: int | None) -> str | None:
    """Class stored on the record, or inferred when an older row omits it."""
    if record.get("success"):
        label = record.get("failure")
        if label not in (None, "", "none"):
            raise ValueError("a success cannot carry a failure class")
        return None
    reasons = [str(reason) for reason in record.get("reasons") or []]
    result = record.get("result")
    if reasons or result not in (None, ""):
        label = classify_failure(reasons, None if result in (None, "") else str(result))
        if label is not None:
            return label
    label = record.get("failure")
    if label in CLASSES:
        return str(label)
    calls = float(record["force_calls"])
    if cap is not None and calls >= cap:
        return "cap"
    return "divergence"


def failure_tally(records: list[dict], cap: int | None) -> dict[str, int]:
    """Count each class. The counts equal ``nfailed``."""
    counts = {name: 0 for name in CLASSES}
    for record in records:
        label = failure_of(record, cap)
        if label is None:
            continue
        counts[label] += 1
    return counts
