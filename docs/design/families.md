# Method families

A ranked row keys on one code, one version, and one stock method or preset; we report each distinct combination separately.
The version is the recorded version string.
A develop pin keeps the short commit in that string, so the label is
`eOn (develop 500350d9) · Lanczos improved`.
A release is `TSASE (1.0) · CI-NEB`.
If two rows share a label and tuning word, the label appends the library build or differing setting.
A label that is still shared names the asv run.
When that run is also shared, the rows take a series number.
Method families separate two methods of one code or two versions of one
method into distinct rows, using the same key for archived scores.

The third key is the method when the row names one, and the preset when
the row names a preset. A `method` value that is a parameter record is
not that key. The algorithm name is used instead. Transition State Atomic Simulation Environment (TSASE) records `CI-NEB` and `NEB` as two methods.
A preset-keyed code uses the same rule: anneal 0.11.1 would rank
`communicating` and `recommended` separately, and Global Minima (GMIN) would rank `bh`
and `bhpt` separately, when a row records those tokens. This tree's GMIN
archive rows are split by the algorithm string they do record
(basin-hopping, linear temperature basin-paving, and the symmetrisation
variants). Those strings are the method key.

## Families

The family comes from the method string. The problem suite acts as the
fallback whenever the string omits a family.

| Id | Title | What sorts here |
| --- | --- | --- |
| `band` | Band / Nudged Elastic Band (NEB) | NEB, CI-NEB, energy-weighted CI-NEB, doubly nudged CI-NEB, OCI-NEB, Image-Dependent Pair Potential (IDPP) and S-IDPP CI-NEB |
| `min-mode` | Minimum mode | dimer, Lanczos, Lanczos improved, rotation-skip dimer, lowest-eigenvector searches |
| `single-ended` | Single-ended saddle | P-RFO, RS-I-RFO, Sella saddle search, pARTn, SoftSaddle |
| `connect` | Connect / double-ended | Doubly Nudged Elastic Band (DNEB) followed by hybrid eigenvector-following, and other non-band connect drivers |
| `global` | Basin hopping / global | basin-hopping, basin-paving, minima hopping, Ab Initio Random Structure Searching (AIRSS) |
| `minimize` | Minimizers | L-BFGS, Fast Inertial Relaxation Engine (FIRE), CG, steepest descent, Newton, dogleg, and the other local minimizers |

Sella used as a minimizer stays in `minimize`. A band that climbs an
image stays in `band`, including doubly nudged CI-NEB and OCI-NEB.
Dimer and Lanczos stay in `min-mode` when they are started from a pair.

## LJ38 two-step eOn rows

We group the eight stock eOn develop `500350d9` rows on `lj38_2ts_separation` by family below:

| Algorithm | Family | Template |
| --- | --- | --- |
| Lanczos improved | Minimum mode | `eon-client/de-2ts-500350d9-lanczos-improved` |
| Lanczos | Minimum mode | `eon-client/de-2ts-500350d9-lanczos` |
| dimer | Minimum mode | `eon-client/de-2ts-500350d9-dimer` |
| energy-weighted CI-NEB | Band / NEB | `eon/develop-500350d9-de-2ts-ew` |
| CI-NEB lj/cut | Band / NEB | `eon-client/de-2ts-500350d9-ci-neb` |
| CI-NEB ljcluster | Band / NEB | `eon/develop-500350d9-de-2ts` |
| doubly nudged CI-NEB | Band / NEB | `eon-client/de-2ts-500350d9-ci-swdneb` |
| OCI-NEB | Band / NEB | `eon/develop-500350d9-de-2ts-oci` |

We report `CI-NEB lj/cut` (unshifted cutoff 40) and `CI-NEB ljcluster` (shifted cutoff 15) as separate methods.

## Hessian columns

`Hessians` is the mean analytic Hessian count on the recorded starts.
No problem file defines a finite-difference multiplier. `FD calls` is
that count times the coordinate count: one force call per coordinate,
the forward-difference equivalent, so one full Hessian is 3N calls.
A method that calls no analytic Hessian shows 0 and 0. The coordinate
count is the problem's Cartesian size (`optbench.families.COORDINATES`,
or `atoms` / `mobile_atoms` on the problem). When the size is unknown
and the count is positive, `FD calls` is left blank.
