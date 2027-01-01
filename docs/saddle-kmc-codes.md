# Saddle and kMC codes in this lane

Lane list of 2026-10-18. A code is a module in `optbench/engines`, a pin in
`codes/registry.toml`, and a template under `templates/`. `campaign.run`
calls `optbench.engines.find`. `available` reports why a code is unavailable. `run` writes runner campaign files or raises that reason. The score
is the runner force count, keeping a client's own tally off the ranked score.

Pt-island geometries use the Morse potential in `optbench.pes` (`morse_pt`).
A code runs those problems when it can take that potential or an ASE or
LAMMPS calculator that calls it. The runner has no Embedded Atom Method (EAM) evaluator. Since `hTST/Al`
and the accelerated-md problems state rates and barriers rather than a force-call
cap, they stay without a force-call row. `hTST/Pt` states a cap of
20000000 and a sample of 13 barrier windows.

## Building the codes

`codes/<code>/build.sh` fetches the code at its `codes/registry.toml` commit and refuses any other `HEAD`.
The script compiles into the path that the engine module reads by default.
The environment variable named in that module overrides that path.
`codes/pin.py` reads the pin, so the registry is the only copy.
The image default `cc` and `c++` can be a clang that finds no libstdc++.
Any C++ link then fails with `cannot find -lstdc++`.
`codes/checkout.sh` exports `CC=gcc`, `CXX=g++`, and `FC=gfortran` for every build.
The LAMMPS CMake call names those compilers.
The runner puts the dlfind and pysisyphus site-packages on its `sys.path`.
Those venvs therefore keep the numpy and scipy of the runner interpreter.

Global Minima (GMIN), GMIN basin-hopping, and OPTIM build from the Wales `svn.tar.bz2` that the `gmin` registry row names.
That URL serves a snapshot that rolls daily, and optbench takes the latest one.
The `gmin`, `gmin-bh`, and `optim` rows therefore pin no sha256, and their `commit` is `latest`.
`wales_tarball` in `codes/checkout.sh` fetches the tarball for each build, or reads the copy that `WALES_TARBALL` names.
It prints the sha256 of the tarball it used.
`codes/gmin/build.sh` compiles that sha256 and the tree's `GMIN/source/SVNREV` into `libgminlbfgs.so`.
`gmin_tarball_sha256()` and `gmin_revision()` return them.
`codes/gmin/build-bh.sh` copies the `SVNREV` into the build directory.
GMIN's `display_version.sh` reads it there, and `GMIN -v` prints it.
`codes/gmin/build-bh.sh` also writes the sha256 to `svn.tar.bz2.sha256` beside the binary.
With `GMIN_MPI=OFF` the same script builds the serial GMIN that `optbench.runners.gmin_paper` runs.
`OPTBENCH_GMIN_SERIAL` names that binary.
`codes/optim/build.sh` writes the `SVNREV` and the sha256 beside `OPTIM`, since OPTIM prints no revision.
Each run writes both as `wales_sha256` and `wales_svnrev` at the top of its `.dat` raw log.
Every per-start record carries them too.
Each asv class keeps them in the record it stores under `OPTBENCH_ASV_CACHE`.
A stored record from another build is run again.

## Rows on disk

Failure classes are the v2 counts. They sum to `nfailed`. The median is the
success-only median. A row with no success has no median.

| problem | template | successes | failures | median calls |
| --- | --- | --- | --- | --- |
| lowest-eigenvector/lj38 | partn/mode-lj38 | 174/200 | 26 divergence | 22 |
| tsopt/pt-island | partn/ts-pt | 45/49 | 4 crash | 247 |
| tsopt/LJ38 | partn/ts-lj38 | 0/200 | 200 crash | - |
| lowest-eigenvector/lj38 | tsase/mode-lj38 | 178/200 | 22 divergence | 221.5 |
| tsopt/pt-island | tsase/dimer-pt | 49/49 | 0 | 892 |
| tsopt/LJ38 | tsase/dimer-lj38 | 0/200 | 200 cap | - |
| minimization/lj38 | tsase/lbfgs-lj38 | 996/1000 | 4 wrong stationary | 169 |
| minimization/lj38 | tsase/mdmin-lj38 | 0/1000 | 1000 cap | - |
| minimization/morse-bulk | tsase/lbfgs-morse | 12/100 | 88 wrong stationary | 53.5 |
| neb/Pt-heptamer | tsase/ci-neb | 13/13 | 0 | 1427 |
| neb/Pt-heptamer | tsase/neb | 0/13 | 13 divergence | - |
| double-ended-saddle-search/lj38 | tsase/ci-neb | 26/50 | 17 cap, 7 divergence | 1233 |
| double-ended-saddle-search/lj38 | tsase/neb | 0/50 | 36 divergence, 14 cap | - |
| double-ended-saddle-search/lj38_2ts_separation | tsase/ci-neb | 5/51 | 43 cap, 2 wrong stationary, 1 divergence | 7693 |
| double-ended-saddle-search/lj38_2ts_separation | tsase/neb | 0/51 | 44 cap, 4 wrong stationary, 3 divergence | - |
| double-ended-saddle-search/pt-island | tsase/ci-neb | 38/59 | 20 divergence, 1 cap | 426 |
| double-ended-saddle-search/pt-island | tsase/neb | 0/59 | 56 divergence, 3 cap | - |
| minimization/lj38 | lammps/cg-lj38 | 848/1000 | 148 cap, 3 wrong stationary, 1 divergence | 1410 |
| minimization/lj38 | lammps/sd-lj38 | 383/1000 | 617 cap | 5252 |
| minimization/lj38 | lammps/hftn-lj38 | 997/1000 | 3 wrong stationary | 974 |
| minimization/lj38 | lammps/quickmin-lj38 | 991/1000 | 5 divergence, 4 wrong stationary | 2543 |
| minimization/lj38 | lammps/fire-lj38 | 727/1000 | 224 divergence, 49 wrong stationary | 472 |
| minimization/morse-bulk | lammps/cg-morse | 5/100 | 95 wrong stationary | 95 |
| minimization/morse-bulk | lammps/sd-morse | 4/100 | 96 wrong stationary | 255.5 |
| minimization/morse-bulk | lammps/hftn-morse | 3/100 | 97 wrong stationary | 511 |
| minimization/morse-bulk | lammps/quickmin-morse | 5/100 | 95 wrong stationary | 2820 |
| minimization/morse-bulk | lammps/fire-morse | 12/100 | 88 wrong stationary | 447 |
| minimization/lj38-noise | lammps/cg-lj38-noise-s0 | 848/1000 | 148 cap, 3 wrong stationary, 1 divergence | 1410 |
| minimization/lj38-noise | lammps/cg-lj38-noise-s1em4 | 896/1000 | 100 cap, 3 divergence, 1 wrong stationary | 2480 |
| minimization/lj38-noise | lammps/cg-lj38-noise-s1em3 | 997/1000 | 3 divergence | 1776 |
| minimization/lj38-noise | lammps/cg-lj38-noise-s1em2 | 874/1000 | 88 divergence, 38 wrong stationary | 1310 |
| minimization/lj38-noise | lammps/sd-lj38-noise-s0 | 383/1000 | 617 cap | 5252 |
| minimization/lj38-noise | lammps/sd-lj38-noise-s1em4 | 12/1000 | 988 cap | 6037 |
| minimization/lj38-noise | lammps/sd-lj38-noise-s1em3 | 684/1000 | 313 cap, 3 wrong stationary | 5905.5 |
| minimization/lj38-noise | lammps/sd-lj38-noise-s1em2 | 698/1000 | 227 cap, 75 wrong stationary | 5627.5 |
| minimization/lj38-noise | lammps/hftn-lj38-noise-s0 | 997/1000 | 3 wrong stationary | 974 |
| minimization/lj38-noise | lammps/hftn-lj38-noise-s1em4 | 224/1000 | 776 divergence | 6945 |
| minimization/lj38-noise | lammps/hftn-lj38-noise-s1em3 | 283/1000 | 713 divergence, 4 wrong stationary | 6882 |
| minimization/lj38-noise | lammps/hftn-lj38-noise-s1em2 | 587/1000 | 243 divergence, 170 wrong stationary | 5438 |
| minimization/lj38-noise | lammps/quickmin-lj38-noise-s0 | 991/1000 | 5 divergence, 4 wrong stationary | 2543 |
| minimization/lj38-noise | lammps/quickmin-lj38-noise-s1em4 | 983/1000 | 13 divergence, 4 wrong stationary | 2450 |
| minimization/lj38-noise | lammps/quickmin-lj38-noise-s1em3 | 741/1000 | 9 cap, 231 divergence, 19 wrong stationary | 5454 |
| minimization/lj38-noise | lammps/quickmin-lj38-noise-s1em2 | 576/1000 | 10 cap, 248 divergence, 166 wrong stationary | 4455 |
| minimization/lj38-noise | lammps/fire-lj38-noise-s0 | 727/1000 | 224 divergence, 49 wrong stationary | 472 |
| minimization/lj38-noise | lammps/fire-lj38-noise-s1em4 | 729/1000 | 224 divergence, 47 wrong stationary | 462 |
| minimization/lj38-noise | lammps/fire-lj38-noise-s1em3 | 706/1000 | 224 divergence, 70 wrong stationary | 435 |
| minimization/lj38-noise | lammps/fire-lj38-noise-s1em2 | 564/1000 | 224 divergence, 212 wrong stationary | 335 |
| minimization/lj38 | dlfind/lbfgs-lj38 | 998/1000 | 1 cap, 1 wrong stationary | 184 |
| minimization/lj38 | dlfind/sd-lj38 | 990/1000 | 10 cap | 2563.5 |
| minimization/lj38-noise | dlfind/sd-lj38-noise-s0 | 990/1000 | 10 cap | 2563.5 |
| minimization/lj38-noise | dlfind/sd-lj38-noise-s1em4 | 991/1000 | 8 cap, 1 wrong stationary | 2564 |
| minimization/lj38-noise | dlfind/sd-lj38-noise-s1em3 | 996/1000 | 3 cap, 1 wrong stationary | 2371 |
| minimization/lj38-noise | dlfind/sd-lj38-noise-s1em2 | 955/1000 | 45 wrong stationary | 1778 |
| minimization/lj38 | dlfind/cg-lj38 | 991/1000 | 9 cap | 2541 |
| minimization/morse-bulk | dlfind/cg-morse | 18/100 | 82 wrong stationary | 250 |
| minimization/lj38-noise | dlfind/cg-lj38-noise-s0 | 991/1000 | 9 cap | 2541 |
| minimization/lj38-noise | dlfind/cg-lj38-noise-s1em4 | 993/1000 | 6 cap, 1 wrong stationary | 2511 |
| minimization/lj38-noise | dlfind/cg-lj38-noise-s1em3 | 995/1000 | 3 cap, 2 wrong stationary | 2329 |
| minimization/lj38-noise | dlfind/cg-lj38-noise-s1em2 | 956/1000 | 44 wrong stationary | 1718 |
| minimization/lj38-noise | dlfind/lbfgs-lj38-noise-s0 | 998/1000 | 1 cap, 1 wrong stationary | 184 |
| minimization/lj38-noise | dlfind/lbfgs-lj38-noise-s1em4 | 998/1000 | 2 wrong stationary | 184 |
| minimization/lj38-noise | dlfind/lbfgs-lj38-noise-s1em3 | 999/1000 | 1 wrong stationary | 209 |
| minimization/lj38-noise | dlfind/lbfgs-lj38-noise-s1em2 | 974/1000 | 26 wrong stationary | 199 |
| minimization/morse-bulk | dlfind/lbfgs-morse | 32/100 | 68 wrong stationary | 77 |
| minimization/morse-bulk | dlfind/sd-morse | 13/100 | 87 wrong stationary | 253 |
| minimization/morse-bulk | optim/lbfgs-morse | 13/100 | 87 wrong stationary | 72 |
| minimization/lj38 | optim/lbfgs-lj38 | 998/1000 | 2 wrong stationary | 217 |
| double-ended-saddle-search/lj38 | compass/sqnm | 47/50 | 3 cap | 1221 |
| double-ended-saddle-search/lj38_2ts_separation | compass/sqnm | 41/51 | 9 cap, 1 wrong stationary | 2265 |
| neb/Pt-heptamer | compass/sqnm | 13/13 | 0 | 548 |
| double-ended-saddle-search/pt-island | compass/sqnm | 58/59 | 1 cap | 1000.5 |
| minimization/lj38-noise | rgmin/lj38-noise-lbfgs-s0 | 996/1000 | 4 wrong stationary | 206 |
| minimization/lj38-noise | rgmin/lj38-noise-lbfgs-s1em4 | 994/1000 | 6 wrong stationary | 205 |
| minimization/lj38-noise | rgmin/lj38-noise-lbfgs-s1em3 | 989/1000 | 11 wrong stationary | 195 |
| minimization/lj38-noise | rgmin/lj38-noise-lbfgs-s1em2 | 884/1000 | 116 wrong stationary | 161 |
| lowest-eigenvector/lj38 | pysisyphus/lanczos-lj38 | 160/200 | 40 divergence | 22 |
| minimization/lj38 | pysisyphus/lbfgs-lj38 | 0/1000 | 1000 cap | - |
| minimization/lj38 | pysisyphus/cg-lj38 | 254/1000 | 745 cap, 1 wrong stationary | 693 |
| minimization/lj38 | pysisyphus/sd-lj38 | 205/1000 | 795 cap | 808 |
| hTST/Pt | eon-client/htst-pt-dimer-lbfgs | 13/13 | 0 | 586508 |
| hTST/Pt | eon-client/htst-pt-lanczos-lbfgs | 13/13 | 0 | 580349 |
| hTST/Pt | tsase/htst-pt-quench-stock | 1/1 | 0 | 1712105 |

The rgsaddle band campaigns on `neb/Pt-heptamer` and the three double-ended
problems are on disk (12 templates each). The saddle-search catalog on
`saddle-search/pt-island` is still running and has not written a file. A
sample of that process was on search 387 of the first repetition, with 1
connected saddle. The four rgmin `lj38-noise` L-BFGS rows are on disk.
Each sets `maxstep` 0.2. Every start met the
force stop. The v2 failures are Hessian index not 0. Zero noise is 996 of
1000. `1e-4` is 994 of 1000. `1e-3` is 989 of 1000. `1e-2` is 884 of 1000,
116 wrong stationary, success median 161.

pARTn on `tsopt/LJ38` stops with `pARTn error -9: BOX EXPLOSION` on every
start. That string is the library check in `block_perprelax.f90`: the
perpendicular step aborts when any atom's force norm exceeds `1e4`. That error comes from the library step itself rather than a runner box, unit, or cluster-cell mismatch. Start `0000` lies in
`[50.000, 53.394]`, spans `3.24712`, `3.34183`, and `3.39366`. The missing-box cell is the diagonal
`223.57464`. A cell of diagonal `1e6` aborted on the same step, call 49,
energy `3.04939e6`. `engine_units` `lammps/lj` leaves force, length, and
time unscaled, and the initial energy is `-167.657` with force norm
`2.98891`. With `fire_dt_init` 0.05, the Fast Inertial Relaxation Engine (FIRE) step grew to
length 10.2, which is larger than the cluster, and the next atomic force
crossed `1e4`. The `LAMMPS.LJ.SaddleRefine` input sets free boundaries for these same
geometries, with timestep 0.015 and `nperp_limitation`
`10, 20, 30, 40, 50`. Those settings on this `next_displ` loop still
aborted, at call 147, energy `4.0435e6`, after a perpendicular step of
1.656. The LAMMPS example caps that step with `min_style fire`. The
standalone FIRE cap in `m_artn_fire.f90` is commented out. The mode search
and the Morse tsopt row are the other two pARTn point scores, counted by the runner rather than `nevalf`.

Transition State Atomic Simulation Environment (TSASE) MDMin on LJ38 hits the cap of 10000 on every start. The step limit
keeps the force above the stop. The cap record has no final force norm,
since the cap is raised before that geometry is stored. The class is cap.

## OPTIM and PATHSAMPLE

Registry row `optim` builds from the latest Wales snapshot at the URL in the `gmin` row.
The rows and checks below ran on the snapshot fetched on 2026-10-18, which the URL no longer serves.
That snapshot was 122743078 bytes, with sha256 `02aaf45245af7b521b5792fa77ffa364f67d756327ea9e4ecf580c4b6f83e24f`.
`OPTIM/source/py.f90` implements the Paramonov-Yaliraki
ellipsoid potential rather than a Python hook. The external hook is the ASE socket
in `INTERFACES/pysocket/ase_interface.f90`. `fmlip_relay.py` is absent from the tarball, so the runner server speaks that protocol directly: each `COMPUTE`
is one `pes.evaluate`. `EV` and `ANG` scales are 1. The OPTIM target was
built with gfortran, `WITH_ALIGN` off and `WITH_OPENMP` off. Minimization
L-BFGS sends `BFGSMIN` with a root-mean-square (RMS) stop equal to the Euclidean force norm
divided by `sqrt(3N)`, `UPDATES` 4, `MAXSTEP` 0.2, and `STEPS` equal to
the cap. The relay refuses the call that would pass the cap and leaves it uncounted. A one-start check on LJ38 `cluster_0000` made 228 runner calls.
OPTIM reported 228 energy-and-gradient calls. The stored point re-evaluates
to energy `-163.2168156980899` and Euclidean force `0.00817050460275337`.
That check stays outside the campaign rows. On LJ38 (1000 starts), L-BFGS gives
998 of 1000, 2 wrong stationary, success median 217. Morse bulk L-BFGS is 13 of 100. All 87 failures meet the force stop at a nonzero Hessian index and are classified as wrong stationary points. The success median is 72. Start `pos_0000` took 55
runner calls and stopped at force `0.000842553062284986`, energy
`-1421.4513232624358`, vibrational index 6. `optim/unhooked` writes nothing.
Noise is unscored since the relay has no noisy-force window. OPTIM leaves saddle search,
Nudged Elastic Band (NEB), tsopt, and hTST unconnected
to this socket, so those tasks stay unscored. PATHSAMPLE is in the same snapshot. PATHSAMPLE linked with gfortran (`WITH_OPENMP` off). It skips `pes.evaluate`, writes `odata.*`, and submits OPTIM as `EXEC`. No PATHSAMPLE
number is written.

## pARTn

Pin `artn`, 1.1.0, branch `DEVEL` commit `9b753517`. `libartn.so` is the engine plugin and
the standalone `next_displ` loop. Morse uses `lammps/metal`. Lennard-Jones
uses `lammps/lj`. The saddle-search catalog on `saddle-search/pt-island`
is running. It has not written a file.

## TSASE

Pin `tsase`, commit `98aac60` (2025-09-26). `setup.py` says 1.0. The
checkout has no LICENSE file. Fortran calculators use `numpy.distutils` and
are skipped in the build. Solid-State Nudged Elastic Band (SSNEB) and the solid-state dimer are loaded without
`tsase/__init__.py`. `ss` is false. A periodic all-free Hessian drops the
three translations before the index is counted.

`bin/tsase` has no version option.
It is an interactive shell that never reads its arguments, and under Python 3 it stops at `raw_input` with NameError.
The runner reads the version from the checkout at `TSASE_SRC` instead: `git rev-parse HEAD`, the `version` keyword of the `setup()` call, read from a parse of `setup.py` without executing it, and `git status` for tracked changes.
Before the first job, the runner stops if the commit or version differs from the template, or if a tracked file is modified.

```bash
uv run python -c "from optbench.engines.tsase_search import checkout_version; print(checkout_version())"
```

Under that template check, the runner sees the LJ38 dimer hit the cap on every start. The Pt-island dimer and the
climbing-image NEB on Pt-heptamer are the saddle rows. The plain NEB on
that heptamer diverges on all 13 pairs. Morse bulk L-BFGS meets the force
stop and the Hessian index is not 0 for 88 of 100 starts. The success
median is 53.5.

Basin hopping and minima hopping on `globalopt/*` share
`max_force_calls` 2000000. `lj100-binary` takes that number from
`max_evaluations` in its problem file. Its 100 starts are quenched
random clusters with 42 atoms of sigma 1.0 and 58 atoms of sigma 1.3,
and a start succeeds at or below -604.796307 plus 0.001. The other
globalopt archives state no force-call cap, so they use the cap the
ranked eOn LJ38 rows on main already recorded. AMD-SVM on
`accelerated-md/aladatom` is unscored, since the problem has no force-call
protocol and the runner has no EAM potential. hTST prefactors stay unscored without a force-call protocol or an EAM evaluator.

## LAMMPS

Pin `lammps`, `stable_30Sep2026`, commit `8de817dd`, version string
`30 Sep 2026`. Minimizers `cg`, `sd`, `hftn`, `quickmin`, and `fire` call
the runner through `fix external pf/callback` and `pair_style zero`, keeping any native pair style off the score. FIRE and quickmin use timestep 0.002.
The velocity kick is not limited by `dmax`, and a larger timestep loses
atoms on the first LJ38 step.

On Morse bulk the force stop is met and the Hessian index is not 0 for 95
of 100 conjugate-gradient starts, 96 of 100 steepest-descent starts, 97 of
100 Hessian-free Newton starts, 95 of 100 quickmin starts, and 88 of 100
FIRE starts. FIRE is 12 of 100, success median 447. A fresh Hessian at the
stored CG point `pos_0000` (67 calls, force `0.0006534685520009086`, energy
`-1421.4513146864156`) has vibrational eigenvalues `-7.023206723482451` and
`-6.994643641886293` after the three translations are removed. `pos_0002`
(75 calls, force `0.0008961440060698902`) has seven eigenvalues from
`-8.207944407072567` to `-5.991636654081658`. `pos_0013` meets the stop
with index 0. The curvature tolerance at the `1e-3` force stop is `0.001`
(the Hessian Frobenius norms are `419.652` and `418.714`). Both that
tolerance and the fixed `1e-6` cutoff count the same negative modes, confirming true index-2 and index-7 stationary points.

Noisy LJ38 (`minimization/lj38-noise`, 1000 starts per level) uses the same stationary-point check. Every zero-noise row matches its clean LJ38 failure split:

| Method | Noise sigma | Successes | Failure split | Success median |
| --- | --- | --- | --- | --- |
| CG | `0` | 848/1000 | 148 cap, 3 wrong stationary, 1 divergence | 1410 |
| CG | `1e-4` | 896/1000 | 100 cap, 3 divergence, 1 wrong stationary | 2480 |
| CG | `1e-3` | 997/1000 | 3 divergence | 1776 |
| CG | `1e-2` | 874/1000 | 88 divergence, 38 wrong stationary | 1310 |
| SD | `0` | 383/1000 | 617 cap | 5252 |
| SD | `1e-4` | 12/1000 | 988 cap | 6037 |
| SD | `1e-3` | 684/1000 | 313 cap, 3 wrong stationary | 5905.5 |
| SD | `1e-2` | 698/1000 | 227 cap, 75 wrong stationary | 5627.5 |
| Hessian-free Newton | `0` | 997/1000 | 3 wrong stationary | 974 |
| Hessian-free Newton | `1e-4` | 224/1000 | 776 divergence | 6945 |
| Hessian-free Newton | `1e-3` | 283/1000 | 713 divergence, 4 wrong stationary | 6882 |
| Hessian-free Newton | `1e-2` | 587/1000 | 243 divergence, 170 wrong stationary | 5438 |
| QuickMin | `0` | 991/1000 | 5 divergence, 4 wrong stationary | 2543 |
| QuickMin | `1e-4` | 983/1000 | 13 divergence, 4 wrong stationary | 2450 |
| QuickMin | `1e-3` | 741/1000 | 9 cap, 231 divergence, 19 wrong stationary | 5454 |
| QuickMin | `1e-2` | 576/1000 | 10 cap, 248 divergence, 166 wrong stationary | 4455 |
| FIRE | `0` | 727/1000 | 224 divergence, 49 wrong stationary | 472 |
| FIRE | `1e-4` | 729/1000 | 224 divergence, 47 wrong stationary | 462 |
| FIRE | `1e-3` | 706/1000 | 224 divergence, 70 wrong stationary | 435 |
| FIRE | `1e-2` | 564/1000 | 224 divergence, 212 wrong stationary | 335 |

`fix neb` needs a multi-partition Message Passing Interface (MPI) run and stays unscored. `prd`, `tad`, `hyper`, and `dynamical_matrix` stay unscored. The Al, Pt, and aladatom problems require EAM, which the runner lacks.

## DL-FIND

Pin `dlfind`, libdlfind 0.0.3, commit `4167998d`. `iopt` 3 is L-BFGS, 0 is
steepest descent, and 1 is conjugate gradient. The gradient callback is the
score. Coordinates stay in the runner unit. The component tolerance is the
Euclidean stop divided by `sqrt` of the free components. On Morse bulk, L-BFGS stops at wrong stationary points on 68 of 100 starts, steepest descent succeeds on 13 of 100 (87 wrong stationary, median 253), and conjugate gradient succeeds on 18 of 100 (82 wrong stationary, median 250).

On clean and noisy LJ38 (1000 starts per level), zero-noise steepest descent and conjugate gradient match their clean LJ38 rows:

| Method | Noise sigma | Successes | Failure split | Success median |
| --- | --- | --- | --- | --- |
| SD | clean / `0` | 990/1000 | 10 cap | 2563.5 |
| SD | `1e-4` | 991/1000 | 8 cap, 1 wrong stationary | 2564 |
| SD | `1e-3` | 996/1000 | 3 cap, 1 wrong stationary | 2371 |
| SD | `1e-2` | 955/1000 | 45 wrong stationary | 1778 |
| CG | clean / `0` | 991/1000 | 9 cap | 2541 |
| CG | `1e-4` | 993/1000 | 6 cap, 1 wrong stationary | 2511 |
| CG | `1e-3` | 995/1000 | 3 cap, 2 wrong stationary | 2329 |
| CG | `1e-2` | 956/1000 | 44 wrong stationary | 1718 |

NEB (`icoord` 190) and the dimer (`icoord` near 210) stay outside these rows.

## COMPASS

Pin `compass`, 1.0.0, commit `22da7bd` (2024-08-08),
`https://gitlab.com/goedeckergroup/compass`. The ASE calculator is the
score. `forcetol`, `minimize_fmax`, and both target distances match the
problem force stop, keeping final images that far apart. On LJ38, raising the target to 0.2 left a runner force near 1, while matching the force stop brought the runner force below tolerance with Hessian index 1. ASE 3.29 moved
`ExpCellFilter` to `ase.filters`. The runner aliases it back. The library
treats any periodic boundary as a variable cell. These problems keep the
given cell, so `is_varshape` is false. Fixed atoms are restored on every
`set_positions`. Pt-island is 58 of 59, one cap, success median 1000.5.

## Pysisyphus

Pin `pysisyphus`, commit `a4ce10dd` (2025-10-29). The clone has no tag, so
the installed package reports `0.1.dev1`. GPL-3.0. Lanczos on
`lowest-eigenvector/lj38` overlaps the reference on 160 of 200 starts.
The other 40 are divergence. The success median is 22. `dx` is 5e-3 and
`dl` is 1e-2. Six rigid modes are removed. Cartesian L-BFGS, conjugate
gradient, and steepest descent keep the library step limits in Bohr and
call the potential in the runner unit. On start `cluster_0000` each one
used the cap of 10000 with the force still above 0.01. The 1000-start
L-BFGS row does the same on every start. Conjugate gradient is 254 of 1000,
745 cap, 1 wrong stationary, success median 693. Steepest descent is 205 of
1000, 795 cap, success median 808. The dimer drops translation and not rotation. The NEB
springs stay at `k_min` 0.1 and `k_max` 0.3. Those two drivers are not
connected, so there is no pysisyphus row for `tsopt/*`,
`saddle-search/pt-island`, `double-ended-saddle-search/*`, or
`neb/Pt-heptamer`.

## k-ART

`https://gitlab.com/groupe_mousseau/kart` still answers `could not read
Username`. The public docs at `kart-doc.readthedocs.io` point at that same
repository and say access is granted on request. No public copy was found.
No commit is pinned.

## pyKMC

The lane name is SourceForge lkmc release 1.3, not `hockyg/PyKMC`. The
archive is Perl from February 2010. `TransSearchSSH.pl` shells out to
`LBOMD.exe`, and the zip also names `LBOMD.Linux` and `LBOMD.Darwin`.
None of those files is in release 1.3. The SourceForge file
`LKMC0.1.3.zip` (65791 bytes) is the same Perl `Scripts/` tree and has no
Fortran or C source. A 2018 materials-science thread asks whether Loughborough Molecular Dynamics (LBOMD)
is public and describes it as Loughborough's in-house molecular dynamics
code; no source repository is given. The release carries neither a licence file nor a
potential callback. `pykmc/lattice` writes nothing.

## eOn develop on hTST/Pt

`eon-client/htst-pt-dimer-lbfgs` and `eon-client/htst-pt-lanczos-lbfgs` are
the ranked rows. Each file is 13 barrier windows on shifted Morse
(`kernel morse_shift`, r2549 `Morse::force`). The counter is `harness`.
The cap is `problems/hTST/Pt.toml` `convergence.max_force_calls`,
20000000. The client commit is `4c1b814f62f1dcf5fcd0cf18ba0b6df3bcff7a28`.
Dimer median 586508, PAR-2 671526.4615384615. Lanczos median 580349, PAR-2
607392.5384615385. A window closes when every reference barrier, rounded to
3 decimals, has been seen once. The one-pass fill path skips
these two templates.

## TSASE quench confirmation on hTST/Pt

`tsase/htst-pt-quench-stock` is one confirmation at TSASE 1.0 commit
`98aac60`. The ranked cost is the PotServer total, 1712105. The cap in
`problems/hTST/Pt.toml` is 20000000. The total is under that cap, so
PAR-2 is 1712105 and the median is 1712105. n is 1 and nfailed is 0.
The campaign code is `tsase`, the same token as the other TSASE rows.

The problem sample of 13 is a barrier window. The window closes when
every reference barrier, rounded to 3 decimals, has been seen once, summing the runner search calls inside that window. The quench
template measures a different stop: confirmation closes once
a barrier window and a rate window have both closed. The communicator
runs batches of 8 and restarts job ids after each batch. The stored
file has the PotServer total and the saddle-call sum in per-batch
job-id order. It has no per-search runner tally, so the total is not
split into windows. The template states `sample.starts = 1` for that
confirmation. The eOn develop window rows stay ranked beside it.

## Codes that were not scored

**softsaddle.** The tree under `softsaddle/` is MATLAB. `softsaddle/entry.toml`
is the April 2019 archive (mean force calls 423491.1 over 10 repetitions).
The GitHub workflow builds the Morse, Davidson, and Lanczos libraries and
runs a two-search MATLAB batch. That batch stays separate from runner campaigns since MATLAB is unavailable on the benchmark runner host.

**CatLearn.** Commit `6a307f32` (2023-02-07). `setup.py` says 0.6.2 and
`catlearn/__init__.py` says 0.7.0. ASE 3.29 has no `ase.neb` (it is
`ase.mep.neb`). NumPy 2 rejects `np.argwhere` as a scalar index and rejects
a length-1 GP prediction stored in one gradient slot. After those two
edits, MLMin took 7 runner calls and 82 seconds on LJ38 start 0, stopping
at force 144678. Each new training point retrains the GP. A
1000-start minimization was left unlaunched.

**SEAKMC_py.** Commit `3d94a64`. `LammpsRunner` writes `pair_style` and
shells out to a LAMMPS binary. The requirements include pymatgen. No potential callback exists for the runner to wrap.

**OpenFLY.** Commit `991baf0` (2023-06-01). The tree provides only an EAM potential and omits any Morse class. The accelerated-md problems require EAM, outside the runner evaluators.

**SaddleSearch.jl.** Commit `47b4f35`. `Project.toml` requires Julia 1.9 or
1.10, which is absent from the runner environment. The dimer entry point is `run!(method, E, dE,
x0, v0)`.

**CP2K.** v2026.2 was left unbuilt. A Force-Field Implementation of Simple Techniques (FIST) classical potential would still need
a runner callback, and the build is a separate stack from the running
campaigns.

**GULP.** The General Utility Lattice Program (GULP) also stays out of these campaign builds, since its academic licence is registration-only: no tarball was
downloaded, and registered binaries stay outside this repository.

**i-PI.** Commit `a6b3503` (v3.3.1, 2026-10-17) also stayed outside the scored campaigns: geometry optimisation is
`GeopMotion`, bound to beads, a cell, and a forcefield inside the socket
server. NEB and the string are in that same motion stack. The socket stayed
unwired to `pes.evaluate`.

**GPR_calculator.** Commit `c4d6327`. `setup.py` compiles C++ kernels and
requires cffi, mpi4py, and pyxtal. That extension stayed unbuilt.

**geodesic-interpolate.** Commit `476aa04` (v1.0.0). The package constructs an initial
path from a molecular bond list (`min_neighbors` default 4), acting as a path initializer rather than a saddle search, and stayed unpaired with a NEB.

**pyGSM.** Commit `1b4d5a5`. `examples/ase_api_de_gsm.py` grows a string in
Translation-Rotation Internal Coordinates (TRIC) from a molecular topology. The dependency list
includes xtb. That path has no LJ38 campaign.

**phonopy.** Outside those path campaigns, hTST asks for barrier and rate force calls, whereas phonopy computes only the
finite-displacement half of a prefactor. Both an EAM evaluator and a
force-call protocol on `hTST/Al` or `hTST/Pt` are absent.

**ParSplice.** `https://gitlab.com/exaalt/parsplice`, commit `4a48ef8` on
master (2019-05-16). It schedules external molecular dynamics. The build is
C++ and MPI. The accelerated-md problems lack both a force-call protocol and an
EAM evaluator.

**TAMMBER.** Commit `05afc05`. Same class of build and the same missing EAM
evaluator. The published metrics are a rate and an uncertainty, rather than a
force-call sample.
