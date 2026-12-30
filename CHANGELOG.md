# Changelog

## [0.2.2](https://github.com/lode-org/optbench/tree/v0.2.2) - 2026-12-30

### Intrinsic reaction coordinates

- The recorded IRC driver and the independent endpoint check resolve the same model,
  engine and schema. Both reject a model whose digest differs from the search input.

### Results

- `optbench results fetch` waits for the reset time on a rate limit.
  It checks each file against the pinned revision before keeping it.

## [0.2.1](https://github.com/lode-org/optbench/tree/v0.2.1) - 2026-12-30

### Intrinsic reaction coordinates

- The recorded IRC driver keeps the energy and forces at the accepted end of each branch,
  even when the last trial was rejected.
  GPRidge can use that row to start endpoint relaxation.
  Both branch counts include all calls to the potential.

## [0.2.0](https://github.com/lode-org/optbench/tree/v0.2.0) - 2026-12-29

### Molecular searches and archives

- Run the Baker-Chan and Birkholz-Schlegel reactions with GPRidge, CatLearn,
  OPTIM, eOn, Sella, ASE dimer, pysisyphus and geomeTRIC. The same command
  launches the string panel, recorded bands, Hermes 500, Transition1x and
  individual intrinsic reaction coordinate branches. Use the cell timeout as
  the budget. Refine a reference saddle with the rgsaddle rational function step.
- Add the 500-molecule saddle set, both reaction suites, LJ55 and the Cambridge
  Morse clusters to the board. The rows in `oracle/published.jsonl` cite the
  source studies and keep their units, caps and finished-start means. Leave
  that mean empty for a row with no successes. Count the two singlet Sella
  starts above 0.01 eV/Angstrom as failures even where the source marks success.
- Count a repeated cluster seed with the same cost once. Separate both ASE
  basin-hopping revisions on LJ55 and the GMIN rows for M55 and M80 at rho 6.
  Keep the archived host values for the five anneal tables. Fetch endpoint
  archives from HaoZeke/optbench-results and preserve local copies.
- Cite the ASE BFGS and L-BFGS reruns with `maxstep` 0.1 and the eOn L-BFGS
  result with memory 100 for LJ38. The default P-RFO row on the platinum
  island completed 49 of 49 starts with a PAR-2 mean of 60.79591837.

### Scores and settings

- Rank tuned runs with their tuning label. Respect exclusions for a named
  potential or an explicit reason, and retain the opt-out on untuned files.
  Restore the ASE, Sella and vc-SQNM settings and map retired classes to
  their recorded templates. Include the rgsaddle L-BFGS band tracks with
  memory 100. Record the uniform springs, linear path and Lanczos refinement
  for OCI-NEB.
- Identify curves by tuning, build and differing settings. Use the run or
  series number to separate remaining ties. Combine tuned asv builds of a
  version only when the settings and every start agree. This combines 32
  pairs for rgmin 0.4.1 at `maxstep` 0.2. Keep campaign files separate.
- Score pysisyphus dimers at the center. Report calls spent on rejected
  starts. Count missing costs in `n_unscored`, omit those starts from scored
  costs and leave unknown totals absent. Charge twice the cap for a failure
  with a recorded cost.

### Replays and checks

- Record the build revision, NumPy version and every checked input hash,
  including the type map when the model uses atomic numbers alone. Read
  dimer settings at the campaign root. Accept relative roots, preserve
  `PYTHONPATH` and load SciPy before setting the OpenBLAS thread count.
  Baker's traced calculator runs without a parameter file.
- Keep the source, tracer and forces for both downhill branches. Place the
  minimum with `apply_constraint=False`. Resolve the recorded GPU command
  from its case record and input files before using the directory name.
  A replay follows linked stages and files into its own working directory
  and preserves the originals, including moved cells, nested links and
  paths through a parent or a similarly named sibling.
- Reuse the same seeded bootstrap draws for medians and quartiles. Build
  the board once per check and report a missing asv commit as an error.
  Keep site figures stable across renders. Check the recorded engine for
  host names and run the string driver and write-once tests on a clean tree.
- Retry interrupted eOn downloads with curl versions before 7.71 and check
  every file against the manifest before installing it.

## [0.1.0](https://github.com/lode-org/optbench/tree/v0.1.0) - 2026-12-23

The first numbered version. It joins `main` and `develop`, which had grown
apart since 12 November. The suite has 26 problems in ten groups, 583
templates, pins for 47 builds of the optimization codes and a board with 531
ranked rows. The costs of single campaigns are in
[docs/changelog.md](docs/changelog.md).

### Board and scores

- Rank a row only beside rows that count the same unit and have the same
  force-call cap. The column Cap shows the cap, the column Tuning shows the
  settings. Adjusted settings rank, tuned ones stay off the ranked table.
- Order the rows by PAR-2, the mean cost with twice the cap for each failure.
  Archived rows with failures follow the same rule. Archived rows that count
  quenches, epochs, calls per image or campaign totals have their own tables,
  and the problem page names the reason for each row outside the ranking.
- Sort each failure into one of nine classes: `crash`, `divergence`, `cap`,
  `wall`, `duplicate`, `over_barrier`, `disconnected`, `high_energy` and
  `wrong_stationary`. `wall` is a stop at a time limit. A finished start that
  misses only the force norm is `wrong_stationary`. It was `divergence` on
  `main`, so 25 rows of the board name another class; no cost changes.
- Count a campaign record and an asv track of one start set as one row. A
  campaign success without a Hessian index loses to the asv row when the
  success rule of the problem counts that index.
- Publish board numbers with ten significant figures. The last bits differ
  between machines and changed the files.
- Write every file of `optbench board --output DIR` below `DIR`. The PNG and
  WebP thumbnails left git; `optbench board render` draws them.

### Problems

- State a force-call cap in every `globalopt` problem: 1000000 for `lj75` and
  `tip4p10`, 2000000 for `lj38` and `lj100-binary`, 10000000 for `lj150` and
  `tip4p15`, 200000000 for `tip4p20` and 1000000000 for `lj98`.
- Start `globalopt/lj100-binary` from 100 clusters with 42 atoms of sigma 1.0
  and 58 atoms of sigma 1.3. The older files mixed other compositions.
- Compare the structures of `saddle-search/pt-island` as eOn does. Two
  structures match when no atom is further than `distance_difference` from
  its place in the other one. A saddle repeats a stored one when the
  structures match and the barriers lie within `energy_difference`. The
  distance over all atoms that was used before let the end of a one-atom hop
  pass as the reactant.
- Add the v2 score and the half-even label to `tsopt/cuh2`.

### Codes and campaigns

- Record eOn `500350d9` on the band and double-ended problems, n2p2 2.3.0 with
  two Kalman presets, hTST for Al with eOn and EON SVN r2549 and for Pt with
  eOn `4c1b814f`, GPRidge 1.0.0 and the anneal search `15ab3c27` on the
  clusters.
- Record the rgsaddle builds `179e90f2` and `aa6dd937` on `pt-island` with
  the ledger of every search. A
  [report](results/campaign/rgsaddle-develop-aa6dd937-vs-179e90f2-report.md)
  written from the ledgers compares them.
- Start the rgsaddle searches on `pt-island` from the displacement that eOn
  uses, and stop a climb after 1000 min-mode steps as the archived input
  does. It used to stop after 1000 force calls, about 45 dimer steps.
- Run OGOLEM `cce35a37` with one Java process for each archived start and the
  harness as its only source of energies. There is no campaign row yet.
- Stop an AIRSS start at the cap of the problem, and score it with the
  reference energy and the tolerance of the problem.
- Copy the files that a template lists under `[[inputs]]` into the run
  directory before each eonclient start.

### Force kernels

- Give the same bits on every x86-64-v2 host with the Morse and Lennard-Jones
  kernels. They build with fixed flags and take the exponential and the power
  from scalar versions of the routines in the AVX-512 loops of NumPy. Without
  `gcc` the surfaces raise an error.
- Add `optbench.ase_lj.LennardJones`. It computes what the ASE calculator
  computes, with the smooth cutoff, periodic cells and the stress. A cluster
  equals ASE bit for bit on the 1602 committed LJ38 starts where NumPy uses
  its AVX-512 power loop, a periodic cell equals ASE to rounding.
- Name the force kernel of all 206 eOn templates with the key `kernel`.
- Keep an atom line longer than 64 characters in the `ext_pot` bridge. A line
  that was cut there made the call fail before a force evaluation.
- Record `client_calls_at_cap` and `client_stop_at_cap` when the bridge stops
  a start at the cap.
- Use one OpenBLAS thread for the ASE and Sella starts. With one thread per
  processor `sella_lj38` changed on 6 of its 200 committed starts.
- Link shared native builds in a private directory and put the complete file
  in place at the end.

### asv

- Measure the campaign cells of COMPASS, TSASE, pARTn, LAMMPS, DL-FIND,
  pysisyphus, OPTIM, AIRSS, GMIN, OGOLEM, eOn and rgsaddle one start at a
  time. `OPTBENCH_ASV_FULL=1` selects the full start set.
- Start asv with `python -m optbench.asv_launch`. It gives BLAS one thread,
  records the thread pools and stops when a pool has more.
- Time both commits of a pull request in turns on one runner. A timing fails
  only when the sample test finds a difference, a changed track fails at any
  size, and a separate workflow posts the table.
- Search an OptKing start that reaches the class timeout once instead of
  seven times. It counts as `divergence`, because asv has no track for a time
  limit.
- Leave out the 77 entries of the base class `TrackedSearch`, which asv always
  skipped. The other benchmarks keep their names and versions.

### Site and checks

- Open the suite and problem pages with ranked cost charts and the figures of
  the 2014 paper. The pages describe themselves to search engines, there is a
  sitemap, and one script from `antics-api.turtletech.us` counts the visits.
- Store a machine as `BENCH_HOST_LABEL`, or as `unspecified` when it is unset.
  Stored machine names and paths have neutral labels.
- Fail `optbench check` when a template or a row names no pin of the registry,
  when `docs/findings.md` differs from the ledger, or when a result carries
  another machine label.
- Read campaign files of other branches at pinned commits, so a moved branch
  leaves the findings as they are.
- Fail a test when a commit or a merge edits, renames or deletes a stored
  result.
- Keep the version in `pyproject.toml` only. The check workflow fails when a
  generated copy or `uv.lock` differs, and every job uses uv 0.13.9.
- Run the checks on `develop` too.
