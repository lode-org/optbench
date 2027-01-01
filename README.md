# OptBench

[![kitline](https://img.shields.io/badge/kitline-project-blue)](https://github.com/leidarljos/kitline)

OptBench compares geometry optimizers, saddle searches, and global optimization on a fixed set of problems. Chill, Stevenson, Ruehle, Shang, Xiao, Farrell, Wales, and Henkelman set the suite out in J. Chem. Theory Comput. 2014, 10, 5476-5482 (doi:10.1021/ct5008718). The 2014 tables are at <https://theory.cm.utexas.edu/benchmarks/>. This repository is a replay of that suite. The public board is <https://lode-org.github.io/optbench/>.

A problem file under `problems/` is Tom's Obvious Minimal Language (TOML). It states the potential, the stopping rule, and the keys a result must carry. The JSON schemas are under `contract/`, and `contract/README.md` lists them. A result is one `benchmark.dat`: the first whitespace on a line splits the key from the value. The geometries are already in this clone, under `inputs/`. A campaign reads them from `inputs/manifest.jsonl`.
The stored campaign and asv results live in the Hugging Face dataset [HaoZeke/optbench-results](https://huggingface.co/datasets/HaoZeke/optbench-results).
`uv run optbench results fetch` downloads the revision pinned in `results/store.toml` into `results/`.
The rendered board under `results/board` stays in this repository.

## Install the benchmark runner

The runner needs [uv](https://docs.astral.sh/uv/) and Python 3.11 or newer. From a clone:

```bash
git clone https://github.com/lode-org/optbench
cd optbench
uv run optbench results fetch
uv run pytest
uv run optbench check
uv run optbench templates
```

`uv run` reads `pyproject.toml`, installs the command-line library, and runs that command.
`pytest` is the test runner.
`check` exits 0 when every shared contract covers its archived rows and `oracle/archive_gaps.txt` matches the departures.
It also fails when a template's `code` and `commit` name no pin in `codes/registry.toml`.
A stored campaign or asv row keeps the label it was recorded with, so `oracle/pin_gaps.txt` lists every such row whose label names no pin, and `check` fails when that list and the rows differ.
`templates` prints every template id.

For a first command, `docs/orgmode/tutorial.org` runs without a compiled client: two Atomic Simulation Environment (ASE) optimizers on 100 Lennard-Jones 38 starts, scored and plotted.
It is the Tutorial page on the site.

`uv run optbench board` reads the fetched `results/campaign` and `results/asv` and writes `results/board` plus the v2 table on the Board page without starting a search. A band method is ranked on the runner force-call total across every image, and the per-image mean is a second column from that same total. A ranked row is one code, one version, and one method. Adjusted settings rank, and the tuning column shows which settings the row used. Older full versions stay in the same tables. A run that is both a campaign file and an asv track is one row, with the source kept as a column. A row that used fewer starts than the problem's full set stays off the ranked table. An asv result that covers one start stays out of the ranked mean.

`uv run optbench board --output DIR` writes the JSON, the SVG plots, and the Board page include `v2-board.org` under `DIR`.
It leaves `docs/` as it was.
Only the default output, `results/board`, also copies the plots to `docs/source/_static/board`.
That run also writes `docs/include/v2-board.org`.
Portable Network Graphics (PNG) and WebP thumbnails are written next to those SVG files and stay untracked in git.

`uv run optbench board render` reads the saved rows in `results/board/index.json` and writes those thumbnails without rescoring the campaigns.
The default write is `results/board/plots`, and the same run writes the pages copies under `docs/source/_static/board`.
`uv run optbench board render --output DIR` writes only under `DIR`.
`pixi run board-render` is the same command.
The `board plots` job in `.github/workflows/board-plots.yml` runs it on a pull request and on a push to `main` or `develop`, and uploads the thumbnails as the `board-plots` artifact.
The pages workflow builds the site with `pixi run -e docs html`.
That build draws the same thumbnails into `docs/build` and publishes them with the site.
The public copies are at <https://lode-org.github.io/optbench/_static/board/>.

Those published board copies read campaign files from external codes: the runner leaves eOn, pele, and Sella out of the package. Those codes are installed separately, and the commands below say which release produced the files in `results/campaign/`.

Among those campaign files, the Pt-island saddle catalog script is `results/campaign/rgsaddle_develop_catalog.py`. The develop run is pinned to `aa6dd9371d6a63103010a6829cb62c74a39c7ff1`. `csv` rebuilds `results/campaign/rgsaddle-develop-aa6dd937-pt-island.csv` from the stored search ledgers, `results/campaign/rgsaddle-develop-aa6dd937-pt-island-timing.json`, and `results/campaign/rgsaddle-develop-aa6dd937-pt-island-hardware.json`. Method rows put the force-call budget in `budget` and the cap failure count in `cap_failures`. Each method command sets `MKL_NUM_THREADS`, `NUMEXPR_NUM_THREADS`, `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, and `RAYON_NUM_THREADS` to 1.

The earlier develop pin `179e90f29a3b2cbd4ea5804a5c4c132ab19acba4` for that same Pt-island catalog remains in `results/campaign/rgsaddle-develop-179e90f2-pt-island.csv`, `results/campaign/rgsaddle-develop-179e90f2-pt-island-timing.json`, and `results/campaign/rgsaddle-develop-179e90f2-pt-island-hardware.json`. The eOn argv path for that arm is a local prefix of conda-forge package `eon` 3.5.0 build `np2py312h3e7f63d_0`. `eonclient --version` prints `3.5.0 (7ec1840)`, where `7ec1840` identifies the conda-forge feedstock commit rather than an eOn source commit. The source is the public release tarball of tag `v3.5.0` (`d9cc6c5bee432d625eb6c56d7ea74b723a37ee3b`). The package url, tarball sha256, and feedstock sha are in `results/campaign/rgsaddle-develop-179e90f2-eon-provenance.json`.

The rgmin and rgsaddle codes are built from source at the commits in `codes/registry.toml`.
Both `Cargo.toml` files set `edition = "2024"` and `rust-version = "1.88"`, so the build needs Rust 1.88 or newer.
Cargo 1.83 stops at the manifest with ``feature `edition2024` is required``.
The Python packages of both are nanobind extensions built by `scikit-build-core`.
That build also needs the Python development headers, `Python.h`, from `python3.12-dev` on Ubuntu for Python 3.12.
Without them CMake stops with `Could NOT find Python (missing: Development.Module Development.SABIModule)`.
It needs a C++17 compiler and CMake 3.15 or newer as well.
The runner imports `rgmin` as that Python package.
It loads rgsaddle as `librgsaddle.so` from `cargo build --release`, which needs only Rust.
The band runs read the library path from `RGSADDLE_LIBRARY`, and the minimum-mode runs read it from `RGSADDLE_LIB`.

## Lennard-Jones 38 L-BFGS mean

`results/campaign/eon-client-lbfgs-m20.dat` is:

```
force_calls 201
force_calls_min 100
force_calls_max 551
nfailed 0
code eOn
code_version 3.5.0
algorithm LBFGS
template eon-client/lbfgs-m20
```

That file is eOn 3.5.0, commit `4d8b34baf1ba8d2d980df29838bac1f969d1662c`, on all 1000 starts in `problems/minimization/lj38.toml`. The stop is the Euclidean norm of the force at 0.01, or 10000 force calls. Limited-memory Broyden-Fletcher-Goldfarb-Shanno (L-BFGS) memory is 20, the client's stock default (`lbfgs_t::memory` in `ParametersOptions.h`).

Build `eonclient` from that commit of <https://github.com/TheochemUI/eon>. In an activated environment from that tree:

```bash
meson setup builddir --prefix="$CONDA_PREFIX" --libdir=lib --buildtype release
meson install -C builddir
command -v eonclient
```

A run prints `Eon version 3.5.0`. `pip install pyeonclient` is a different interface that leaves L-BFGS memory unset, and the campaign skips it.

From this repository, with `eonclient` on `PATH`:

```bash
uv run optbench run minimization/lj38 eon-client/lbfgs-m20 \
  --workers 4 \
  --output benchmark.dat
```

The command uses `eonclient` from `PATH`. `--client` or `EONCLIENT` overrides that. A template may declare auxiliary run files with `[[inputs]]`: each entry names a `source` and an optional `target` path inside the run directory. A relative `source` is resolved from the repository root. The global-optimization templates stage the archived `in.lammps` that way. One line does both the binary and the Python command, which is the pixi-and-uv form:

```bash
pixi exec --spec eon --spec uv -- uv run optbench run \
  minimization/lj38 eon-client/lbfgs-m20 \
  --workers 4 \
  --output benchmark.dat
```

The recorded 201 is commit `4d8b34baf`. Read the version line the client prints before treating another build as that score.

`templates/eon/` is main, commit `1d71c944501832bfafb955ffe13b9aae50c8efd4`, the merge of pull request 776. The version string is 3.6.0. `eon/lj38-lbfgs` is L-BFGS at the struct defaults, including memory 20 and `lbfgs_accept = energy`. `eon/lj38-lbfgs-m100` changes only the memory to 100. Both set the problem stop. The same pair for Morse bulk is `eon/morse-lbfgs` and `eon/morse-lbfgs-m100`. L-BFGS keys sit in `[LBFGS]`. A run writes `benchmark.dat` and `benchmark.starts`, one JSON object per geometry, failures included. The same commit has a default and a memory-100 template for the Pt-heptamer Nudged Elastic Band (NEB), the LJ38 and Pt-island double-ended bands, and the LJ38 and Pt-island dimer saddle searches. `uv run optbench eon-job neb-pt-lbfgs` runs one of those. The NEB and saddle means follow the archived report: a counter under the cap stays in the mean, and `nfailed` counts a termination reason other than 0. The heptamer mean divides `force_calls_neb` by 8. The 3.5.0 and Subversion (SVN) templates are unchanged. `--workers` is the number of client processes. The default is 1. The problem file names `website/minimization/lj38/lj38-clusters.tgz`, and the manifest stores that archive at `inputs/sha256/86bf774955b906c486d37282c48e42628e8fe4af3579222f6e07fcf5913157b1/lj38-clusters.tgz`. The command unpacks it. `--work` chooses the scratch directory. The default is next to `--output`.

`benchmark.dat` is the result. `force_calls` is the mean over starts that finished under the cap. Compare it to the file quoted above.

A directory passed as `--geometries` runs only the `.con` files in that directory to check the client locally, while the published mean uses all 1000 starts.

## Rerunning additional scores

Each command writes one `benchmark.dat`. The published copy is under `results/campaign/` in the Hugging Face dataset.

Morse bulk is 100 starts, force norm 0.001 eV/Ang, cap 10000. The same `eonclient` and `eon-client/morse-lbfgs` produce mean 52:

```bash
uv run optbench run minimization/morse-bulk eon-client/morse-lbfgs \
  --workers 4 \
  --output morse-lbfgs.dat
```

The Morse geometries are `inputs/sha256/db1ed9c0a17de8c1cf7dbf55f8b1d2baed263ad8686adacf5e892758d3497d8b/morse-bulk.tgz`. The other Morse templates are `eon-client/morse-cg`, `eon-client/morse-fire`, and `eon-client/morse-sd`.

pele 0.1.2 is <https://github.com/pele-python/pele>. The driver imports `pele.optimize._lbfgs_py.LBFGS` and `pele.potentials.LJ`. Install that release, extract the same Lennard-Jones archive, and run every archived memory and step cap:

The script declares its own dependencies. `uv run` installs them for that file:

```bash
tar -xzf inputs/sha256/86bf774955b906c486d37282c48e42628e8fe4af3579222f6e07fcf5913157b1/lj38-clusters.tgz -C "$WORKDIR"
uv run optbench/pele_lj38.py \
  --geometries "$WORKDIR/lj38-clusters" \
  --output-dir "$WORKDIR/pele" \
  --workers 4
```

Memory 100 at step 0.2 averages 178 calls. The 2014 file is 179. The other six files are `results/campaign/pele-0.1.2-lbfgs-*.dat`. Those files counted `result.nfev` on pele's Lennard-Jones potential.

`templates/pele/` is pele 0.1.2 at commit `b7081b932a060be11342fbe8287ac35da8ada879`, built from source. Limited-memory Broyden-Fletcher-Goldfarb-Shanno (LBFGS), MYLBFGS, Fast Inertial Relaxation Engine (FIRE), and steepest descent call the runner potential. The stop is the Euclidean norm from the problem file. One row is:

```bash
uv run optbench run minimization/lj38 pele/lj38-lbfgs \
  --workers 4 \
  --output results/campaign/pele-lj38-lbfgs.dat
```

Sella 2.6.0 needs `sella==2.6.0` and ASE. The findings row is the constructor default, stopped at force norm 0.001 or 1000 steps. The geometry set has 200 starts and the cutoff is 40.

```bash
uv run --group campaign optbench run tsopt/LJ38 sella/lj38-ts-default \
  --workers 4 \
  --output results/campaign/sella-2.6.0-lj38-ts-default.dat
```

The recorded file is `results/campaign/sella-2.6.0-lj38-ts-default.dat`: mean 69, with no failed start. Sella 0.1.1 was mean 69.55 with none failed. Those 0.1.1 rows stay in the same tables as the later rows.

ASE 3.29.0 and Sella 2.6.0 templates live under `templates/ase/` and `templates/sella/`. A default row is the library constructor. An adjusted row is the archived script when one exists, and it stays on the ranked table. The tuning column shows the settings. Force calls are calculator evaluations counted by the runner, for both codes. The ranked set is:

```bash
uv run --group campaign optbench campaign-ase --workers 4 --output-dir results/campaign
```

One template is the same command as the eOn runs, with the template id in place of `eon-client/lbfgs-m20`:

```bash
uv run --group campaign optbench run minimization/lj38 ase/lj38-lbfgs-default \
  --workers 4 \
  --output results/campaign/ase-3.29.0-lj38-lbfgs-default.dat
```

The per-start file is the `.starts.jsonl` next to that `benchmark.dat`. Any run that hits the cap, raises an exception, or finishes with a force above the problem stop counts as a failure and stays in that file. The dimer templates are excluded from `campaign-ase`, since they are single-ended searches rather than the Pt-island saddle catalog.

Pt-heptamer NEB is 13 bands, Morse, eight images. The band method has to be the one named in the template. `eon-lbfgs` averages 40:

```bash
uv run optbench neb \
  --entry archive/entries/neb/Pt-heptamer/eon-lbfgs \
  --minima inputs/sha256/135c83a17e5a1769182e9a6cdb3ad98657a62a6cd20ef8ae0440e876e24c5e1b/minima.tgz \
  --work "$WORKDIR/heptamer-lbfgs" \
  --output heptamer-lbfgs.dat \
  --workers 4 \
  --version 3.5.0
```

The same command with `eon-cg`, `eon-fire`, or `eon-qm` is the other three rows. CG is 142, FIRE is 85, QuickMin is 165.

The LJ38 climbing-image band is 50 reactant-product pairs and `potential = lammps` with `in.lammps` cutoff 40. eOn 3.5.0 loads `liblammps.so` at run time, so put a LAMMPS build on `LD_LIBRARY_PATH` before running these entries. The Morse heptamer runs use the built-in Morse potential instead.

```bash
uv run optbench pairs \
  --entry archive/entries/double-ended-saddle-search/lj38/eon-ci-neb \
  --coords inputs/sha256/d1c74db6a00956a4e30487fb80e6331b9515e5f93bba1c6f823e38c3b2986dfc/coords-con.tgz \
  --work "$WORKDIR/ci-neb" \
  --output ci-neb.dat \
  --workers 4 \
  --count 50 \
  --version 3.5.0
```

`eon-ci-swdneb` is the doubly nudged row. A start at or above 2500 force calls is left out of the mean. The climbing-image mean is 809 with 2 failures. The doubly nudged mean is 708 with 5 failures.

Those archived climbing-image means come from the Henkelman client at revision 2549 of <https://theory.cm.utexas.edu/svn/eon>.
A checkout of older revisions fails where historical paths are gone.
A whole-tree `svn export` of revision 2549 stops on E175013 (HTTP 403) at a different file on each try, and it leaves incomplete `svn-XXXXXX` files in the tree.
Single-file requests at the revision succeed.
`codes/eon-svn/fetch.sh` fetches the revision that way, one file per request.
It checks each file's size and sha256 against `codes/eon-svn/r2549.manifest` and sets the svn:executable mode.
A file that already matches is kept, so a second run resumes.
The manifest lists all 1037 files of the revision.
It was built from `svn list -R -r 2549` and one request per file, and every size and the server's own sha1 and md5 for each file agree.
No file sets svn:keywords or svn:eol-style, so those are the bytes an export writes.
The manifest's seven `POTCAR` files are Vienna Ab initio Simulation Package (VASP) pseudopotentials under the VASP license.
They are inputs of the VASP examples and of the `client/tests/vasp` test, outside the client build.
`fetch.sh` leaves them out unless it is given `--with-potcar`, and the check below skips them too.
The fetched tree has no `.svn` metadata.
`client/version.sh` takes the version from `svnversion`, so there it writes `Unversioned directory`, or `unknown` without svn.
Write `client/version.h` by hand and keep it with `make -o version.h`:

```bash
codes/eon-svn/fetch.sh "$SRC"
grep -v '^#' codes/eon-svn/r2549.manifest | awk '$4 !~ /(^|\/)POTCAR$/ {print $1 "  " $4}' | (cd "$SRC" && sha256sum -c --quiet)
cd "$SRC/client"
printf 'static const char VERSION[] = "2549";\nstatic const char BUILD_DATE[] = "%s";\n' "$(date)" > version.h
make -o version.h
./eonclient -v
```

That tree still names a quantum Sutton-Chen (QSC) potential whose sources are absent from the revision, so the QSC references have to come out of the build or the link fails.
The `svn:externals` entry on `client/potentials` points QSC at <https://theory.cm.utexas.edu/svn/qsc/c> with no revision, and the manifest leaves it out.
The binary should report `r2549`.
Minimization templates under `templates/eon-svn/` use `lj_cluster`.
The runner rows for the other problems name `ljcluster`, `lj_cut`, `lammps`, or `morse_pt` and run through `ext_pot`.
The 3.5.0 templates use `ljcluster`.

A problem has one potential. Rows on another potential stay off the ranked table. `problems/tsopt/LJ38.toml` lines 8-13 and `problems/lowest-eigenvector/lj38.toml` lines 8-13 are Lennard-Jones, epsilon 1, sigma 1, cutoff 40, with periodic boundaries off. `problems/double-ended-saddle-search/lj38.toml` line 20 and `problems/double-ended-saddle-search/lj38_2ts_separation.toml` line 18 set `potential = "lj"`, which is that same unshifted cutoff. The lane rows on those problems use that kernel and stay ranked. The published `ljcluster` rows (shifted, cutoff 15) on `tsopt/LJ38`, `lowest-eigenvector/lj38`, and `lj38_2ts_separation` are unranked. The published `de-lj38` rows use the archived `lj/cut` cutoff 40 and stay ranked; their max iteration count is 8000, and the lane climbing-image rows use 1000. `problems/tsopt/pt-island.toml` lines 8-15 and `problems/saddle-search/pt-island.toml` lines 8-15 are `morse/smooth/linear`, cutoff 9.5, periodic in x and y. The lane rows match that and stay ranked. The published Pt tsopt rows use r2549 `Morse::force` and are unranked. `problems/double-ended-saddle-search/pt-island.toml` line 17 and `problems/neb/Pt-heptamer.toml` line 17 set `potential = "morse_pt"`. That name is the shifted Morse in `optbench/pes.py` lines 3-6 and 45-67: cutoff 9.5, pair energy zero at the cutoff. The lane double-ended and NEB templates were rerun on r2549 `Morse::force` with the Fortran binary. Against the smooth-linear starts, counts changed on 35, 43, 48, 49, and 52 of the 59 Pt double-ended starts for climbing-image NEB, doubly nudged climbing image, dimer, Lanczos, and improved Lanczos. Among the 13 NEB pairs, changes occurred on 1, 1, 3, and 1 pairs for CG, FIRE, L-BFGS, and QuickMin. Both hTST Pt passes changed and remained separate from the published ids. The published climbing-image rows set spring 5 and `climbing_image_converged_only`, whereas the lane rows leave those unset, so the starts represent different methods. On those two problems, 3.5.0 rows using `morse/smooth/linear` stay unranked. `hTST/Pt` has no potential block; the archive ini sets `morse_pt`, and those lane rows were rerun on `Morse::force`. They stay off the ranked table because success is one qualifying saddle. `eon-client/htst-pt-dimer-lbfgs` and `eon-client/htst-pt-lanczos-lbfgs` are 13 shifted-Morse barrier windows on eOn develop 4c1b814f. The runner counter and the problem cap of 20000000 apply. Every window succeeded. Dimer median 586508, PAR-2 671526.4615384615. Lanczos median 580349, PAR-2 607392.5384615385. `tsase/htst-pt-quench-stock` is one confirmation under that cap. The PotServer total is 1712105, below 20000000, so PAR-2 is 1712105; this single confirmation stays separate from the 13 barrier-window sample. `hTST/Al` and the accelerated-md rows use the r2549 Embedded Atom Method (EAM) aluminum potential and stay off the ranked table. `globalopt/lj38.toml` has no potential block. The 2014 `in.lammps` is `lj/cut/opt` cutoff 40, which is the lane kernel. Basin hopping, seed 314159, has all 100 starts. The per-start wall budget is 21600 s. The force-call cap is still 2000000. Ninety-eight r2549 starts reached -173.928427. Starts 69 and 72 stopped at that cap. The success-only mean is 529113 and the PAR-2 mean is 598530. The 3.5.0 basin-hopping row has 100 starts, all below the stop. Its success-only mean and PAR-2 mean are 503146. This r2549 binary links libgfortran and the Fortran potentials, including Aluminum, Lenosky, SW, and Environment-Dependent Interatomic Potential (EDIP), built with Fortran enabled and LAMMPS unlinked. The 3.5.0 lane rows use commit 4d8b34baf1ba8d2d980df29838bac1f969d1662c rather than the conda binary that prints 3.5.0 (7ec1840). Hyperdynamics bond boost uses bb_dvmax 0. The runner caps Adaptive Kinetic Monte Carlo (AKMC) rows at 4 passes, short of 27 good saddles, so the PAR-2 of that incomplete catalogue is the cap penalty and the runner calls stay in the start file. The minimization rows stay as recorded. mlopt is neural-network training and was left out. tip4p has no runner kernel. lj100-binary has no binary-LJ kernel. lj75, lj98, and lj150 have no stated minimum or force-call success rule. standard_aladatom has no geometry, cap, or success rule beyond rate metrics. Minima hopping start 0 used 2000000 runner calls in 3600 s and stopped at lowest monitoring energy -173.25238, above the -173.927427 target, leaving that run unscored.

## What a template may set

The problem file defines the stop and the geometries. The template configures only the client. eOn 3.5.0 and SVN r2549 read different keys. A key in the wrong section is ignored, not applied.

eOn 3.5.0, `templates/eon-client/`:

- QuickMin reads `time_step` from `[QuickMin]`. FIRE reads `time_step` and `time_step_max` from `[FIRE]`. The same keys under `[Optimizer]` do nothing.
- Steepest descent reads `sd_alpha` and `sd_twopoint` from `[SD]`.
- L-BFGS reads `lbfgs_memory` from `[LBFGS]`, or from `[Optimizer]` when `[LBFGS]` is absent.
- A nudged elastic band reads `opt_method` from `[Nudged Elastic Band]`. With that key absent the band is L-BFGS, including when `[Optimizer]` names CG, FIRE, or QuickMin. `converged_force` on `[Optimizer]` supplies the band tolerance whenever the band section omits one.

SVN r2549, `templates/eon-svn/`:

- `sd_alpha`, `sd_twopoint`, and the QuickMin `time_step` are read from `[Optimizer]`.

`uv run optbench neb` and `uv run optbench pairs` copy an archived `[Optimizer]` timestep into `[QuickMin]` or `[FIRE]`, and copy `opt_method` into `[Nudged Elastic Band]`, then run that entry's `report.sh`. The values stay the archived values.

The LJ38 minimization templates name `ljcluster` or `lj_cluster` and omit the problem cutoff of 40. Every pair in that cluster is inside the cutoff, and the all-pairs potential matches the archived means. A geometry whose pairs reach the cutoff has to use `lammps` and the archived `in.lammps`, as the climbing-image command does.

## The two boards

`oracle/published.jsonl` stores the published molecular rows.
Those rows cover the small-molecule saddles.
They also cover the Baker-Chan and Birkholz-Schlegel reactions.
They also cover LJ55 and the Cambridge Morse clusters.
`python -m optbench.published` rebuilds it from `archive/published`.
The rank averages every start.
An unfinished start counts as twice the cap.

`oracle/entries.jsonl` stores every `benchmark.dat` from branch `main` of <https://gitlab.com/optbench/optbench> at commit `0f26b796`. The archived LJ38 minimization mean counts every run under 10000 force calls as a success. A new run is a success only when the force norm is at or below the problem value and the call count is under the cap. Both rules are in `problems/minimization/lj38.toml`. The reference entry is `archive/entries/minimization/lj38/eon-cg`.

An archive row's run count is the entry's own.
An hTST `benchmark.dat` gives it on the `average over N` line after the ranked mean.
Where `benchmark.dat` gives none, `oracle/counts.toml` gives the count, what was counted, and the entry script that states it, and `check` fails when a count names no entry or no source.

`oracle/corrections.toml` names an archived field that the entry's own run script contradicts.
It gives the archived value, the value the board reads, and the source.
The archived file stays as it is, and `check` fails when the archive no longer has the recorded value.

`oracle/differences.toml` names an archived row whose values differ from the table of J. Chem. Theory Comput. 10, 5476 (2014) that prints them.
It gives the archived and printed values, the note the board prints beside the row, and the evidence for that note.
The row still ranks on its archived values, and `check` fails when the archive no longer has them or when they match the printed values.

The front page shows each result whose status is `sota` and whose commit is the present source in `codes/registry.toml`. The archive page keeps the 2014 scores plus later passes outside that rule. A local `benchmark.dat` is a score whether or not it has been added to the front page. Adding it there means a `results/*.json` record with `optbench.result/v1`, the problem geometries, and the pinned commit.

To populate that archive, `uv run optbench import-archive ARCHIVE` rebuilds the oracle and the geometry store from a bare clone of the public GitLab project while leaving existing problem files untouched.

## Version 2 score

The 2014 mean leaves out failures. The runner score keeps them, at twice the cap. It is specified in `docs/design/decision.md` and `docs/v2.md`, and the in-process wrapper is `docs/harness.md`.

In that runner wrapper, a force call is one entry to `HarnessCounter`. ASE, pele, and Sella are charged through that counter. A compiled client reaches the same counter: eonclient through the `ext_pot` bridge in `optbench.extpot`, and an rgpot client through `RgpotCounter.calculate`. `uv run optbench run` still writes `benchmark.dat` from the client's own counter, and the per-start file next to it is marked `counter` `client`, outside v2 scoring. `uv run optbench validate-counter` runs a subset check confirming that the server count matches eonclient, separate from a published mean.

Under that v2 scoring counter, a success stays under the cap, meets the force stop, and, when a reference is supplied, has Hessian index 0 for a minimum or index 1 for a saddle, with the energy and Kabsch root-mean-square deviation (RMSD) inside the tolerances. A failure costs `2` times the cap. The table shows that PAR-2 mean, and the median and interquartile range with a bootstrap of 2000 resamples seeded by `20261015`. The success-rate interval is computed alongside those numbers and omitted from the table columns.

In that same table, Pt-island cost is force calls in a repetition divided by the searches in
that repetition.
`eon-client/lbfgs-m20` is `tuning` `default`.
`eon-client/lbfgs-m100` is `tuning` `tuned`.
A tuned row ranks on the board and keeps the stored word `tuned`.

Aside from any tuned board row, `optbench quadratic` writes `results/quadratic/quadratic.json` to check the counter and score on a quadratic bowl rather than a Lennard-Jones campaign. Campaigns on Lennard-Jones run on `workstation-a` with `BENCH_HOST_LABEL=workstation-a`. A new result records that label as its machine, defaulting to `unspecified` when unset. `docs/harness.md` lists where the label is written.

## Statistics

`benchmark.dat` keeps the rounded mean as the 2014 record. A v2 measurement is an asv track. Force calls, the success bit, and the four failure classes are `track_*` values. Wall time is `time_*`. The parameters are the seed and the start. `results/asv` is asv's result tree, one directory per machine label with `machine.json` in it, and one file per commit and environment in that directory. `uv.lock` pins `asv==0.6.6` and `asv-runner==0.3.1`. `environments/eon-3.5.0.yml` pins the conda-forge eOn binary. `docs/asv.md` is how another unit adds a code. `docs/asv-gaps.md` is the upstream list.

The environment type is `uv-pip`, from `optbench.asv_uv`. It creates the environment with `uv venv` and installs with `uv pip`. The stored quadratic sample is that environment. eonclient is outside that environment. The six Lennard-Jones 38 classes in `benchmarks/bench_lj38.py` skip unless `OPTBENCH_ASV_EON=1`, and the default grid is one start unless `OPTBENCH_ASV_FULL=1`.

```bash
export BENCH_HOST_LABEL=workstation-a
uv run optbench asv-machine
uv run python -m optbench.asv_launch machine --yes --machine xeon-8c
uv run python -m optbench.asv_launch run --machine xeon-8c COMMIT^! -b quadratic
uv run optbench statistics --output results/validation/statistics.json
uv run asv publish
```

In that environment, `xeon-8c` is the machine of the stored results under `results/asv/xeon-8c`. Without `--machine`, `asv run` writes a new folder named after the host. Step 7 of `docs/asv.md` uses the launcher, which writes every field of that archive machine. Upstream `asv machine --yes --machine NAME` stores only the name.

`optbench asv-machine` stores `BENCH_HOST_LABEL` for a new result and sets every other machine field to `unspecified`. Campaign runs set `BENCH_HOST_LABEL=workstation-a`. With `--machine`, asv uses that label instead of the host name, and the new files go under `results/asv/<label>/`, keeping the `xeon-8c` archive intact. `optbench statistics` reads the saved tracks. When more than one machine directory has quadratic tracks, `--machine` picks one. The saved file comes from `asv run` without `--quick`.
`optbench.asv_launch` records the BLAS pools that the asv server starts with (`docs/asv.md`, Launcher).
It also pins BLAS to one thread before asv loads NumPy (`docs/asv.md`, Threads).
CI runs `uv run optbench asv-machine` and `asv run --machine unspecified` on one runner. The quadratic comparison is written under `results/asv-ci`, not into `results/asv`. The comment is posted from `.github/workflows/asv-comment.yml`.

## Build the site

Org-mode under `docs/orgmode` is the prose. `uv run python -m optbench.site` writes the rank tables. Emacs exports the org to reStructuredText, and Sphinx builds the HTML. Since Emacs sits outside Python packaging, the site build stays on pixi:

```bash
uv run optbench results fetch
pixi run -e docs html
```

Open `docs/build/index.html`.

The PNG and WebP thumbnails under `docs/source/_static/board` are drawn during this build.
They are the files the published pages serve from `_static/board/`.
Run `uv run optbench board render` to draw them in a checkout.
The SVG files stay in git, while the thumbnails stay untracked.

The hosted test run is `uv run pytest` and `uv run optbench check`. A published score uses every start in the problem. SoftSaddle is a MATLAB batch in `.github/workflows/softsaddle-check.yml`: the workflow compiles `libmorse`, `libdavidson`, and `liblanczos`, then runs two searches with a 600 second cap. That batch leaves the April 2019 score of 423491.1 force calls in `softsaddle/entry.toml` as the archived number.

## License

OptBench uses the MIT License, named for the Massachusetts Institute of Technology (MIT).
[LICENSE](LICENSE) contains the license text.
The source distribution leaves out `softsaddle/upstream`, `codes/gmin`, and `archive/entries`.
Those trees contain third-party files that carry other licenses in their headers or carry no license notice.

## Contact

Questions, bug reports, and requests for a new code or problem go to the GitHub issue tracker.
The tracker is <https://github.com/lode-org/optbench/issues>.
It is the one place to ask about this repository and the site.
A report about a score helps most when it names the problem id and the template id.
It should also attach the `benchmark.dat` that the run wrote.
A report about a client build also needs the version line that the client prints.
A vulnerability goes to the address in [SECURITY.md](SECURITY.md) instead.

## Citation

Cite this repository and the commit you used.
[CITATION.cff](CITATION.cff) records that entry, and GitHub shows it as "Cite this repository".
For the 2014 suite named in the synopsis at the top of this file, cite J. Chem. Theory Comput. 2014, 10, 5476-5482 (doi:10.1021/ct5008718) as well.
That request covers the suites the synopsis already ties to the paper.
Later suites in this repository stay outside that request.
Surnames, the journal abbreviation, the year, the volume, and the pages in `CITATION.cff` match the synopsis.
Given names, the article title, and the issue number sit outside the synopsis.
The file records those extra fields without a publisher check.
`CITATION.cff` leaves the license key unset.
The Massachusetts Institute of Technology (MIT) License already lives in [LICENSE](LICENSE).
A score taken from the board also names its code, its version, and its template id.

## Contributing

[CONTRIBUTING.md](CONTRIBUTING.md) lists the checks that a pull request runs and where a newsfragment goes.
[CHANGELOG.md](CHANGELOG.md) lists the changes of each version.

## Contributing with kitline

A kit is an mbox of the commits plus a bundle of those same commits.

Run `kitline stamp` on the message file, then commit the output it prints.

```bash
kitline stamp -F msg > stamped
git commit -F stamped
```

`kitline stamp -F msg` reads `msg` and prints that message with one `Kitline-Change` trailer.
One commit carries one trailer.

Each review round grades the heads against `main` and reads the trailer.

```bash
kitline triage . --trunk main --out plan.org
kitline track
```

`kitline triage . --trunk main --out plan.org` writes `plan.org` from the checkout.
`DROP` is already upstream.
`STACKS` groups the heads that remain.
`ORDER` lists a parent before its child.
`kitline track` prints the `Kitline-Change` id on `HEAD`.
A revision argument names the commit to read.

A new optimizer row starts from a pin in `codes/registry.toml` and a template under `templates/`.
`optbench/campaign.py` loads `templates/<id>.toml`.
The template needs `id` and `engine`.
`run` follows `engine` to a runner in that module, or to `optbench.engines.find` for a module in `optbench/engines`.
The problem file under `problems/` states the stop and the geometries.
The template states the client.
A module in `optbench/engines` exposes `ENGINE`, `available`, and `run`.
`optbench/engines/__init__.py` imports those modules and registers them in `_MODULES` and `ENGINES`.
The pin is a separate entry in `codes/registry.toml`.
The template is a separate file under `templates/`.
`uv run optbench run PROBLEM TEMPLATE` writes `./benchmark.dat` on every start in the problem.
`uv run optbench run PROBLEM TEMPLATE --output results/campaign/NAME.dat` writes that file under `results/campaign/`.
`optbench/board.py` reads the files in `results/campaign` and the tracks in `results/asv`.
`uv run python -m optbench.site` writes the rank tables under `docs/include/` and `docs/orgmode/generated/`.
`uv run optbench check` compares those tables with the board.
It fails when the template `code` and `commit` name no pin in `codes/registry.toml`.
`docs/asv.md` lists the steps that add an asv track for the pin.
`uv run optbench board` writes the ranked table.
A ranked row is one code, one version, and one method or preset. Adjusted settings stay on the ranked table.
A row with fewer starts than the problem's full set stays off the ranked table.
`docs/design/par2.md` defines `tuning`. Adjusted settings stay on the ranked table.
