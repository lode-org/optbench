# asv

asv is the measurement store. A result file is keyed to the commit asv checked out, the environment that ran it, and the machine record next to it. The v2 score reads those tracks directly from one canonical store.

For that asv store, `asv==0.6.6` and `asv-runner==0.3.1` are pinned in `pyproject.toml` and `uv.lock`. The benchmark classes use asv-runner's `track_*` and `time_*` discovery. The comparison comment is posted from `.github/workflows/asv-comment.yml`. Gaps that would otherwise be local forks are `docs/asv-gaps.md`.

## Where the results live

We find that the Hugging Face dataset [HaoZeke/optbench-results](https://huggingface.co/datasets/HaoZeke/optbench-results) stores the published asv result files for `uv run optbench results fetch`.
`uv run optbench results fetch` writes them back under `results/asv`.
`results/store.toml` names the dataset and the revision.

## Where each file is kept

| Path | Role |
| --- | --- |
| `asv.conf.json` | `environment_type` `uv-pip`, `results_dir` `results/asv` |
| `uv.lock` | The Python environment asv installs, including the asv pin |
| `environments/eon-3.5.0.yml` | conda-forge pin for the eOn 3.5.0 binary |
| `environments/eon-develop.yml` | Python pin for the eOn develop source build (source-only, outside conda) |
| `environments/eon-svn.yml` | Python pin for the eOn Subversion (SVN) r2549 source build (source-only, outside conda) |
| `environments/ogolem.yml` | Python pin for the OGOLEM source build (source-only, outside conda) |
| `environments/vcsqnm.yml` | Python pin for the vc-SQNM v1.3 source build (source-only, outside conda) |
| `benchmarks/` | The suite asv-runner imports |
| `results/asv/<label>/machine.json` (Hugging Face) | The machine record for one `BENCH_HOST_LABEL` value. `machine` is the label and `os`, `arch`, `cpu`, `num_cpu`, and `ram` are `unspecified` |
| `results/asv/<label>/<commit[:8]>-<env>.json` (Hugging Face) | Track values for that commit on that machine |

`results/asv` has one directory per machine label. The archived directory `results/asv/xeon-8c` keeps the 8-core Xeon machine record. A result inside a directory has to name the same machine as its `machine.json`, or asv skips it, so those archived results stay in `xeon-8c`.

`html_dir` stays `.asv/html` and is not committed. `asv publish` rebuilds it from `results/asv`.

`optbench.asv_uv.Uv` is the `uv-pip` environment. Upstream `asv.plugins.uv.Uv.matches` fails during discovery, and that plugin installs with pip; both gaps are documented in `docs/asv-gaps.md`. This module bridges environment creation until upstream fixes land, leaving statistics in `score_v2`. asv resolves `install_command` inside the environment's `bin`, so the environment also installs `uv==0.13.9` and `asv.conf.json` can call `uv pip`.

## Adding a code

1. Pin the code commit in `codes/registry.toml`. The eOn 3.5.0 pin is tag `v3.5.0`, commit `d9cc6c5bee432d625eb6c56d7ea74b723a37ee3b`. Scores recorded on `4d8b34baf1ba8d2d980df29838bac1f969d1662c` keep that commit. A conda binary's printed token identifies the feedstock commit rather than the source commit.
2. If the code is a conda package, add `environments/<name>.yml` with the version and omit build strings. A source build outside conda still gets its own yml separate from the 3.5.0 file, leaving the package out. Since asv uses one `environment_type` per run and lacks a per-benchmark environment attribute, the yml is the pin and `asv run -E` selects it (see `docs/asv-gaps.md`). `environments/eon-develop.yml` is that source pin, and the develop classes call `EONCLIENT`.
3. Copy `benchmarks/quadratic.py`.
   `param_names` is `["seed", "start"]`.
   `measure` returns the `record_start` dict.
   Set `cap` on the class.
   The result row omits any cap field and yields raw counts for the board.
   The board scores the track with the problem's `max_force_calls`, as it scores a campaign file.
   For a problem that states no cap, the class `cap` scores the track.
4. Inherit `optbench.asv_tracks.TrackedSearch`, or copy its methods. Import it as `_TrackedSearch`, since asv lists every public class of the module, imported ones too. `track_*` returns a float. Set `.unit` on the function (`force calls`, `fraction`, `count`). A dict with `samples` and `number` is a timing result, and asv replaces the value. `time_search` is the wall clock.
5. Set `repeat = 1`, `rounds = 1`, `number = 1`, `sample_time = 0`, `warmup_time = 0`. `repeat == 0` means up to ten repeats.
6. Commit the benchmark. `asv run` installs that commit. Uncommitted edits stay out of the measured run.
7. `uv run python -m optbench.asv_launch machine --yes --machine xeon-8c` once on the machine.
   The stored machine is `xeon-8c`.
   That writes every field to `~/.asv-machine.json`.
   Upstream `asv machine --yes --machine NAME` stores only the name (gap 9 in `docs/asv-gaps.md`).
   Without `--machine`, asv names the machine after the host, and `asv run` writes a new folder beside `results/asv/xeon-8c`.
   The stored copy is `results/asv/xeon-8c/machine.json` in the Hugging Face dataset.
   A new result that is not that archive sets `BENCH_HOST_LABEL` and runs `uv run optbench asv-machine`.
   Campaign runs set `BENCH_HOST_LABEL=workstation-a`.
   That entry names the machine with the label and sets `os`, `arch`, `cpu`, `num_cpu`, and `ram` to `unspecified`.
   Use it in place of `asv machine --yes`, which on asv 0.6.6 fills every field from the host and names the machine after the host.
8. `uv run python -m optbench.asv_launch run --machine xeon-8c <commit>^! -b YourClass`.
   The launcher pins BLAS to one thread before asv starts.
   See Threads below.
   Leave out `--quick`.
   On asv 0.6.6 a quick run still writes `results/asv`.
   The help text says it does not.
   That is `docs/asv-gaps.md`.
   The stored file is the run without `--quick`.
   A new label passes the same label to `asv run --machine` and writes alongside `results/asv/xeon-8c` under `results/asv/<label>/`.
9. Upload the new files with `uv run --group store optbench results push`. The run writes them to `results/asv/<label>/` and updates `results/asv/benchmarks.json`. The push pins the new dataset revision in `results/store.toml`, and that pin is committed.
10. Score with `asv.results.iter_results` and `Results.get_result_value`, then `score_v2`. `optbench.asv_score` does that for the quadratic sample. Parameter strings in the result JSON are wrapped in `repr` quotes; the reader unwraps them with `ast.literal_eval`. `uv run optbench statistics` refuses to write a document when those tracks are absent. It also refuses when `--machine` is not given and more than one machine directory has quadratic tracks, and the machine directory it reads has to hold one quadratic result.

`benchmarks/pending.py` has one skipped class per registry code, named `Pending` and the code.
Its problems are the ones that no class measures yet.
Each pending class has `track_force_calls` and `time_search` only.
`setup` raises `NotImplementedError`, which asv-runner stores as NaN.
A pair leaves its pending class when a real class measures it, and `pending.covered` lists those pairs.
The Lennard-Jones classes in `benchmarks/bench_lj38.py` are separate: they call eonclient when `OPTBENCH_ASV_EON=1`.
The default parameter list is one seed and the first geometry.
`OPTBENCH_ASV_FULL=1` selects all 1000 starts.
It is read at import, so it has to be set in the process that launches asv.

`benchmarks/bench_eon_develop.py` is the eOn develop entry.
Counting uses `HarnessCounter` through the `ext_pot` bridge instead of the client's own tally.
The default parameter list is one seed and the first start.
`OPTBENCH_ASV_FULL=1` selects the campaign grid at import, for every template.
The Pt-island Adaptive Kinetic Monte Carlo (AKMC) classes default to one pass.
With `OPTBENCH_ASV_FULL=1` they run every pass up to the template's `pass_limit`.
A one-start file stays off the published mean.

`optbench.asv_engines` builds the classes for the campaign engines in `optbench/engines`.
Each engine has one `benchmarks/bench_<engine>.py`.
A class is one template on one problem.
Its parameters are the seed and the campaign job name, which is the `start` field of the stored `.starts.jsonl`.
The class runs the job that the engine's `plan` gives `optbench run`, alone in a spawned process.
The default parameter list is the first start, and `OPTBENCH_ASV_FULL=1` selects every start.
Each track runs in a fresh process.
It reads the record that `time_search` stored under `OPTBENCH_ASV_CACHE`.
When that record is missing, the track runs the search.
The force-call cap ends every search, so the class timeout is unbounded.
Run these classes with `--launch-method forkserver`, since the spawn launcher requires a finite timeout.

`benchmarks/bench_ogolem.py` is the OGOLEM genetic algorithm on the globalopt Lennard-Jones problems. The default grid is seed `0` and start `0`. `setup` raises `NotImplementedError` when the jars under `OGOLEM_HOME` are absent. A one-start asv track stays off the ranked table.

The quadratic sample is the run that `results/validation/statistics.json` scores. A subset of Lennard-Jones 38 lives in `results/validation/lj38-counter.dat` for validation only.

## Commands

```bash
export BENCH_HOST_LABEL=workstation-a
uv run asv check
uv run optbench asv-machine
uv run python -m optbench.asv_launch machine --yes --machine xeon-8c
uv run python -m optbench.asv_launch run --quick --machine xeon-8c
uv run python -m optbench.asv_launch run --machine xeon-8c COMMIT^! -b quadratic
uv run optbench statistics --output results/validation/statistics.json
uv run asv publish
uv run asv compare --machine xeon-8c COMMIT COMMIT
```

`asv check` imports the suite. `optbench asv-machine` prints the entry it stored:

```text
machine=workstation-a os=unspecified arch=unspecified cpu=unspecified num_cpu=unspecified ram=unspecified
```

`asv run --quick` is the preflight check before the saved run. Run it first, since asv 0.6.6 rewrites the result file. `asv compare` on one commit compares that commit with itself. With two machine directories, `asv compare` stops and asks for `--machine`. The compare above names `xeon-8c`, the stored archive. A new run passes `BENCH_HOST_LABEL` to `--machine` instead, writing outside `results/asv/xeon-8c`.

For asv params, `collect_provenance` takes the label from `BENCH_HOST_LABEL`, so a statistics run records the label of the machine that scored it. The record leaves out the name of an older directory. The `params` of a result written by `optbench asv-machine` are the label, `unspecified` for the five machine fields, and `python` `3.12`.

## Launcher

`python -m optbench.asv_launch <asv arguments>` runs asv in its own process with the same arguments.
The benchmark server imports NumPy before any benchmark module, and OpenBLAS sizes its pool once, when it loads.
NumPy's pool is therefore sized before the suite loads, and no asv result file records the pools.
Before asv starts, the launcher probes the server's import order in a fresh interpreter under the same environment.
`OPTBENCH_ASV_RECORD=<file>` writes the thread variables, the probed pools, and the asv arguments as JSON.
`results/ase-sella-full/summarize.py --run-env` reads that file.

## Threads

The asv-runner package loads Pympler, and Pympler imports NumPy.
A benchmark module that sets `OPENBLAS_NUM_THREADS` at import is too late for NumPy's pool and in time for SciPy's.
A bare `asv run` then gives NumPy one thread per core and SciPy one thread.
On `sella/de-lj38-default` that moved 4 of the 50 starts, and one of them reached the cap.
The geodesic starting path changes in its last bits.

The launcher sets every variable in `optbench.blas_threads.PINNED` to 1 before it probes, and asv copies that environment into the server.
One thread is what the stored rows ran with.
The launch stops unless every probed BLAS pool runs one thread.
Gap 11 in `docs/asv-gaps.md` says why `asv.conf.json` has no place for the variables.

## Machine file

asv writes `~/.asv-machine.json` back in place at the start of every run, so two asv runs that start together can read it empty.
Each launched `run`, `continuous`, or `find` gets a private file with only the entry it loads, and the shared file is read under a lock on `~/.asv-machine.json.lock`.
A launched `machine` or `update` keeps that lock while it writes.
Start concurrent runs through the launcher.
See gap 10 in `docs/asv-gaps.md`.

## CI

The `.github/workflows/asv.yml` workflow fetches git history, installs Python 3.12.3 and uv 0.13.9, syncs the lockfile, and runs `uv run optbench asv-machine`. CI leaves `BENCH_HOST_LABEL` unset, so the entry is `unspecified` and each `asv run` passes `--machine unspecified`. One runner runs `snakemake --cores 1 asv_compare` from `Snakefile`. A pull request sets base and head commits; a push sets both to the pushed commit and records the quadratic suite without comparison. The comparison writes under `results/asv-ci` via `asv.ci.conf.json`, leaving `results/asv` and `results/asv/xeon-8c` untouched. The benchmark workflow uses read-only repository contents permissions and leaves pull-request comments to the follow-up workflow.

The Snakefile calls `asv run` twice on a `HASHFILE:` list of the two commits, once for `quadratic` timings and once for `quadratic` tracks. Both calls pass `--interleave-rounds`. The timing call also passes `--record-samples`. Neither call passes `--quick` or `--skip-existing`. Timing rounds default to 8, so each timing row keeps a sample list. Eight samples are enough for asv's Mann-Whitney threshold to call a separated shift different. `optbench.asv_gate` reads those two result files. They must name the same machine. A timing row is a regression only when `asv._stats.is_different` says the samples differ and the head median is slower. A single sample leaves a timing row undecided. A track row is exact: any force-call change fails the job. A missing track value, including a pair of missing values, is unmeasured and fails the job. `asv run` returns status 1 when no benchmark is selected, and that status fails the measurement rule. The measurement rule writes `results/asv-ci/compare.txt` and `results/asv-ci/gate.json`. When the decision itself is a failure and both files are non-empty, the measurement rule still succeeds, so those files stay. The next rule reads the decision and fails the build. The benchmark workflow uploads `results/asv-ci/compare.txt` when that file is present, including after a failed comparison, since the upload step uses `if: always()`. `.github/workflows/asv-comment.yml` runs after that workflow when the event is a pull request, including a pull request opened from a fork. Its checkout is the workflow commit. Code from the pull request head never runs there. It can read repository contents and action artifacts, and it can write pull request comments. When the finished run names one pull request, that pull request is used. Otherwise exactly one open pull request must have the measured head. The chosen pull request is fetched again, and a comment is posted only when the fetched head is still the measured head. No match, or more than one, posts nothing and fails the step. `ci/asv_comment.py` places the report in a fence longer than every backtick run in the report. A report over 40000 bytes is rejected. A control character other than a line feed or a tab is rejected. The benchmark job's last step reads `results/asv-ci/gate.json`. `check.yml` is still the oracle and pytest job.

The job sets the variables in `optbench.blas_threads.PINNED`, so the asv that the comparison starts already has them.
