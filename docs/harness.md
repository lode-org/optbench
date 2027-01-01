# Benchmark runner

The runner lives in this repository. `uv run pytest` and `uv run optbench check` are the hosted checks. A published Lennard-Jones or Pt-island campaign is run on `workstation-a`, not in CI. A new result records the machine from `BENCH_HOST_LABEL`, or `unspecified` when that is unset, and never reads the machine's own name. Campaign runs set `BENCH_HOST_LABEL=workstation-a`. The machine label section below lists where the label goes.

## Machine label

`BENCH_HOST_LABEL` names the machine in a new result. Surrounding whitespace is dropped, and an unset or blank value is `unspecified`. A label is letters, digits, `.`, `_`, and `-`, and starts with a letter or a digit. Any other value (such as one containing a newline, space, or slash) stops the command with an error naming the variable. Every `optbench` command validates the label at startup, and ASE or Sella template runs check it again before the first search.

| Where | What is written |
| --- | --- |
| `benchmark.dat` from the ASE and Sella runner | the `host` line |
| the result document from `write_problem_record` | `host` |
| `provenance.machine` from `collect_provenance` | `node`, or `machine` for asv params |
| `machine` in `results/ase-sella-full/summarize.py` output | `machine` |
| `~/.asv-machine.json` from `optbench asv-machine` | the entry named by the label |
| `results/asv/<label>/` | `machine.json` and the result files of `asv run --machine` |

asv's machine fields `os`, `arch`, `cpu`, `num_cpu`, and `ram` are `unspecified` in that entry and in `machine.json`. `optbench.pele_asv`, `optbench.noise_asv`, `optbench.geometric_asv`, `optbench.eon_svn`, and `optbench.sella_loweig` write their asv results with the same record into the same directory. Stored `node` and `host` values that named a machine now read `unspecified`, and so does `machine` in two older asv results. `uv run optbench check` rejects a stored `node` or `host`, or a `machine` under `results/asv`, unless it is `unspecified`, `localhost`, `xeon-8c`, or `workstation-a`. The archived asv directory is `results/asv/xeon-8c`. The two older results are in `results/asv/unspecified` with no `machine.json`, so asv skips them. A run with the label unset writes that `machine.json`, and asv then reads those two files as well.

## Where the files are

Problem statements are Tom's Obvious Minimal Language (TOML) under `problems/`. JSON schemas are under `contract/`. The campaign and asv results are in the Hugging Face dataset [HaoZeke/optbench-results](https://huggingface.co/datasets/HaoZeke/optbench-results). `uv run optbench results fetch` restores them under `results/`, and `uv run --group store optbench results push` uploads new results and records the new revision in `results/store.toml`. `contract/README.md` is the list. `optbench.result/v1` is the first board. `optbench.result/v2` is the runner score.

## Force calls

`CountedPotential` wraps `evaluate(coords) -> (energy, gradient)`. One entry is one force call, and repeated identical coordinates return cached energy and forces with zero extra calls. `attach_ase_counter` counts ASE `calculate` entries under the same rule, since ASE skips `calculate` when geometry is unchanged. `PeleCounter` counts `getEnergyGradient`, and `getEnergy` routes through that method as one call.

Verification of the Hessian uses `CountedPotential.verification`, incrementing `verify_calls` separately from the search cost.

`optbench/runners/ase_lj38.py`, `optbench/pele_lj38.py`, and `optbench/sella_lj38.py` read the count from that wrapper. Older pele files in `results/campaign/` predating the runner record `result.nfev`. `optbench/runners/pele_min.py` charges `getEnergyGradient` on the problem potential for Limited-memory Broyden-Fletcher-Goldfarb-Shanno (LBFGS), MYLBFGS, Fast Inertial Relaxation Engine (FIRE), and steepest descent, leaving stored nfev files untouched.

Compiled clients write separate stored files: `uv run optbench run` shells out to `eonclient` using the binary's built-in potential, writing `benchmark.dat` unchanged plus a sibling `benchmark.starts.jsonl` marked `counter client` (outside v2 scoring).

Each client run can also stage auxiliary input files declared as `[[inputs]]` with `source` and optional `target`. The launcher copies those files into each run directory before starting the client, letting templates stage files such as `in.lammps` without hardcoded path logic in `optbench.campaign`.

Templates can also score `eonclient` with the runner counter without rebuilding it. `optbench.potserver` serves one `HarnessCounter`, and `python -m optbench.extpot` acts as the `ext_pot` program eOn runs: one force evaluation equals one socket `calculate`. `optbench/native/extpot_bridge.c` implements the same exchange in C with one line per atom; since a Morse bulk coordinate prints past 64 characters, the atom buffer sizes for the whole line so adjacent atoms never join. `RgpotCounter.calculate` provides the same counter for rgpot clients. `docs/v2.md` specifies the wire protocol, seed sample, failure classes, and noise rule.

## Binary LJ100 ext_pot

The binary Lennard-Jones basin-hopping runs bypass that socket program and call `cells/eon/lj100-binary-basinhopping/sources/bridge.c` through `preload.c`. The reply is the unshifted lj/cut energy and the force `F = -dE/dx`. A positive pair magnitude with `dx = r_j - r_i` is the gradient. eOn steps along the returned vector, so that sign keeps the unrelaxed start. `tests/test_blj_bridge.py` checks the force against central differences on one pair and on geometry 0.

```bash
uv run optbench validate-counter --limit 3 --output results/validation/lj38-counter.dat
uv run optbench statistics --output results/validation/statistics.json
```

Those validation commands check force-call counts through `optbench statistics`, which reads asv tracks already stored in `results/asv`. When more than one machine directory has that sample, `--machine` picks one. `docs/asv.md` is the run that produces those files.

`validate-counter` needs `eonclient` on `PATH`. The output is a subset. A published Lennard-Jones 38 mean still uses all 1000 starts.

## One start

`record_start` runs the optimizer on the wrapper to count calls, checks the force and energy, and runs a central-difference Hessian in verification mode. A start is a success only when all of these hold:

- runner calls are strictly below the cap
- the force norm is at or below the stop
- a minimum has Hessian index 0, a saddle has index 1, with eigenvalues below `-1e-6` counted as negative
- the energy is within `energy_tol` of the reference
- the Kabsch root-mean-square deviation (RMSD) is within `rmsd_tol`

For RMSD on one point, the check uses Cartesian distance, since centering a single point would yield zero for every placement. Two or more points use a proper rotation. A cheap stop on the wrong stationary point is a failure.

## The score

`score_v2` reduces the starts.

- Successes `k` out of `n` carry a success-rate 95% interval with `z = 1.959963984540054`.
- A failure costs `2 * cap`. The ranking number is the mean of the penalised costs.
- The median and the interquartile range are taken on those same penalised costs. A percentile bootstrap of 2000 resamples, seed `20261015`, gives the 95% interval.

If the problem states no cap and every record is a success, `par_applied` is false and the mean is the mean of the recorded costs. That is how the ten Pt-island repetitions are summarised: each cost is `force_calls / total_searches` from the `# rep` line. The recorded `force_calls` value remains the mean of the campaign totals.

Each record, campaign or repetition, has a `tuning` of `default`,
`adjusted`, `tuned`, or `ablation`.
Both adjusted and tuned settings remain on the ranked table with their stored value shown in the tuning column.
A stored `tuned` stays `tuned`.
Provenance is the code, version, commit, parameters, and machine.
`collect_provenance` reads the machine label from `BENCH_HOST_LABEL`
whenever the caller omits one, along with the process system, architecture, and
Python version.
Given the params of an asv result, it keeps their fields and replaces
the asv machine name with the label.

## Quadratic sample

```bash
uv run optbench quadratic --output results/quadratic/quadratic.json
```

The bowl is `(x - 1)^2 + 10 (y + 2)^2`. Gradient descent with step `0.05` from `(0, 0)` and from `(2, -1)` takes 139 runner calls and matches the minimum. Step `0.01` takes 720 calls. Step `0.001` with cap 200 stops at 200 calls and the PAR-2 cost is 400. A Newton step on `-x^2 + y^2` takes 2 calls and is index 1. The bowl minimum reported as a saddle takes 139 search calls and receives a charge of 10000, given cap 5000 and index 0.

`uv run optbench score STARTS.jsonl --cap 5000 --output score.json` reduces a per-start file the same way.

## What stays as recorded

The 1000 Lennard-Jones starts, the Pt-island repetitions, and the Nudged Elastic Band (NEB) bands stay as recorded. The site keeps those rows beside the later rows, under the same code, version, and method key, and adds the v2 tables from counts that are already in the files or from the quadratic sample.
