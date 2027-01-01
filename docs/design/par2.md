# Alternative A. PAR-2 penalised cost

Status: selected. The reasons are in `decision.md`.

## What is wrong with the half-even mean

`summarize_capped` averages force calls that sit strictly below the cap and rounds with half-even. A start at the cap is counted in `nfailed` and then left out of the mean. On the published Lennard-Jones 38 board that changes the number. The table lists rounded half-even means from `results/sota-lj38.json` (1000 starts, cap 10000).

| Entry | Half-even mean | Failed | Illustration PAR-2 mean |
| --- | ---: | ---: | ---: |
| eon-3.5.0-lbfgs-m100 | 181 | 0 | 181 |
| rgmin-quickmin-0.3.0 | 1849 | 1 | 1867.151 |
| eon-3.5.0-qm | 3514 | 25 | 3926.15 |
| eon-3.5.0-sd | 4901 | 96 | 6350.504 |

The illustration rebuilds a PAR-2 mean as `(successes * half-even mean + failures * 2 * 10000) / 1000`, treating every success as having the rounded half-even mean. It serves purely as an illustration of how dropping failures shifts the published number.

## Score

A start is a success only when all of the following hold:

- the runner force-call count is strictly below the cap
- the force norm is at or below the problem stop
- a minimum has Hessian index 0, a saddle has Hessian index 1
- the energy is within the problem tolerance of the reference stationary point
- the Kabsch root-mean-square deviation (RMSD) to that reference is within the problem tolerance

A start that stops cheaply on the wrong stationary point is a failure, and its search cost stays out of the mean.

A successful start carries its runner force-call count, whereas each failed start carries `2 * cap`. The ranking number is the mean of those penalised costs. Factor 2 is the PAR-2 penalty used for unsolved runs in solver competitions. Factor 10 would turn the mean into a failure count whenever starts fail and swamp the cost of finished starts.

Beside that mean the record carries:

- successes `k` out of `n`, and the success-rate 95% interval for `k/n`
- the median and the interquartile range of the same penalised costs
- a percentile bootstrap 95% interval for the median and for the interquartile range, with 2000 resamples and seed `20261015`

The success-rate interval uses `z = 1.959963984540054`. Published 1000/1000 successes give 0.996173 to 1; 975/1000 gives 0.963355 to 0.983010; and 904/1000 gives 0.884165 to 0.920743. Computing those three intervals requires only `k` and `n` from `results/sota-lj38.json`, without the per-start vector.

## Pt islands

The campaign file records a mean of 4982564.3 force calls in `results/campaign/eon-3.5.0-saddle-pt-dimer.dat` across ten totals, which scale with search count. Each repetition's v2 cost is `force_calls / total_searches` from its comment line. Ten dimer ratios give mean 263.590450 and median 263.284133 (six decimals); ten classic ratios yield mean 470.691074 and median 469.759056. The problem states no per-search cap and both files record `nfailed 0`. PAR-2 therefore leaves these ten ratios unpenalised, and the median with its bootstrap interval summarizes them.

The rgsaddle displacement rows are a different sample. Each start is one search. The result file stores the cap, and PAR-2 uses it. Those rows sit alongside the ratios above as a separate sample.

## Tuning and provenance

`tuning` records the settings a row used.
`default` means every optimizer parameter matches the code's stock value.
`adjusted` means a parameter was changed, including a change that copies
the 2014 archive.
Adjusted settings stay on the ranked table, and the tuning column shows
the value.
`ablation` means the optimizer parameters match a stock row and one
input is exchanged, such as the initial path.
The eOn 3.5.0 client default L-BFGS memory is 20, so
`eon-client/lbfgs-m20` is `default` and `eon-client/lbfgs-m100` is
`tuned`.
Rows without that fact stay unlabelled.
A row whose tuning is `tuned` ranks as its own row and keeps that word.

Provenance is the code name, the version, the commit, the parameter object, and the machine. A score lacking those fields stays outside v2.

## What the archive keeps

The 2014 `benchmark.dat` mean stays the half-even mean of starts under the cap. Archive rows remain verbatim on the site under the same code, version, and method key.

A published row may record the budget of its own runs.
That budget is the failure cap when every success falls inside it.
A success past the recorded budget drops it.
The problem cap remains in that case.
A published row whose every start failed keeps the archived mean blank.
The rank still charges each of those starts twice the cap.
