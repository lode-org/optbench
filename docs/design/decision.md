# Decision

Three designs are written next to this note.

- `par2.md` charges a failure `2 * cap` and ranks by the mean of the penalised costs.
- `performance-profile.md` leaves failures censored and compares distribution functions.
- `conditional-median.md` ranks by the lower success bound and breaks ties with the median of the successes.

The implemented score is alternative A.

The site needs one cost that can sit in a table the way the 2014 force-call mean does, and that cost has to move when a start fails. The performance profile omits that single cell, and its area changes when another code enters the comparison. The conditional median leaves failures out of the cost, which is the rule this revision replaces. PAR-2 depends only on the starts, the cap, and the success rule. Factor 2 is large enough that the published illustrations move (the rounded half-even mean 3514 with 25 failures becomes an illustrative 3926.15) and small enough that the finished starts still affect the mean.

These pieces are shared with the designs that were not selected, and they are part of the implementation:

- a success-rate interval, `z = 1.959963984540054`, computed with the score and not shown on the board
- median and interquartile range of the penalised costs, with a percentile bootstrap of 2000 resamples, seed `20261015`
- Hessian index 1 for a saddle and index 0 for a minimum, plus an energy tolerance and a Kabsch root-mean-square deviation (RMSD) tolerance
- Pt-island cost in force calls per search
- `tuning` of `default`, `adjusted`, or `ablation`. Adjusted settings stay on the ranked table
- provenance of code, version, commit, parameters, and machine

The runner counts each force call by wrapping the potential. A compiled client uses the same `HarnessCounter`, through the socket or through `RgpotCounter.calculate`, rather than relying on a code's own counter for the v2 cost. The half-even mean stays in `benchmark.dat`. An archived row uses that published number and sits in the same tables as runner rows. `docs/v2.md` specifies that counter, the seed sample, the failure classes, and the noise rule. Those per-start counts are asv tracks under `results/asv`, keyed to the commit asv ran. `docs/asv.md` explains how to add one, and `docs/asv-gaps.md` lists the remaining upstream gaps directly.

Illustrations in `par2.md` that rebuild a PAR-2 mean from a rounded half-even mean are illustrative only. A v2 score is computed from the per-start runner record.
