# Alternative C. Success-rate lower bound, then the median of successes

Status: not selected.

## Score

Rank codes by the lower end of the success-rate 95% interval. Break ties with the median force-call count among successes, and publish a percentile bootstrap interval for that median and for the interquartile range.

Failures stay out of the cost and appear only in the success rate, with no penalised average runtime (PAR) penalty or imputed value at the cap. Success still requires the Hessian index, the energy match, and the Kabsch root-mean-square deviation (RMSD). Pt-island costs are per search. Tuning and provenance are required.

Using that tuning and success-rate rule on the published Lennard-Jones 38 rows puts eon-3.5.0-lbfgs-m100 first on both pieces: 1000/1000 successes, success-rate lower end 0.996173, half-even mean 181. The success bound separates eon-3.5.0-qm (975/1000, success-rate interval 0.963355 to 0.983010, half-even mean 3514) from eon-3.5.0-sd (904/1000, success-rate interval 0.884165 to 0.920743, half-even mean 4901) before either median enters.

## Why it was not selected

The median of the successes is the outlier-resistant cousin of the half-even mean. Both leave failures out of the cost. A sort that looks at the median alone still prefers a fast method that abandons hard starts. Putting the success-rate lower bound first repairs the ranking only when success rates differ by enough to move that bound. Two methods that both finish 1000 of 1000 starts are then compared by a median that never saw a failure, which is fine, but a method that fails 96 of 1000 starts can still show a flattering median in the cost column. The board has already been read that way.

PAR-2 puts the failure into the same number as the cost. The median of the penalised sample is still published, so a heavy tail stays visible. When more than half the starts fail, that median equals `2 * cap` and exposes the failure rate directly.
