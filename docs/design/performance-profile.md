# Alternative B. Censored empirical cumulative distribution function (ECDF) and a performance profile

Status: not selected. Per-start costs stay recorded so this view can be drawn alongside the main ranking cell.

## Score

Leave failed starts unimputed and treat their force-call counts as right-censored at the cap. On one problem the summary is the empirical distribution function of the runner counts: the fraction of starts that finished at or below each cost. A failure contributes to the denominator and never crosses the finish line.

Across problems, the Dolan-More performance profile of a code is the fraction of problems on which its cost is at most `tau` times the best code on that problem. A scalar used with that curve is the area under the profile, or the value of the profile at a fixed `tau` such as 2.

Across that profile, success uses the same predicate as alternative A: force norm, cap, Hessian index, energy, and Kabsch root-mean-square deviation (RMSD). The Pt-island x-axis reports force calls per search rather than the campaign total. Tuning and provenance are required.

The success-rate interval is still computed. The median and interquartile range, with a bootstrap interval, are computed on the finished starts only, and the plot shows the censored mass at the cap.

## Why it was not selected

The public board is a table with one cost per code on one problem, in the shape of the 2014 tables. A distribution function leaves that scalar cell empty. The area under a performance profile also depends on the other codes in the table: adding a faster code changes the best reference and moves every other area. A PAR-2 mean depends only on that code, the cap, and the success rule.

The profile remains the right picture when someone compares many codes across the whole suite. The per-start file from the runner supplies the input it needs. The ranking number published on the problem page is the PAR-2 mean from alternative A.
