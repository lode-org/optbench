# One tuned version counts once

A repeated result of one tuned template and version is one row.
The per-start series has to match.
The stored setting has to match.
A second version of that template stays its own row.
Two library builds of that version fold when the series and the stored
setting match.
A campaign file stays out of that fold.
The board folds 32 tuned rgmin 0.4.1 pairs from library builds
`9a2e7ff1` and `f15726f1`.
Those builds differ in the default cap of BFGS, dogleg, and FIRE 2.0.
The tuned rows pass `maxstep` 0.2, so the stored series stay the same.
The kept row records `f15726f1` as its commit, not in the label.
