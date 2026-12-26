# Faster bootstrap intervals

The bootstrap median and interquartile range reuse one set of draws.
The draws are the same seeded sequence as before.
`optbench check` builds the board once and reuses it for the site check.
