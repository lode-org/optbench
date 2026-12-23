Stored `node` and `host` values are neutral or allowlisted.
Neutral labels are `unspecified` and `localhost`.
The allowlist is `xeon-8c` and `workstation-a`.
A new run records `BENCH_HOST_LABEL` (`workstation-a` for campaign runs, `unspecified` when unset).
New asv results go under `asv/<label>/`, with every other machine field `unspecified`.
The archived directory `asv/xeon-8c` keeps the 8-core Xeon machine record.
`docs/harness.md` lists each place the label is written.
