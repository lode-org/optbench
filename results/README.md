The stored campaign and asv results live in the Hugging Face dataset
[HaoZeke/optbench-results](https://huggingface.co/datasets/HaoZeke/optbench-results).
`uv run optbench results fetch` downloads the revision pinned in
`results/store.toml`.
This repository keeps the code, the rendered board under
`results/board`, and the scripts under `results/`.

Stored `node` and `host` values are neutral or allowlisted.
Neutral labels are `unspecified` and `localhost`.
The allowlist is `xeon-8c` and `workstation-a`.
A new run records `BENCH_HOST_LABEL` (`workstation-a` for campaign runs,
`unspecified` when unset).
New asv results go under `asv/<label>/`, with every other machine field
`unspecified`.
The archived directory `asv/xeon-8c` keeps the 8-core Xeon machine
record.
`docs/harness.md` lists each place the label is written.
