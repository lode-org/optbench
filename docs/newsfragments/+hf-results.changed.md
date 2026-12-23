# Stored results on Hugging Face

The campaign and asv results live in the Hugging Face dataset `HaoZeke/optbench-results`.
`uv run optbench results fetch` downloads the revision pinned in `results/store.toml`.
`uv run --group store optbench results push` uploads new results and pins the new revision.
