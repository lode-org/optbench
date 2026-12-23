# Cell-tip results

The oversized results files of this tip are stored in the Hugging Face dataset
`HaoZeke/optbench-results` under `cell-tips/`.
`results/cell-tips.json` names the dataset revision and each file.
`python3 optbench/cell_tips.py` restores those files into the worktree and
checks each git blob id and SHA-256.
The restored files stay out of git.
