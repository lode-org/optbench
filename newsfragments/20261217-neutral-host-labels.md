Stored `node` and `host` values that named a machine now read
`unspecified`.
`optbench check` accepts only a neutral or allowlisted label.
Neutral labels are `unspecified` and `localhost`.
The allowlist is `xeon-8c` and `workstation-a`.
The asv files from a host-named directory now live under
`results/asv/unspecified`.
That directory has no `machine.json`.
asv skips those files as before.
