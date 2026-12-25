# Molecular saddle and cluster problems

The board gains the 500-molecule saddle set.
It also gains the Baker-Chan and Birkholz-Schlegel reactions.
It also gains LJ55 and the Cambridge Morse clusters.
The saddle rows reuse Goswami et al. 2025, arXiv:2505.12519.
The reaction rows reuse the GPRidge paper, arXiv:2611.20591.
The cluster rows reuse the anneal records.
`oracle/published.jsonl` holds those rows.
The published mean stays the half-even mean of the finished starts.
A row whose every start failed keeps that mean blank.
The rank averages every start.
An unfinished start counts as twice the cap.
Two singlet Sella records sit above the 0.01 eV/Angstrom stop.
The source flag still marks both successful.
Those starts count as failures.
A copied cluster seed with the same call count is one start.
The two ASE basin-hopping revisions on LJ55 stay separate.
The gmin panel stays its own GMIN row on morse-m55r6 and morse-m80r6.
An archive row that ran past its problem cap leaves that cap blank.
