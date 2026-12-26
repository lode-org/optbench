# Published molecular records

These are the per-run records behind `oracle/published.jsonl`.
`python -m optbench.published` rebuilds that ledger from these files.

- `tsopt/small-molecules/` holds the records of Goswami et al. 2025.
- That preprint is arXiv:2505.12519, on NWChem Hartree-Fock/3-21G.
- `double-ended-saddle-search/uma/` holds the UMA-S-1.1 omol records.
- Those records are from the GPRidge paper, arXiv:2611.20591.
- `globalopt/anneal/` holds the LJ55 and Cambridge Morse records.
- Those cluster records come from the anneal collection.

Where a host column is present, every value is `unspecified`.
No copy in this directory has a machine column.
Each ledger row names its source repository and revision.
