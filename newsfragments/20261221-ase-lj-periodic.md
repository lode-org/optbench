`optbench.ase_lj.LennardJones` now computes what the ASE calculator computes: the smooth cutoff, periodic cells and the stress.
It used to raise for the first two.
A cluster with the smooth cutoff equals ASE bit for bit on the 1602 committed LJ38 starts, on hosts where NumPy runs its AVX-512 power loop.
A periodic cell equals ASE to rounding only, because ASE sends it through BLAS and LAPACK.
Both give the same bits on every x86-64-v2 host.
The rows of the existing templates do not change.
