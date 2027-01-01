# Unused prefactor function removed

`optbench.htst` no longer has the function `harmonic_prefactor`.
Its constant `HTST_CURVATURE_TO_FREQUENCY` is gone too.
Only one test used them.
The hTST rate sums use the constant prefactor 1.2e12, as before.
The stored hTST results and the board stay as they were.
