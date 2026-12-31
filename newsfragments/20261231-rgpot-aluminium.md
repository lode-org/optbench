# Aluminium potential from rgpot

`optbench.potentials.eam_al` now calls the aluminium kernel of rgpot.
A NumPy copy of that kernel did this work before.
On the hTST/Al start the copy sat 0.004 eV below the 2014 energy.
The rgpot kernel matches that energy within 0.00002 eV.
Only a counted run of the hTST/Al eOn campaign needs rgpot.
A default install still works without it.
Install it with `uv sync --group eam` for such a run.
The stored hTST results and the board stay as they were.
