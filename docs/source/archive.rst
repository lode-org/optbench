=======
Archive
=======


The 2014 archive is the public OptBench site at the commit named in
the oracle.
Chill, Stevenson, Ruehle, Shang, Xiao, Farrell, Wales, and Henkelman
set those problems in J. Chem. Theory Comput. 2014, 10, 5476-5482
(`doi:10.1021/ct5008718 <https://doi.org/10.1021/ct5008718>`_).
A run in that archive counts as finished when it stops under 10000
force calls.

Each problem below leads with its lowest-cost row.
The full tables, including archived rows, are on the problem page.

.. raw:: html

   <section class="bench" id="collection">
   <p>Each problem leads with its lowest-cost row. The full tables are on the problem page. Archived rows sit in those tables.</p>
   <h2 id="suite-minimization">Minimization</h2>
   <h3>Lennard-Jones 38 clusters</h3>
   <div class="winner"><p class="winner-name">Newtons Method maxstep=0.25</p><p class="winner-score"><small>PAR-2</small>79</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="minimization/lj38">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">Newtons Method maxstep=0.25</td><td data-label="Tuning" data-field="tuning">maxstep=0.25</td><td data-label="Family" data-field="family">Minimizers</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">79</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published">79</td><td data-label="Median calls" data-field="median_calls"></td><td data-label="Mean calls" data-field="mean_calls">79</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">0 failed</td><td data-label="Runs" data-field="n">1000</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p><p class="bench-gaps">Files with no per-start harness record stay off the ranked table.</p>
   <p><a href="generated/suites/minimization/lj38.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Lennard-Jones 38 clusters with Gaussian force noise</h3>
   <div class="winner"><p class="winner-name">rgmin (0.4.1) · DOGLEG</p><p class="winner-score"><small>PAR-2</small>81.881</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="minimization/lj38-noise">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">rgmin (0.4.1) · DOGLEG</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Minimizers</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">81.881</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">79</td><td data-label="Mean calls" data-field="mean_calls">81.881</td><td data-label="Hessians" data-field="hessian_calls">80.881</td><td data-label="FD calls" data-field="fd_calls">9220.43</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">1000</td></tr>
   </tbody></table></div>
   <p><a href="generated/suites/minimization/lj38-noise.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Morse bulk</h3>
   <div class="winner"><p class="winner-name">rgmin (0.4.1) · NEWTON</p><p class="winner-score"><small>PAR-2</small>8.35</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="minimization/morse-bulk">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">rgmin (0.4.1) · NEWTON</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Minimizers</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">8.35</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">9</td><td data-label="Mean calls" data-field="mean_calls">8.35</td><td data-label="Hessians" data-field="hessian_calls">7.35</td><td data-label="FD calls" data-field="fd_calls"></td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">100</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p><p class="bench-gaps">Files with no per-start harness record stay off the ranked table.</p>
   <p><a href="generated/suites/minimization/morse-bulk.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-saddle-search">Saddle search</h2>
   <h3>Pt heptamer island</h3>
   <div class="winner"><p class="winner-name">Sella (2.6.0) · Sella</p><p class="winner-score"><small>PAR-2</small>5201.62</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="saddle-search/pt-island">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">Sella (2.6.0) · Sella</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Single-ended saddle</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls per search</td><td data-label="PAR-2" data-field="par2_mean">5201.62</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">225</td><td data-label="Mean calls" data-field="mean_calls">247.812</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 4</td><td data-label="Runs" data-field="n">16</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">Eon rows are not yet on the harness counter.</p><p class="bench-gaps">eOn rows are off the ranked table.</p><p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/saddle-search/pt-island.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-double-ended-saddle-search">Double-ended saddle search</h2>
   <h3>LJ38 double-ended saddle</h3>
   <div class="winner"><p class="winner-name">OPTIM · DNEB + hybrid eigenvector following</p><p class="winner-score"><small>PAR-2</small>131</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="double-ended-saddle-search/lj38">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Per-image mean</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">OPTIM · DNEB + hybrid eigenvector following</td><td data-label="Tuning" data-field="tuning">first order (forward finite differences)</td><td data-label="Family" data-field="family">Connect / double-ended</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">131</td><td data-label="Cap" data-field="cap">2500</td><td data-label="Published" data-field="published">131</td><td data-label="Median calls" data-field="median_calls">120</td><td data-label="Mean calls" data-field="mean_calls">131</td><td data-label="Per-image mean" data-field="mean_per_image"></td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">0 failed</td><td data-label="Runs" data-field="n">50</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">eOn band rows are not yet on the harness counter.</p><p class="bench-gaps">A run short of the full set stays off the ranked table.</p><p class="bench-gaps">Files with no per-start harness record stay off the ranked table.</p>
   <p><a href="generated/suites/double-ended-saddle-search/lj38.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Lennard-Jones 38 transition-state separation</h3>
   <div class="winner"><p class="winner-name">eOn (develop b0bd4d5a) · Lanczos improved L-BFGS</p><p class="winner-score"><small>PAR-2</small>484.627</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="double-ended-saddle-search/lj38_2ts_separation">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Per-image mean</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">eOn (develop b0bd4d5a) · Lanczos improved L-BFGS</td><td data-label="Tuning" data-field="tuning">—</td><td data-label="Family" data-field="family">Minimum mode</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">484.627</td><td data-label="Cap" data-field="cap">250000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">417</td><td data-label="Mean calls" data-field="mean_calls">484.627</td><td data-label="Per-image mean" data-field="mean_per_image">96.9255</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">51</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/double-ended-saddle-search/lj38_2ts_separation.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Pt heptamer island</h3>
   <div class="winner"><p class="winner-name">GPRidge (1.0.0) · gp-neb</p><p class="winner-score"><small>PAR-2</small>27.8475</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="double-ended-saddle-search/pt-island">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Per-image mean</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">GPRidge (1.0.0) · gp-neb</td><td data-label="Tuning" data-field="tuning">adjusted</td><td data-label="Family" data-field="family">Band / NEB</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">27.8475</td><td data-label="Cap" data-field="cap">3000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">21</td><td data-label="Mean calls" data-field="mean_calls">27.8475</td><td data-label="Per-image mean" data-field="mean_per_image">9.28249</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">59</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">eOn band rows are not yet on the harness counter.</p><p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/double-ended-saddle-search/pt-island.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-globalopt">Global optimization</h2>
   <h3>Binary Lennard-Jones 100</h3>
   <div class="winner"><p class="winner-name">EON (SVN r2549) (r2549) · Basin hopping</p><p class="winner-score"><small>PAR-2</small>4e+06</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="globalopt/lj100-binary">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">EON (SVN r2549) (r2549) · Basin hopping</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Basin hopping / global</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">4e+06</td><td data-label="Cap" data-field="cap">2000000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">2e+06</td><td data-label="Mean calls" data-field="mean_calls">2e+06</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 100, wrong_stationary 0</td><td data-label="Runs" data-field="n">100</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/globalopt/lj100-binary.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Lennard-Jones 38 global minimum</h3>
   <div class="winner"><p class="winner-name">GMIN (df8da599) · basin-hopping with continuous symmetry measures</p><p class="winner-score"><small>PAR-2</small>5883.83</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="globalopt/lj38">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">GMIN (df8da599) · basin-hopping with continuous symmetry measures</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Basin hopping / global</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">5883.83</td><td data-label="Cap" data-field="cap">2000000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">3980.5</td><td data-label="Mean calls" data-field="mean_calls">5883.83</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">100</td></tr>
   </tbody></table></div>
   <p><a href="generated/suites/globalopt/lj38.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Lennard-Jones 150</h3>
   <div class="winner"><p class="winner-name">GMIN (df8da599) · basin-hopping</p><p class="winner-score"><small>PAR-2</small>1.75804e+06</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="globalopt/lj150">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">GMIN (df8da599) · basin-hopping</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Basin hopping / global</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">1.75804e+06</td><td data-label="Cap" data-field="cap">10000000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">1.14412e+06</td><td data-label="Mean calls" data-field="mean_calls">1.65804e+06</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 1, wrong_stationary 0</td><td data-label="Runs" data-field="n">100</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/globalopt/lj150.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Lennard-Jones 75</h3>
   <div class="winner"><p class="winner-name">anneal (0.12.0 (recommended)) · recommended</p><p class="winner-score"><small>PAR-2</small>29713</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="globalopt/lj75">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">anneal (0.12.0 (recommended)) · recommended</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Basin hopping / global</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">29713</td><td data-label="Cap" data-field="cap">1000000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">20839.5</td><td data-label="Mean calls" data-field="mean_calls">29713</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">200</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/globalopt/lj75.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Lennard-Jones 98</h3>
   <div class="winner"><p class="winner-name">GMIN (df8da599) · basin-hopping with core-orbit symmetrisation</p><p class="winner-score"><small>PAR-2</small>282815</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="globalopt/lj98">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">GMIN (df8da599) · basin-hopping with core-orbit symmetrisation</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Basin hopping / global</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">282815</td><td data-label="Cap" data-field="cap">1000000000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">173058</td><td data-label="Mean calls" data-field="mean_calls">282815</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">100</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/globalopt/lj98.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>TIP4P 10</h3>
   <div class="winner"><p class="winner-name">GMIN · linear temperature basin-paving</p><p class="winner-score"><small>PAR-2</small>16099</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="globalopt/tip4p10">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">GMIN · linear temperature basin-paving</td><td data-label="Tuning" data-field="tuning">—</td><td data-label="Family" data-field="family">Basin hopping / global</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">16099</td><td data-label="Cap" data-field="cap">1000000</td><td data-label="Published" data-field="published">16099</td><td data-label="Median calls" data-field="median_calls">11387</td><td data-label="Mean calls" data-field="mean_calls">16099</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">0 failed</td><td data-label="Runs" data-field="n">10000</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/globalopt/tip4p10.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>TIP4P 15</h3>
   <div class="winner"><p class="winner-name">GMIN · linear temperature basin-paving</p><p class="winner-score"><small>PAR-2</small>625362</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="globalopt/tip4p15">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">GMIN · linear temperature basin-paving</td><td data-label="Tuning" data-field="tuning">—</td><td data-label="Family" data-field="family">Basin hopping / global</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">625362</td><td data-label="Cap" data-field="cap">10000000</td><td data-label="Published" data-field="published">625362</td><td data-label="Median calls" data-field="median_calls">416929</td><td data-label="Mean calls" data-field="mean_calls">625362</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">0 failed</td><td data-label="Runs" data-field="n">500</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/globalopt/tip4p15.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>TIP4P 20</h3>
   <div class="winner"><p class="winner-name">GMIN · linear temperature basin-paving</p><p class="winner-score"><small>PAR-2</small>2.55667e+07</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="globalopt/tip4p20">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">GMIN · linear temperature basin-paving</td><td data-label="Tuning" data-field="tuning">—</td><td data-label="Family" data-field="family">Basin hopping / global</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">2.55667e+07</td><td data-label="Cap" data-field="cap">200000000</td><td data-label="Published" data-field="published">2.55667e+07</td><td data-label="Median calls" data-field="median_calls">1.81821e+07</td><td data-label="Mean calls" data-field="mean_calls">2.55667e+07</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">0 failed</td><td data-label="Runs" data-field="n">100</td></tr>
   </tbody></table></div>
   <p><a href="generated/suites/globalopt/tip4p20.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-lowest-eigenvector">Lowest eigenvector</h2>
   <h3>Lennard-Jones 38</h3>
   <div class="winner"><p class="winner-name">rgsaddle (0.2.2) · Lanczos</p><p class="winner-score"><small>PAR-2</small>17.585</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="lowest-eigenvector/lj38">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">rgsaddle (0.2.2) · Lanczos</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Minimum mode</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">17.585</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">17</td><td data-label="Mean calls" data-field="mean_calls">17.585</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">200</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/lowest-eigenvector/lj38.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-tsopt">Transition state optimization</h2>
   <h3>H2 dissociation on a fixed Cu substrate</h3>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="tsopt/cuh2">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td colspan="14">No ranked row.</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/tsopt/cuh2.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Lennard-Jones 38</h3>
   <div class="winner"><p class="winner-name">rgsaddle (0.2.2) · P-RFO</p><p class="winner-score"><small>PAR-2</small>68.47</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="tsopt/LJ38">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">rgsaddle (0.2.2) · P-RFO</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Single-ended saddle</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">68.47</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">59</td><td data-label="Mean calls" data-field="mean_calls">68.47</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">200</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">eOn rows are not yet on the harness counter.</p><p class="bench-gaps">A run short of the full set stays off the ranked table.</p><p class="bench-gaps">Files with no per-start harness record stay off the ranked table.</p>
   <p><a href="generated/suites/tsopt/LJ38.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Pt heptamer island</h3>
   <div class="winner"><p class="winner-name">Sella (0.1.1) · sella</p><p class="winner-score"><small>PAR-2</small>53</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="tsopt/pt-island">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">Sella (0.1.1) · sella</td><td data-label="Tuning" data-field="tuning">—</td><td data-label="Family" data-field="family">Single-ended saddle</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">53</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published">53</td><td data-label="Median calls" data-field="median_calls">51</td><td data-label="Mean calls" data-field="mean_calls">53</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">0 failed</td><td data-label="Runs" data-field="n">49</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">eOn rows are not yet on the harness counter.</p><p class="bench-gaps">A run short of the full set stays off the ranked table.</p><p class="bench-gaps">Files with no per-start harness record stay off the ranked table.</p>
   <p><a href="generated/suites/tsopt/pt-island.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-mlopt">Machine learning optimization</h2>
   <h3>Ethene</h3>
   <div class="winner"><p class="winner-name">PyAMFF (0.1.0-beta) · Rprop</p><p class="winner-score"><small>PAR-2</small>191.02</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="mlopt/C2H4">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">PyAMFF (0.1.0-beta) · Rprop</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Minimizers</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">loss-gradient evaluations</td><td data-label="PAR-2" data-field="par2_mean">191.02</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">188</td><td data-label="Mean calls" data-field="mean_calls">191.02</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">50</td></tr>
   </tbody></table></div>
   <p><a href="generated/suites/mlopt/C2H4.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>EMT Pt 38 nanoparticle</h3>
   <div class="winner"><p class="winner-name">n2p2 (2.3.0) · Kalman energy</p><p class="winner-score"><small>PAR-2</small>25.02</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="mlopt/emt-pt38">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">n2p2 (2.3.0) · Kalman energy</td><td data-label="Tuning" data-field="tuning">default</td><td data-label="Family" data-field="family">Minimizers</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">loss-gradient evaluations</td><td data-label="PAR-2" data-field="par2_mean">25.02</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">14</td><td data-label="Mean calls" data-field="mean_calls">25.02</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">50</td></tr>
   </tbody></table></div>
   <p><a href="generated/suites/mlopt/emt-pt38.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-neb">Nudged elastic band</h2>
   <h3>Pt heptamer island</h3>
   <div class="winner"><p class="winner-name">GPRidge (1.0.0) · gp-neb</p><p class="winner-score"><small>PAR-2</small>29.0769</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="neb/Pt-heptamer">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Per-image mean</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">GPRidge (1.0.0) · gp-neb</td><td data-label="Tuning" data-field="tuning">adjusted</td><td data-label="Family" data-field="family">Band / NEB</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls per band</td><td data-label="PAR-2" data-field="par2_mean">29.0769</td><td data-label="Cap" data-field="cap">10000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">26</td><td data-label="Mean calls" data-field="mean_calls">29.0769</td><td data-label="Per-image mean" data-field="mean_per_image">3.63462</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">13</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">eOn band rows are not yet on the harness counter.</p><p class="bench-gaps">A run short of the full set stays off the ranked table.</p><p class="bench-gaps">Files with no per-start harness record stay off the ranked table.</p>
   <p><a href="generated/suites/neb/Pt-heptamer.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-hTST">Harmonic transition state theory</h2>
   <h3>EAM aluminum</h3>
   <div class="winner"><p class="winner-name">eOn (r2006) · Dimer-CG rotation: max=10 tol=1</p><p class="winner-score"><small>Published</small>21070</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="hTST/Al">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">eOn (r2006) · Dimer-CG rotation: max=10 tol=1</td><td data-label="Tuning" data-field="tuning">max=10 tol=1</td><td data-label="Family" data-field="family">Minimum mode</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean"></td><td data-label="Cap" data-field="cap"></td><td data-label="Published" data-field="published">21070</td><td data-label="Median calls" data-field="median_calls"></td><td data-label="Mean calls" data-field="mean_calls">21070</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">not recorded</td><td data-label="Runs" data-field="n">432</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/hTST/Al.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Pt heptamer island</h3>
   <div class="winner"><p class="winner-name">TSASE · quenchDimer+neb-QM</p><p class="winner-score"><small>Published</small>293200</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="hTST/Pt">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">TSASE · quenchDimer+neb-QM</td><td data-label="Tuning" data-field="tuning">—</td><td data-label="Family" data-field="family">Band / NEB</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean"></td><td data-label="Cap" data-field="cap">20000000</td><td data-label="Published" data-field="published">293200</td><td data-label="Median calls" data-field="median_calls"></td><td data-label="Mean calls" data-field="mean_calls">293200</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">not recorded</td><td data-label="Runs" data-field="n">10</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/hTST/Pt.html">Family tables, overall table, and performance profile</a>.</p>
   <h2 id="suite-accelerated-md">Accelerated molecular dynamics</h2>
   <h3>Al adatom on Al(100) at 150 K</h3>
   <div class="winner"><p class="winner-name">eOn · parallel replica</p><p class="winner-score"><small>Published</small>835900</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="accelerated-md/standard_aladatom">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">eOn · parallel replica</td><td data-label="Tuning" data-field="tuning">—</td><td data-label="Family" data-field="family">Minimizers</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">escape rate (1/s)</td><td data-label="PAR-2" data-field="par2_mean"></td><td data-label="Cap" data-field="cap"></td><td data-label="Published" data-field="published">835900</td><td data-label="Median calls" data-field="median_calls"></td><td data-label="Mean calls" data-field="mean_calls"></td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">not recorded</td><td data-label="Runs" data-field="n">1</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">eOn rows are not yet on the harness counter.</p>
   <p><a href="generated/suites/accelerated-md/standard_aladatom.html">Family tables, overall table, and performance profile</a>.</p>
   <h3>Al adatom on Al(100) at 185 K</h3>
   <div class="winner"><p class="winner-name">EON (SVN r2549) (r2549) · parallel replica</p><p class="winner-score"><small>PAR-2</small>829272</p></div>
   <div class="bench-scroll">
   <table data-board-table="headline" data-problem="accelerated-md/aladatom">
   <thead><tr><th>Row</th><th>Tuning</th><th>Family</th><th>Family rank</th><th>Unit</th><th>PAR-2</th><th>Cap</th><th>Published</th><th>Median calls</th><th>Mean calls</th><th>Hessians</th><th>FD calls</th><th>Failures</th><th>Runs</th></tr></thead><tbody>
   <tr><td data-label="Row" data-field="label">EON (SVN r2549) (r2549) · parallel replica</td><td data-label="Tuning" data-field="tuning">stock</td><td data-label="Family" data-field="family">Minimizers</td><td data-label="Family rank" data-field="family_rank">1</td><td data-label="Unit" data-field="unit">force calls</td><td data-label="PAR-2" data-field="par2_mean">829272</td><td data-label="Cap" data-field="cap">50000000</td><td data-label="Published" data-field="published"></td><td data-label="Median calls" data-field="median_calls">557591</td><td data-label="Mean calls" data-field="mean_calls">829272</td><td data-label="Hessians" data-field="hessian_calls">0</td><td data-label="FD calls" data-field="fd_calls">0</td><td data-label="Failures" data-field="failures">crash 0, divergence 0, cap 0, wrong_stationary 0</td><td data-label="Runs" data-field="n">150</td></tr>
   </tbody></table></div>
   <p class="bench-gaps">eOn rows are not yet on the harness counter.</p><p class="bench-gaps">A run short of the full set stays off the ranked table.</p>
   <p><a href="generated/suites/accelerated-md/aladatom.html">Family tables, overall table, and performance profile</a>.</p>
   </section>

The sidebar lists the suites.
This page keeps the 2014 provenance and links each problem in the text.
