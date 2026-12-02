# Research continuation VII — simple explanation — 2026-09-18

We have made progress on both flavour and quantum corrections, but have not yet found a complete working theory.

The positive result is a real quantum calculation: the Standard Model Higgs and Z contributions change the chosen light-neutrino mass pattern by about 2.86%. They do not destroy it. In the exact protective limit that correction vanishes. This calculation covers the isolated neutrino subsystem; the extra interactions of the full theory still need to be included (`flavour_quantum_VII.py`).

Changing which quarks couple to which leptons is less straightforward. All 36 simple left/right pairings fail the declared meson tests. A broader search finds 11 arrangements that pass the initial simplified tests, but every one fails muon-to-electron conversion in gold by about 751 million times the experimental limit (`flavour_permutations_VII.py`, `flavour_search_VII.py`, `conversion_initial_VII.py`). A further 16 searches including conversion found no acceptable endpoint; most reached their search limit and all ended outside the coupling bound, so this is not a proof that no solution exists (`conversion_joint_VII.py`).

We also found a limitation in the inherited decay approximation: when two different leptons are produced, a term involving their mass difference must be included. That term can matter when other contributions have been tuned to cancel. The apparent meson successes therefore remain preliminary; we have preserved them with that limitation clearly recorded (`flavour_ward_VII.py`).

A stronger mathematical result is that simply changing lepton rotations cannot give the existing full model the proposed exact protective family symmetry. The charged-quark masses and mixing already obstruct it. The checked charge system has rank 8 on 9 variables, leaving only a common charge, which the neutral Majorana mass then removes (`flavour_quantum_VII.py`). Approximate protection or a different mechanism remains possible.

The next useful work is now specific: derive the complete rare-decay amplitudes and their scale dependence, then calculate how the full quark–lepton theory changes the small neutrino masses. That will tell us whether the present fields can work or whether an explicit extension is needed. The earlier positive geometry and scalar results remain separate; no viable quantum vacuum is claimed.

The technical details are in `FLAVOUR_AND_LOOPS_2026-09-18.md`; the frozen tests and all verdicts are in `RESULTS_2026-09-18_flavour_VII.md`. Full scripts, solver records, matrices and logs are saved. No earlier research file or manuscript was changed.
