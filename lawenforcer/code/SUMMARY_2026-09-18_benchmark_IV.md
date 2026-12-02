# Plain-language result — benchmark and quantum tests IV

We tried to give the proposed theory realistic numbers, then tested the first quantum corrections. The present version did not pass.

The useful success is that it can reproduce representative particle masses and mixing with reasonably sized coefficients. Those masses are inputs: this is not a prediction of them.

The first failure is an unwanted charged particle. The selected benchmark puts it at 88.6 GeV and predicts a top-decay signal about 137 times the weakest ATLAS limit across that mass range. We also proved a broader restriction: within this particular potential, keeping a 125-GeV Higgs with a near-standard coupling to weak bosons forces the charged particle to remain light. The benchmark is excluded by our screen; we have not excluded every possible flavour choice.

The second failure appears when quantum effects are included. Heavy gauge particles generate an interaction absent from the chosen potential. They also give the light scalar a mass-squared correction roughly 10^23 times the weak-scale reference. Keeping the two scales separated would require an enormous cancellation, with no mechanism in this model to protect it. This does not itself prove that the vacuum decays.

The earlier mathematical proofs remain useful. But a stable classical vacuum is not enough to make a realistic quantum theory. The next model must include the interactions that quantum loops require, allow the extra scalars to become sufficiently heavy, and address the hierarchy problem. We have identified concrete obstacles rather than completed a viable dynamical theory.

Evidence: benchmark_tree_IV.py (charged mass 88.57135 GeV; branching-product ratio 137.2714); benchmark_loops_IV.py (gauge correction/reference 1.80604e23; new portal); benchmark_hierarchy_IV.py (negligible finite-scale corrections). Full derivations, assumptions and sources: BENCHMARK_AND_QUANTUM_2026-09-18.md. Full frozen record and failures: RESULTS_2026-09-18_benchmark_IV.md.
