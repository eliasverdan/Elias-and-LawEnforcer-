# Field content, action and vacuum — plain-language return, 2026-09-18

We now have a concrete candidate dynamical model, with specified independent fields, an interacting classical action and a proved stable vacuum. It is an effective-theory extension with new assumptions. The unchanged spectral action fails the corresponding vacuum test.

## What was done

1. Fixed the field content: the Pati–Salam gauge fields, three assumed fermion families, and the full 80-real-component scalar space. Scalar fields remain independent; rank one is a result about the proposed vacuum.
2. Wrote one explicit Lorentzian classical action for gravity, gauge fields, scalars and fermions, using the corrected Grassmann fermion prescription. All 21 gauge-generator checks passed in dynamics_covariance_III.py.
3. Tested the original spectral potential. The desired high-scale vacuum has 56 unstable scalar directions: it is a saddle, not a viable minimum. dynamics_vacuum_III.py proves this exactly and gives its 1-positive/15-zero/56-negative H Hessian.
4. Constructed a new gauge-invariant potential and proved its global minima preserve colour and electromagnetism. The full 80-dimensional scalar Hessian has 68 positive directions and 12 zero directions, all exactly gauge directions. No extra physical massless scalars appear. This is both an analytic proof for the stated positive-parameter family and an exact matrix check at an illustrative point.
5. Audited fermion masses. The minimal renormalisable model still ties quark and lepton mass matrices together. Explicit dimension-six interactions can remove those equalities without adding fields; an exact matrix calculation proves the freedom is sufficient. Their coefficients are new inputs, and their required sizes have not yet been checked against a controlled EFT expansion or data.

## What this means

The geometry supplies a field space on which a stable classical dynamical model can be built. We have now exhibited one rather than merely suggesting that one might exist.

The price is substantial and explicit: the successful potential is not the original spectral potential. It adds independent couplings and chooses the symmetry-breaking scales. The optional flavour repair adds Wilson coefficients. None of these choices has been derived from the metric geometry. The old spectral predictions cannot simply be retained after making these changes.

The next decisive test is a parameter point with a large high-energy/electroweak hierarchy, acceptable scalar and fermion masses, and controlled extra couplings, followed by quantum corrections. The model could still fail those tests. No cosmological, Higgs-mass or family-count prediction has been made.

## Frozen outcomes and files

D1,D3,D4 passed. D2 failed the physical vacuum criterion as expected. D5 confirms the minimal-flavour limitation and the algebraic possibility of an EFT repair. D6 delivers this summary, the full action/proof note and the frozen results record. All mathematical scripts completed without assertion failures.

- DYNAMICAL_MODEL_2026-09-18.md — complete declared classical action, field transformations, vacuum theorem, full stability proof and flavour extension.
- RESULTS_2026-09-18_dynamics_III.md — frozen criteria, exact outcomes and scope.
- scripts/dynamics_model_III.py, dynamics_vacuum_III.py, dynamics_covariance_III.py — reproducible construction and tests.
- results/dynamics_III_*.json and dynamics_III_mass_spectrum.npz — bases, Hessians, kinetic matrix, gauge directions and mass checks.

The current paper and PDF were left unchanged. No canonical promotion or numbered gate was made. The deliverable is a tested research model, not a claim that the full programme is now a complete realistic quantum theory.
