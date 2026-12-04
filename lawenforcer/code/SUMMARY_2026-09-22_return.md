# Return summary: independent audit and the dynamical candidates, tested to the end (22 September 2026)

## What survives

The geometric core is untouched by this audit. The exact correlated fluctuation image for the special seed (twenty coordinates, composite Majorana block) is confirmed by an independent derivation. The traces, kinetic metric and Hessian algebra of 2026-09-21 are correct. The twisted extension's differential operator and heat-kernel terms are correct; its negative kinetic sign for the Hermitian relative modes is confirmed by a heat-kernel-independent momentum-space computation, and the Krein sector with positive kinetic signs is now shown to exist as a twisted fluctuation family.

## What changed

The tree-level vacuum verdicts do not stand as physics. The exact flat homogeneous spectral action is a monotone function of the finite Dirac operator, and the a_2/a_4 polynomial's stationary points sit at the cutoff where the truncation is invalid. "The strict spectral potential selects the wrong vacuum" describes a truncation artefact; it decides nothing, for any seed, family content or twist. The right question is the renormalisation-group flow from spectral boundary data, and that question has now been answered.

## Was a natural viable mechanism found?

No, and the reason is now located precisely. With the derived spectral boundary values (`g_4 = g_L = g_R`, `g^2 = pi^2/(2 f_0)`, `lambda = 8 g^2`, `y_M^2 = 8 g^2`, `y^2 = g^2/2`):

- On the linear symmetric field the coupled one-loop flow of the full quartic tensor fails within about two e-folds, through an unbounded maximally spread decuplet direction driven by the scalar loop.
- On the constrained twenty-coordinate cone, with its pullback metric, its running, and the covariant Hessian, that instability is absent, but the renormalisation-group-improved flow never selects the Standard-Model-preserving shape: the charge-breaking spread configuration stays preferred at every scale for every boundary value and variant, and the spread quartic runs to zero about seven e-folds below the cutoff.
- The Krein (rho-adjoint) sector of the twisted extension, the only listed route that changes the action's reality prescription rather than the field space, does exist and is kinetically healthy, but its tree-level shape coefficient on the composite slice is exactly the old one, eta/alpha = -4.

The last point has a structural explanation that closes the search inside the spectral action principle: the a_4 coefficient of any Laplace-type operator is a single trace over the finite space, so the composite's shape preference at the cutoff is fixed at eta = -4 alpha regardless of twist, pairing or reality sector. The one-loop running on the cone moves it in the right direction but by a factor of order one, not the factor of four required.

The earlier leading-log inference that the Standard-Model-preserving direction wins below the cutoff neglected the running of the single-trace coefficient and is withdrawn.

## What this means and what comes next

The construction's geometric content and its dynamical claims separate cleanly. The geometry conditionally reconstructs the Pati-Salam and Standard-Model algebraic structures; the spectral action built on it does not, by itself, select the Standard-Model-preserving high-scale vacuum at one loop, and no reality sector or field-space choice changes that. A derived coupling of the composite to the fibre geometry is not available either: the only candidate a_6 structure, the Clifford-contracted fibre curvature, is a multiple of the identity on the fibre spinor (Stage H), because the fibre communicates with the finite space through the Lorentz holonomy only, and the identification it would rely on is the one the charged-graviton argument excludes. Two honest options remain. Either the high-scale vacuum is treated as an input, as it is in the standard spectral Pati-Salam literature, and the programme's claims are reduced accordingly; or a bosonic functional outside the spectral action principle (multi-trace in the finite space, or a genuinely different principle) is introduced as a declared new input and its consequences tested with the tools built here. Which of these the programme adopts is a decision for its authors, not a calculation.

Files: `AUDIT_2026-09-22_independent.md`, `CANDIDATES_2026-09-22.md`, frozen protocols with appended results `RESULTS_2026-09-22_independent_audit.md` (Stages A-C), `RESULTS_2026-09-22_coupled_running.md` (D), `RESULTS_2026-09-22_cone_sigma_model.md` (E), `RESULTS_2026-09-22_cone_rg_flow.md` (F), `RESULTS_2026-09-22_krein_sector.md` (G); scripts `audit_*.py`, `coupled_running*.py`, `cone_sigma_model.py`, `cone_rg_flow.py`, `krein_sector.py`; logs and records under `results/`.
