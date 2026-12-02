# Absolute branched vacuum: execution and scope log

All steps below belong to the new unnumbered 2026-09-09 absolute-vacuum module. No older scan, gate, benchmark action or manuscript was overwritten.

1. Read the preserved branched domain/determinants and delegated independent absolute fermion, gauge and parent-domain derivations. The existing angular subtraction was not treated as a length potential.
2. Derived the full normalized determinants, their high-momentum subtraction, and the branch-only polylog coefficient. Independent derivations agreed on the combined factor 117/(32pi^2). Separately derived unequal-branch shape variations and their exact sign bounds.
3. Saved _REGISTRATION.md before numerical work. It states the subtraction, retains unknown finite local densities/tensions, declares all fixed anchors and test tolerances, and distinguishes off-shell points from stationary vacua.
4. Wrote _MODEL.py and _CHECKS.py and ran the latter once. _RESULT.json records 317/317 passing assertions, 60 fixed off-shell backgrounds, 27 collapse-limit anchors, 54 complete normalized determinant comparisons and 18 direct-integration anchors. The first/second common-length and shape finite differences used both registered step sizes. There were no failed assertions or integration warnings. No threshold was changed after evaluation.
5. The 60-point set had no endpoint with both positive angular and common-length curvature. An independent exact large-length expansion showed that this finite observation cannot be extrapolated to all lengths. A rigorous reflection bound independently establishes eventual positive N2 aligned common-length curvature.
6. Saved _LONG_CAP_REGISTRATION.md before the additional N2, delta/T=128, theta=0 point. _LONG_CAP.py and its separate JSON preserve that check. All three adaptive derivative/refinement checks passed, with no warnings. The point would be stationary only if its reported inverse-matching epsilon_G were supplied; it has a negative shape Hessian regardless. The original 317-check result was not changed.
7. Wrote the integrated report and requested independent final review of the analytic normalization, derivatives, counts, negative shape signs and physical scope. Review does not require duplicating the scientific runs without cause.

Python executable:

    <home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe

Pass this scientific dependency directory to either entry point with --deps:

    <repo>\tmp\restriction_runtime_2026-09-09

The executable entry points are _CHECKS.py and _LONG_CAP.py. They regenerate their corresponding JSON files. _MODEL.py has no import-time writes. The checks import the previous _MODEL.py only to compare relative angular differences; they do not import a prior checker with output side effects.

The evidence is an exactly specified real-Gaussian continuum calculation at fixed four-dimensional metric, with independently verified nonlocal length/shape derivatives. It does not fix finite local coefficients, a physical cutoff, a smooth spinor-junction resolution, the core-length tadpole or gravitational equations. Global collapse and the stated negative shape directions are analytic conclusions within this specified module, not extrapolations from the grid.
