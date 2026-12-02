# Branched far cap: run and provenance log

All work below is a new unnumbered module on 2026-09-09. Historical result files were not reused as evidence for the changed boundary domain.

1. Analytic far-mediator notes identified the free sigma/M>2 condition, the physical chiral matching inputs, the exact single-collar obstruction and the gauge-threshold loop-order issue. No far-mediator vacuum scan was performed.
2. Proposed the branched G far cap; wrote BRANCHED_FAR_CAP_2026-09-09_REGISTRATION.md before evaluating its potential. Independent agents derived the fermion domain/characteristic and full gauge graph operator.
3. Ran _SCAN.py with the registered 35 geometry grid points and 18 equal-endpoint/adjacent diagnostic points. Saved _RESULT.json. There were zero detected interior local minima and zero broken lowest points in these 53 cases. Refined all six balance geometries with order 128 and a denser angular mesh. Equal endpoint energy is a diagnostic prescription, not a dynamical length selection.
4. Established analytically the sufficient symmetric region delta/T<=1/(16N). Wrote _VALIDATION_REGISTRATION.md before the additional checks.
5. Ran _VALIDATION.py. All 126 checks passed; 72 absolute fermion determinant comparisons have maximum log error 1.7763568394002505e-15. Independent adaptive energy/first-derivative comparisons have maximum difference 5.129924263158614e-14, with no warnings. The positive series tests retain an explicit finite-tail error bound. Two check-name strings incorrectly said 144 and 36 cases; corrected them to 72 and 18 in script and JSON without changing numerical results.
6. The gauge agent preserved its earlier 36-point determinant check in singular _GAUGE_CHECK.py/.json and then executed the specifically registered 54-point set in plural _GAUGE_CHECKS.py/.json. The latter passed at all points, with maximum full angular log-ratio error 9.2157392828085e-12 and maximum absolute leaf-cap/Schur error 3.799982550845016e-11 against tolerance 2e-9. All tested full matrices are positive definite. These matrix anchors are not additional vacuum scan cases. See the gauge note for its input hashes and registration provenance.
7. Wrote the integrated report and requested a separate independent review. The report's local artifact links resolve. Its claims distinguish exact results, finite diagnostics and unproved physical assumptions.

Runtime executable:

    <home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe

Scientific dependencies passed with --deps:

    <repo>\tmp\restriction_runtime_2026-09-09

Root entry points are _SCAN.py and _VALIDATION.py with that --deps argument. The independent _GAUGE_CHECKS.py documents its own runtime setup. Importing _MODEL.py has no file-writing effects. Executing the scan or validation entry points regenerates their correspondingly named JSON output.

The finite stationary-point search cannot exclude an undetected or unsampled minimum. The analytic small-branch theorem does not rely on numerical classification. No joint metric minimum, prescribed observed angle, primitive angular selector, radiative closure, new gate or publication update is asserted.
