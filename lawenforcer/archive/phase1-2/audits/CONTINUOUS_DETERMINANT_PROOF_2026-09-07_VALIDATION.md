# Continuous lepton determinant proof: validation and handoff

7 September 2026. The new unnumbered proof is
`CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md`. Its checker and generated result
have the same prefix with `.py` and `_RESULT.json`. Existing frozen engines,
canon, monolith, and earlier diagnostic results were not changed by this task.

The checker ran successfully with the bundled Python runtime. It pins the five
Card/engine/convention sources and both declared-family sources; checks exact
rational row/column and Hermitian Gershgorin inequalities; checks exact complex
symmetry of the neutral mass; and checks the charged bridge's exact sign
anticommutation and resulting skew-Hermiticity. The proof constants are
algebraic consequences of those inequalities. High-precision transcription
checks at real q=1e-5, 0.5, 24, 31 and one complex q compare the growing/decaying
transfer, determinant factorizations, neutral frame, and positive-cap/partial
Legendre identities. Their largest residual is below 5.8e-93 at 100 decimal
digits. These point checks do not certify suprema or choose proof constants.

The result is a continuous theorem on the exact declared scaling trajectory,
for every real theta and every positive q. It proves both determinant
magnitudes are nonzero at q>0 and supplies an integrable radial majorant uniform
in s=W0/W in (0,1]. The normalized omitted UV tail beyond Q=24 is strictly less
than 6.52872416850565e-16. The normalized omitted IR tail below delta=1e-4 is
less than 9.60416666666667e-16. These decimals are rounded upward from exact
rational upper bounds, not from numerical integration. The family-wide
positive-q result supersedes the unresolved magnitude/IR/UV obligations for
these particular blocks, while preserving the history of the earlier sampled
diagnostics.

The theorem treats exact scaling of the loaded base matrices. Independently
rounded floating-point family instances approximate this exact trajectory;
no universal claim is made about arbitrary floating-point perturbations.
The derivation also applies to an exact-decimal Card interpretation whenever
the same displayed rational bounds, symmetry, and scaling structure hold.

The large-W agent has used these uniform tails and complete-block inverse
bounds in its separate construction of the actual Schur limit and its
integrated convergence bound. High-edge deletion alone is not that limit:
kinetic blocks proportional to s combined with bridges proportional to sqrt(s)
leave finite self-energy terms.

Remaining independent obligations are finite-band quadrature error, phase or
Pfaffian branch control, derivative/background-dependent regulator estimates,
the other particle sectors, and physical selection of the Card/trajectory.
No potential minimum or numerical full integral is certified by this note.

Validation log:
`tmp/whole_construction_repair_2026-09-07/continuous_determinant_proof_run.log`.
The result also records hashes of the proof note and the executed checker.
