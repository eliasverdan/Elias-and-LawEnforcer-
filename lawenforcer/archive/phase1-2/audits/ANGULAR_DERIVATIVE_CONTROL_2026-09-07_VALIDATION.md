# Angular derivative control: validation and handoff

7 September 2026. New artifacts only:
`ANGULAR_DERIVATIVE_CONTROL_2026-09-07.md`, `.py`, `_RESULT.json`,
`_REGISTRATION.md`, and this validation note. Earlier proofs, frozen engines,
the Card, monolith and canon were not edited.

The exact-constant checker passed first in isolation and then together with
the full independent enlarged-matrix diagnostics. The latter reconstructed
the actual charged and neutral determinant ratios at q=1e-4, 0.3, 1 and
theta=0.7, pi, and independently recovered the long Weyl Schur complement.
The maximum identity residual was 4.8000777843909e-75 at 80 decimal digits.
Angular derivatives were computed from analytic matrix vertices and trace
identities, not numerical differences. Those diagnostics check the
transcription; the note supplies the continuous proof and the constants.

Root independently reviewed sections 3–7, including the endpoint positivity,
variable count, determinant factors, infrared and ultraviolet constants,
third-derivative norm, interpolation inequalities and uniform convergence
argument, and reported no mathematical defect. The zero-mode description
was also reviewed for consistency with the actual charged equations.

The input chain is verified against the previous continuous determinant
result. The new JSON additionally binds the new note and checker and the
actual large-W limit note. Exact loaded-entry diagonal dominance establishes
invertibility of both charged bridges, supporting the q=0 kernel analysis.

Established for the exact declared family and actual s=0 limit:

* The current lepton magnitude functional is globally C3, including the
  actual charged massless angles, and differentiation through the radial
  integral is valid to that order.
* The first and second angular derivatives converge uniformly with explicit
  bounds (4/3) M^(1/3) E(s)^(2/3) and (14/3) M^(2/3) E(s)^(1/3), where E is
  the previously proved C0 error and M is explicitly bounded in the note.
* Their asymptotic rates are O(s^(2/3) log(1/s)^(10/3)) and
  O(s^(1/3) log(1/s)^(5/3)). Third derivatives converge uniformly without a
  rate asserted here.
* The first, second, and third normalized UV derivative tails above q=24
  are below 1.388e-16, 1.633e-16, and 2.122e-16 respectively. The note also
  gives explicit integrated infrared tails.

The common third derivative bound is deliberately coarse, about 6.665e9;
the error rates are mathematical convergence guarantees, not evaluations of
the true curvature or useful precision claims at modest finite W.

Still separate: finite-band certified quadrature, projected zero-mode
dispersion and exact C4 status, determinant phases, other particle sectors,
physical Card selection, and any complete-potential minimum or scalar mass.
The general per-sector extension has been communicated to the other-sector
agent; transporting it requires that sector's explicit v2 signs, inequalities,
and action multiplicities.

Execution log:
`tmp/whole_construction_repair_2026-09-07/angular_derivative_control_run.log`.
