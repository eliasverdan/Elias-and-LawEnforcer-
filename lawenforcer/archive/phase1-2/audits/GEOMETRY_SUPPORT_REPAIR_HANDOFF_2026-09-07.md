# Geometry support repair and integration review

7 September 2026. Follow-up to `GEOMETRY_REPAIR_HANDOFF_2026-09-07.md`; that earlier handoff has not been rewritten. The main manuscript was inspected read-only and was concurrently being integrated by the parent agent, so source locations below identify the inspected state rather than final line numbers.

## Script 134

Replaced the active evaluator's false physical Higgs-protection certificate with a bounded geometry check. It now computes the actual-variation curvature from the coordinate connection, verifies its factor-1/4 double-commutator representation, computes R=-9 and the trace-null Ricci decomposition, and checks a mathematical Fourier-series enclosure. Five finite checks pass.

The script no longer assigns `dRF_dphi=0` or `xi=0` and counts the assignment as a physical proof, claims removal of HiggsHierarchyNote dependence, or reports a forward Higgs mass from inserted coupling/KK/Casimir coefficients. Its machine-readable physical statuses are explicitly:

* Higgs tree potential: OPEN.
* Non-minimal coupling: OPEN.
* Higgs mass: OPEN.
* Companion-note independence: NOT ESTABLISHED.

The retained Fourier check uses the integral-test remainder for the positive `sum m^-3` series. It demonstrates convergence of that mathematical series only. No physical spectrum, vacuum, sign of a physical potential or mass is inferred.

## Script 632

The August script constructed only symmetric-pair matrices, their Ricci tensor and a scalar-curvature contribution. It never constructed a physical Dirac spectrum, so the repair does not pretend to transport one.

The active evaluator now uses actual-variation basis h, generators `S=eta h/2`, and pullback metric `4[tr(ST)+lambda trS trT]`. Exact Fraction arithmetic replaces its unavailable SymPy dependency. Nineteen checks pass, including:

* Symmetric-pair dimensions, involution eigenvalues and bracket closure.
* The exact congruence derivative `S^T eta+eta S=h`.
* Ricci identity `(v tensor v-4G0)/4`.
* The rank-one inverse hypotheses `G0 u=v`, `v.u=4`, `Ric u=0`, proving scalar independence for all lambda except -1/4.
* Exact inverse checks at four nondegenerate lambda values and rejection at degeneracy.
* Exact congruence decomposition deriving signatures (6,4), (6,3,1), (7,3).
* R=-9 and R/4=-9/4.
* The formal degenerate equality `Ric=-G_{-1/4}`, with no nondegenerate Einstein member.

Original generator-unit values -36 and -9 are retained only in an explicitly historical diagnostic JSON field. The verdict is `GEOMETRY CHECKED; PHYSICAL OPERATOR OPEN`; `spectrum_constructed`, `domain_constructed` and `mass_computed` are all false. No current main-manuscript or contract string is treated as mathematical evidence.

The description of `theta(X)=-eta X^T eta` was also corrected: because its fixed group O(1,3) is noncompact, this is a symmetric-pair involution, not a Cartan involution. The old claim that negative curvature "works against masslessness" is withdrawn. Negative scalar curvature alone neither implies nor excludes harmonic spinors. The familiar positive-curvature vanishing theorem also needs a positive Riemannian operator realization and global/domain hypotheses, absent from the indefinite physical fibre.

An additive note, `audits/GATE632_NORMALIZATION_CORRECTION_2026-09-07.md`, preserves the distinction from the original frozen Gate 632 registration and results. The historical gate file was not modified.

## Validation and artifacts

Both corrected scripts run with exit 0 in text and JSON modes. Their JSON interfaces were parsed, and the explicit OPEN/no-mass statuses were checked. Both pass Python compilation. A successful exit certifies finite mathematical checks, not completion of the physical construction.

Original files, JSON results and the validation record are under:

`tmp/whole_construction_repair_2026-09-07/geometry_followup/`

The additional general-n curvature-invariant check used the actual-variation commutator formula and a trace-orthonormal basis. For n=2,3,4,5,6 the contracted Riemann squares were 1,75/16,27/2,245/8,60, matching `n(n-1)(n+2)^2/32`. This is an extra finite consistency check, not a replacement for a general proof or the independent coordinate calculation.

## Read-only main-manuscript review findings sent for integration

1. **Duplicate label.** The integration initially retained `eq:Lambda-geom` both in the cosmology section and the new `rem:CC` equation. Keep one canonical label and rename/remove the other. This is a new integration issue.
2. **Trace-generator norm.** `prop:coset-killing-norms` lists the raw trace generator `I=sum E_mu_mu` with norm -4. With the corrected, already printed convention, `xi_I=2eta` has norm -16. The eigenvalue -4 belongs to the normalized generator I/2. Either change the table's generator to I/2 or report raw -16 and explain the distinction. The adjacent diagonal Gram matrix explanation is otherwise consistent; its eigenvectors must be normalized in coefficient coordinates before eigenvalues are called generator norms.
3. **Scalar table not updated.** The O'Neill table still displayed `xi_tree=0` after `prop:xi-zero` had been narrowed. It must say conditional/reduction-dependent. Its physical gauge-action interpretation also needs the existing supplied-connection and actual-action caveats.
4. **Downstream Ricci-universality remnants.** `rem:unif-status` still cited the repaired conditional pointwise proposition as a second exact universal-threshold mechanism. The later all-order threshold discussion still invoked the same transitive action as proof of `V_tree=xi_tree=0` and universal integrated F2 coefficients. Neither follows from the revised pointwise Ricci contraction. Retain any independently established complete-multiplet cancellation under its own spectrum assumptions; withdraw the purported additional homogeneous-fibre protection until an actual action and regulated integral are supplied.
5. **Submersion signature.** The O'Neill appendix introduction calls the indefinite (7,7) total metric over Lorentzian base a Riemannian submersion. It is pseudo-Riemannian after choosing the metric and horizontal distribution; positivity and ordinary norm interpretations do not follow.

The integrating agent was notified of these points while editing the main source. This audit records the review findings, not a claim that they remained uncorrected at the end of integration.
