# Geometry repair handoff

7 September 2026. Bounded repair under the whole-construction review. The main manuscript and canonical ledgers are owned by the integrating agent and were not edited in this subtask.

## Applied changes and checks

Original copies are in `tmp/whole_construction_repair_2026-09-07/geometry/`, preserving their relative paths. No scoped AGENTS.md was found.

* `scripts/108_fibre_curvature_dewitt.py` now derives curvature from the actual-variation coordinate connection, not the unscaled generator formula. It asserts the Ricci tensor, scalar and n=4 quadratic invariants, instead of merely printing a boolean.
* `series/ancillary/S06_fibre_curvature.py` is the corresponding standalone companion. It is a duplicate consistency check, not independent evidence from script 108.
* `scripts/515_fibre_scalar_curvature_signature_crosscheck.py` uses generators `S=q^-1 h/2`, the pulled-back metric `4[tr(ST)+lambda trS trT]`, and the original generator curvature. It explicitly rejects degenerate lambda rather than dividing by almost-zero Gram eigenvalues or counting a hard-coded True assertion. Historical external-programme criticism and width comparisons have been removed from the current result; their original text survives in the snapshot.
* `series/paper1_kinematic_core.tex`: corrected full curvature proof and all local curvature consumers; narrowed scalar protection to invariant functions on a fixed target; withdrew universal xi and radiative-only claims; distinguished tangent-frame compact symmetry from fibre isometries; derived the fixed-product curvature contribution with consistent EH normalization; corrected general-n trace threshold to -1/n and invariant-metric overall-sign premise. Reconciled the introduction/input summary's surviving selector/chamber claims with the already declared GR selector. All former proposition labels were retained, including labels now attached to explicit limitations.
* `kinematic_core/kinematic_core.tex`: remains explicitly marked a superseded copy. Corrected metric fibre versus tangent vector space, overall-sign premise, compact group versus product spin cover and its diagonal Z2 kernel, and physical gauge action versus frame action. Replaced its unrestricted positive-graviton-energy implication with an explicit negative-ray/GR matching premise. No attempt was made to certify its stale lattice/family claims.

Checks actually run:

1. Scripts 108 and S06: coordinate Ricci identity and eigenvalues; n=2,3,4,5 with nondegenerate lambda=0,-1/2,1. Scalars -1,-15/4,-9,-35/2. At n=4, Ricci squared 9, Riemann squared 27/2, quadratic density 117/2. Both exit 0.
2. Script 515: 38 scalar or explicit-degeneracy cases across n=2..5 and Euclidean/Lorentzian signatures. All pass, exit 0. In n=4, lambda=-1/2 has signatures (9,1) and (6,4) respectively and R=-9 in both.
3. Existing `audits/WHOLE_CONSTRUCTION_REVIEW_CHECKS_2026-09-07.py`: rerun independently in exact rational arithmetic. All coordinate Koszul/Ricci identities, invariants and isometry witnesses pass; exit 0. Its JSON reproduces the existing values.

No TeX engine was found by Get-Command for pdflatex, latexmk or tectonic. The parent agent may have a separately located engine; compilation is not claimed here. These checks establish geometry conventions, not any physical prediction.

## Integration blocks for the main manuscript

`audits/GEOMETRY_MONOLITH_REPLACEMENTS_2026-09-07.json` contains ready LaTeX blocks named `curvature_block` and `cosmological_contribution_block`. Replace the old curvature/Ricci/invariant propositions together using their labels (`prop:fibre-R`, `prop:fibre-Ricci`, `cor:fibre-curvature-complete`). The new order is Ricci, scalar, invariants. Existing formula label `eq:fibre-R` and all proposition labels are retained. Adapt `\\Ric`, `\\Riem`, `\\OO` macros if absent in the monolith.

The chosen convention is the one already explicitly printed:

\[
G_q(h,k)=\mathrm{tr}(q^{-1}hq^{-1}k)+\lambda\mathrm{tr}(q^{-1}h)\mathrm{tr}(q^{-1}k).
\]

It gives `Ric=(trH trK-n tr(HK))/4`, `R=-n(n-1)(n+2)/8`. For n=4: R=-9, Ric2=9, Riem2=27/2, quadratic GB density=117/2, Lichnerowicz term R/4=-9/4. All require lambda nondegenerate. In generator coordinates the metric is four times the trace form. Do not change this by rewriting only numeric labels.

Additional replacement text, keyed by labels rather than mutable line numbers:

### `prop:coset-killing-norms`

Replace its opening kernel claim with:

```latex
The congruence action defines Killing fields
$\xi_X(q)=X^Tq+qX$.  Evaluation at $q=\eta$ has kernel
$\mathfrak o(1,3)$ and identifies the quotient with $T_\eta F$.
This is not the kernel of the map to global Killing fields: that
infinitesimal action is faithful.  The following norms are pointwise
at $\eta$, with generator-to-variation conversion $h=2\eta S$.
They are not universal norms of each fixed Killing field over $F$.
```

Proof of faithfulness: if `X^T q+qX=0` on an open set of symmetric q, it holds on every symmetric matrix by linearity. At q=I it makes X antisymmetric; then X commutes with all symmetric matrices, hence is scalar, and antisymmetry forces X=0. The existing factor-four norm table is consistent with the repaired curvature convention if understood at eta.

### `prop:Ricci-universal` and constant-Killing-norm sentences

Replace the universal-gauge interpretation by the conditional pointwise identity:

```latex
For supplied vector fields $\xi_a$ tangent to the traceless factor,
$\mathrm{Ric}_F(\xi_a,\xi_b)=-G_F(\xi_a,\xi_b)$ at $n=4$.
This follows from the intrinsic Ricci tensor.  It does not identify
gauge generators with fibre Killing fields, imply constant pointwise
norms, or prove a universal integrated gauge threshold.  Those steps
require an actual isometric action and a specified invariant integration
prescription.  Tracelessness of a gauge-representation matrix alone
does not establish tangency to the trace-free metric-factor distribution.
```

The fixed rotation X12 has squared norm 0 at diag(1,-1,-1,-1) and 1 at diag(1,-2,-1,-1), providing an exact counterexample to fixed Killing norm constancy. Withdraw the existing `G_F(xi_a,xi_b)=c K_ab` claim unless it is imposed as separate input/proved after integration for an actual action.

### Trace reduction / 5+9 claims

Replace the assertion `SU(4)xSU(2)LxSU(2)R subset SO(5,4)` and statements that the full gauge action is automatically preserved by repartitioning with:

```latex
The trace-free vertical tangent form has signature $(6,3)$.
Its maximal compact algebra has dimension $15+3=18$, so it
cannot contain the 21-dimensional Pati--Salam compact algebra.
The previously asserted inclusion into $\SO(5,4)$ is also impossible:
its maximal compact algebra has dimension $10+6=16$.
Moving the trace direction from a vertical to a horizontal factor is
a bundle decomposition, not a theorem preserving operators, domains
or gauge actions.  Retaining the full ten-dimensional compact-frame
representation in a 5+9 physical model requires an independently
supplied coefficient bundle and connection with an explicit action.
```

An isometry of the actual curved fibre must preserve the Ricci-kernel trace line; a generic negative SO(4) frame rotation does not. Preserve the algebraic Pati-Salam identity and branching as coefficient/frame statements, not as an O'Neill isometric-fibre gauge derivation.

### Cosmological contribution (`rem:CC`, `eq:Lambda-geom`)

The machine-readable block gives the fixed-product derivation. With total metric `gX + ell_F^2 GF` and fixed finite regulated dimensionless fibre volume V, the same factor `V ell_F^10/(2 kappa14^2)` multiplies RX and `ell_F^-2 RF`. Comparing to `(Mpl^2/2)(RX-2 Lambda)` gives `Lambda_geom=-RF/(2 ell_F^2)`, not an inverse-volume formula. A volume-power law can arise only after a declared relation between ell_F and V, and a dynamical volume requires Einstein-frame Weyl terms. The monolith currently has both `-RF/(4 Vol)` and `-RF/(2 Vol_eff)`; neither follows from this elementary product reduction. Do not retain a forward observed-sign prediction based solely on RF<0.

## Downstream consumers requiring explicit follow-up

This is a list of current-source obligations, not authorization to rewrite historical gate PASS records. The original statements remain readable evidence of previous conventions. The integrated correction should mark their affected numerical outputs superseded until their actual definitions are transported.

| Consumer | Required action |
|---|---|
| `scripts/134_denote_higgs_protection.py` | Recomputes old unscaled curvature; also promotes fixed-target homogeneity to Higgs protection. Numerical normalization correction alone does not repair its physical conclusion. |
| `scripts/132_nu_higgs_mass_partition.py` | Protection premise is affected; must use a supplied physical reduced action. |
| `scripts/126_cc_magnitude_nogo.py`, `184_cc_hartle_hawking_boundary_condition.py`, `186_cc_mm_bf_constrained_conformal_mode.py`, `481_accelerating_epoch_census.py` | Separate determinant magnitude results from the unsupported inverse-volume/observed-sign inference; recompute any retained geometric coefficient under an explicit action. |
| `scripts/586_foundation_semantic_propagation.py`, `587_curved_fibre_spinor_operator_audit.py`, `603_lambda_hda_bridge_necessity.py` | Text needles hard-code -36 or R/4=-9. Supersede documentary checks; do not present replacement strings as independent mathematics. |
| `scripts/632_curved_fibre_lichnerowicz.py` and Gate 632 artifacts | Actual generator-based operator/curvature calculation still uses the old scale, as well as source needles. Transport the metric, Casimir/Laplacian, spin connection and R/4 together; the negative-curvature obstruction to Lichnerowicz positivity survives. |
| Scripts 227/278/302/320 and scalar/physical-spinor Plancherel or cone spectral work | Audit root/Casimir normalization before changing eigenvalues or gaps. For uniform metric rescaling by 4: scalar Laplacian eigenvalues divide by 4, Dirac eigenvalues by 2, lengths multiply by 2 and volume density by `4^(d/2)`. Actual physical relative trace and matching may absorb scale changes; do not multiply final predictions mechanically. Cone essential-self-adjointness thresholds must transport radial and link scales together. |
| `scripts/511_a4_cross_sector_gauge_quartic.py`, gravitational gauge-threshold and Ricci-universality formulas | Need an actual gauge-isometry map and regulated integrals before the group-universal claim can be retained. Replacing -4 by -1 only repairs the intrinsic pointwise identity. |
| `series/README.md`, `scripts/489_build_publication_packages.py`, generated/archival paper copies | Still reproduce -36. Update active landing pages/build templates through the integration owner; retain immutable historical evidence with a supersession notice. |

## Additional issues found during repair

1. **Overall-sign omission in uniqueness.** Schur's lemma gives `a tr(HK)+b trH trK`, with a nonzero but not necessarily positive. Modding out positive scale leaves a sign choice. The two owned standalones now state that choice explicitly. Apply the same correction to main uniqueness claims; selecting a positive traceless coefficient is not a consequence of invariant-form classification.
2. **Dimension-dependent degeneracy.** For base dimension n, trace degeneracy is lambda=-1/n. Paper1 used -1/4 in its general-n dimension proposition. Corrected locally. The n=4 results are unchanged.
3. **Fibre topology conflated with stabilizer components.** Main `rem:discrete` says simultaneously F~S3 and pi0(F)=Z2xZ2. The ordinary Lorentz-metrics fibre is connected and deformation retracts to RP3; the time-oriented double cover is connected and retracts to S3. Thus pi1 is Z2 or 0 respectively; stabilizer components are not connected components of F. This affects the claimed derivation of discrete physical symmetries and theta sectors. Require one declared bundle convention and a separate physical symmetry lift; neither version derives CP invariance from pi0.
4. **Product volume cancellation.** The erroneous inverse-volume law is independent of the curvature factor-four discrepancy and changes the claimed cosmological derivation. The fixed-product repair above is exact under its explicitly stated hypotheses.
5. **Superseded-core scope.** `kinematic_core.tex` remains marked superseded but still contains unconditional generation/cap statements elsewhere. Geometry repair does not certify those claims; current canonical family/APS/auxiliary-cap premises must govern them.

These are tractable definition and dependency repairs. A physical isometric gauge action, admissible noncompact reduction, completed scalar symmetry theorem, and normalized spectrum are substantive remaining construction tasks rather than typography.
