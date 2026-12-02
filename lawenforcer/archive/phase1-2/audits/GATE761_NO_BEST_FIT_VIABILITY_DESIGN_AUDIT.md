# Gate 761 design audit: no-best-fit viability of the frozen two-domain EFT

**Date:** 2026-08-31  
**Dependencies:** Gates 758--760  
**Status:** **PREREGISTRATION ONLY -- NO GATE-761 MODEL EVALUATION OR DATA-SELECTED PARAMETER CHOICE HAS BEEN PERFORMED**  
**Maximum possible result:** conditional matched-EFT viability, never a derivation of the low scale or flavour data

## 1. Question and honest scope

Gates 758--760 leave a coherent external two-domain effective field theory,
but not a derived dynamics.  Gate 761 should ask the deliberately weaker and
useful question

\[
 \textit{after declaring the missing EFT inputs, does a robust region of the
 same frozen theory describe known particle physics?}
\]

It must not ask for the best point, and it must not call matched quantities
predictions.  The purpose is to decide whether a successor geometry would be
trying to derive a healthy mechanism or merely encode a finely selected
numerical corner.

There are three possible scientific outcomes.

1. A non-negligible, locally stable region survives.  The two-domain
   mechanism is worth trying to derive from a successor geometry.
2. Isolated or highly sensitive solutions exist.  The EFT can be made to
   work, but deriving those values geometrically would look like hiding a
   fit.
3. No viable region is seen with quantified resolving power.  This version
   of the working-dynamics track should stop.

A Gate-761 success cannot repair Gate 759 or Gate 760.  The full Real/eta
domain remains conditional, the Pati--Salam boundary projector remains
external, and the weak length is fixed by one calibration datum rather than
derived.  The strongest licensed success label is therefore `EXIT C`, not
`EXIT D`.

## 2. Frozen structural card

The following data are fixed before any numerical evaluation and are not scan
variables.

- The internal space is the two-edge graph
  \(I_w=[-\ell_w,0]\cup I_H=[0,L]\), with only a four-dimensional
  Standard-Model junction shared between the edges.
- The short bulk group, long bulk group, endpoint subgroups, and gauge
  projectors are exactly those of Gate 758.
- The only scalar zero modes are the four
  \(\operatorname{Spin}(5)/\operatorname{Spin}(4)\) components of the long
  connection \(A_5\).
- The fermion multiplicities and ordinary chiral projectors are the Branch-A
  Gate-759 card: three high-edge Pati--Salam families and three each of the
  long-edge \(Q=(3,4)_{1/6}\) and \(L=(1,4)_{-1/2}\) Dirac mediators, with
  opposite endpoint projectors and no mediator zero mode.
- Majorana mass is implemented only as the gauge-consistent, junction-local
  \(N^c\) symmetric matrix allowed by compensated triality.  No universal
  \(\alpha=1/3\) twist and no whole-multiplet charge-conjugating condition is
  inserted.
- The compensated particle-triality action, zero localized continuous
  anomaly vector, and zero-inflow covering-group representative are retained.
  The unresolved faithful-quotient eta lift is an explicit conditional
  premise, not silently declared solved.
- No new bulk, boundary, spectator, mirror, scalar, hypercolour, or spanning
  field is allowed.  No primitive bilocal operator is allowed.
- The background is fixed.  There is no radion potential in Gate 761.
- Calculations use the complete two-derivative bulk and junction action
  described below.  Higher-derivative terms enter only through a
  preregistered EFT-error envelope; their coefficients may not be adjusted to
  rescue a point.

Changing any item above creates a different model and requires a new gate.

## 3. A hidden-ledger warning

Accepting only \(L\), a Majorana matrix, and six flavour bridges is not enough
to define the calculation.  Gates 758--760 also leave independent

\[
 \ell_w,\quad g_{w5,A},\quad g_{H5,B},\quad z_a,
 \quad M_{\Psi_L},M_{\Psi_R},M_Q,M_L,
\]

as well as boundary kinetic matrices and endpoint Higgs-kinetic terms.  They
change the spectral roots and Wilson potential.  Setting them to zero,
identity, or equality after looking at phenomenology would be a hidden fit.
They must either be matched by a declared calibration equation or sampled in
the finite card below.

The full five-dimensional EFT contains infinitely many higher-dimensional
operators.  Gate 761 is therefore explicitly a leading-order EFT test.  It
is valid only at points where naive-dimensional-analysis and scale-variation
errors from the omitted tower are smaller than the registered observational
margins.

## 4. Finite operational parameter ledger

The ledger is stated in basis-invariant variables wherever possible.  Bulk
kinetics are made canonical by field redefinitions; redundant family
rotations are quotiented before sampling.

| class | finite Gate-761 data | treatment |
|---|---|---|
| discrete structure | graph, groups, representations, projectors, compensated triality, zero-inflow representative | fixed, never scanned |
| overall electroweak length | \(L\) | one declared calibration input, fixed by \(G_F\) only after a nonzero Wilson minimum exists |
| high/low separation | \(r=wL=\pi L/(2\ell_w)\) | external conditioning coordinate; reported in fixed logarithmic slices, never inferred from the Higgs mass |
| bulk gauge kinetics | six positive \(g_{w5,A}^2/\ell_w\) and \(g_{H5,B}^2/L\) combinations | three low-energy combinations calibrated to \(g_3,g_2,g_Y\); the remaining positive localization fractions are sampled |
| junction gauge kinetics | \(z_3,z_2,z_1\) and one allowed abelian mixing coordinate if present in the exact quotient | sampled through the same positive gauge-localization simplex |
| bulk fermion masses | Hermitian \(M_{\Psi_L}\ell_w,M_{\Psi_R}\ell_w,M_QL,M_LL\) | canonical flavour bases make their three eigenvalues explicit; sampled, with relative orientations carried by junction matrices |
| junction fermion kinetics | one positive Hermitian high-side and one positive Hermitian long-side matrix for each of \(q,u,d,\ell,e,N\) | sampled by eigenvalues and Haar orientations; retained in the exact momentum-dependent boundary response |
| flavour bridge | \(\lambda_q,\lambda_u,\lambda_d,\lambda_\ell,\lambda_e,\lambda_N\), each complex \(3\times3\) | accepted matched EFT input; three matrices are sampled and three are obtained by the fixed matching map in Section 6 |
| Majorana input | complex symmetric \({\cal M}_N\) with six complex entries | obtained by the fixed neutrino matching map, then tested for natural size and conditioning relative to \(w\) |
| Higgs kinetics | the bulk normalization plus one junction and one far-end \(F_{\mu5}^2\) coefficient for the irreducible Higgs doublet | positive dimensionless ratios sampled |
| topological data | allowed integer Chern--Simons/eta representative | fixed to the Gate-759 zero-inflow branch; mass-sign crossings that require a jump invalidate continuity of that sample |
| EFT control | cutoff \(\Lambda_5\), matching scale, and scale-variation prescription | \(\Lambda_5\) is computed by the fixed NDA rule from the largest bulk coupling; it is not an adjustable rescue scale |

If exact subgroup analysis splits an entry in this table into more independent
coefficients, every split coefficient must be added before the first model
evaluation and the card re-hashed.  It may not be discovered and then fixed
to a preferred value.

## 5. Natural coordinates and frozen ranges

The following convention defines “order one” operationally.  It is a
preregistered measure choice, not a theorem of the metric bundle.

### 5.1 Dimensionless magnitudes

- A nonsingular dimensionless bridge or Majorana tensor is written in singular
  value or Takagi form.  Each natural singular value lies in
  \([1/3,3]\), logarithmically uniformly; unitary matrices are Haar distributed
  and physical phases are uniform on \([0,2\pi)\).
- A positive kinetic matrix is sampled by Haar eigenvectors and eigenvalues
  logarithmically uniform in \([1/3,3]\) relative to its canonical bulk
  contribution.
- Each dimensionless Hermitian bulk-mass eigenvalue is uniform in
  \([-3,3]\).  Exponentially small four-dimensional overlaps may arise from
  propagation with these order-few masses; exponentially small primitive
  bridge entries may not be inserted.
- Positive contributions to each observed four-dimensional inverse gauge
  coupling are represented as fractions on a simplex and sampled with the
  uniform Dirichlet measure.  A point is in the natural interior only if every
  active fraction exceeds \(0.1\).  Abelian mixing is sampled uniformly in
  \([-1/2,1/2]\) and is also subject to positivity of the full kinetic form.
- Each endpoint Higgs-kinetic ratio is log-uniform in \([1/3,3]\).

The natural Majorana branch requires all Takagi singular values of
\({\cal M}_N/w\) to lie in \([1/3,3]\).  Allowing a separate arbitrary
Majorana scale is permitted only as a reported extended-EFT branch and cannot
produce a Gate-761 natural pass: it introduces another unexplained
dimensionful ratio.

### 5.2 The two-scale coordinate

Because Gate 760 did not derive \(r=wL\), no probability claim may depend on
an unannounced prior for it.  The main analysis is stratified at

\[
 \log_{10}r=2,3,\ldots,16.
\]

The viable fraction is reported separately in every slice.  A region may be
called robust in the high/low separation only if the same connected branch
passes at two adjacent slices, giving at least one full decade of clearance.
If a prior programme result later supplies a unique \(w\), its implied slice
and its two neighbours are reported without selecting the best of them.

### 5.3 Sampling stream

For each \(r\) slice use the first \(2^{18}\) points of a scrambled Sobol
sequence in the quotient coordinate cube, with integer scramble seed
`761094`.  Failed domains and failed matching roots count in the denominator.
The sequence may be extended only by complete powers of two, using the same
stream and unchanged cuts.  Optimizers, Markov chains conditioned on data,
and hand-selected benchmarks cannot establish a pass.  They may be used only
afterward to diagnose a failed or tuned branch and must be labelled as such.

## 6. Declared matching map: inputs are not predictions

Precision flavour values should not be treated as random predictions of
matrices that have explicitly been accepted as matched inputs.  Conversely,
calling an unrestricted numerical minimization “matching” would hide tuning.
Gate 761 therefore uses a fixed algebraic/continuation map.

At the matching scale \(\mu=L^{-1}\), choose a weak-basis convention in which
\(Y_d\) and \(Y_e\) are diagonal and positive and

\[
 Y_u=V_{\rm CKM}^{\dagger}\operatorname{diag}(y_u,y_c,y_t).
\]

The target matrices are obtained by running the registered low-energy data
card upward.  For every residual scan point:

1. sample \(\lambda_q,\lambda_\ell,\lambda_N\) with the invariant measure of
   Section 5;
2. compute the exact bulk and boundary transfer kernels, including kinetic
   matrices;
3. solve the full charged spectral matching equations for
   \(\lambda_u,\lambda_d,\lambda_e\), using the factorized formulas only as
   initial checks;
4. construct the registered light-neutrino matrix and solve the exact neutral
   spectral equation for the symmetric \({\cal M}_N\); the ordinary seesaw
   formula may replace the exact tower only if its error is certified below
   one percent at that point; and
5. retain every continuously connected root.  Do not select the root with the
   best later Higgs or precision score.

The low-energy gauge couplings calibrate exactly three gauge-kinetic
combinations.  After the Wilson potential has a stable, electromagnetism-
preserving nonzero minimum, \(G_F\) calibrates \(L\).  If no such minimum
exists, \(L\) is not set and the point fails; the weak scale may not be used to
move the minimum.

Thus the following are explicitly **calibration data**, not Gate-761
predictions:

- \(g_3,g_2,g_Y\) at the registered reference scale;
- \(G_F\), used once to set the overall length;
- charged-fermion masses and the CKM matrix, used to define the bridge match;
- the registered neutrino mass splittings and PMNS data used to define
  \({\cal M}_N\).

Unmeasured lightest-neutrino mass and Majorana phases are treated on a frozen
grid over the data-card domain and reported separately.  Choosing them after
examining the Higgs potential is prohibited.

A matching root is **natural** only if every solved bridge singular value lies
in \([1/3,3]\), every singular value of \({\cal M}_N/w\) lies in
\([1/3,3]\), and the normalized matching Jacobian has condition number below
100.  A root outside those ranges can be recorded as an existence witness but
cannot contribute to the natural viable volume.

## 7. Forward computation required at every retained root

The following calculation is mandatory; a textbook one-interval potential or
zero-mode seesaw substituted without an error certificate is insufficient.

1. Form the coupled Euclidean boundary matrix
   \({\mathbb M}_s(p_E,\theta)\) for gauge, ghost, high-edge, long-edge and
   neutral Majorana sectors, with all kinetic and mixing matrices included.
2. Compute
   \(\rho_s(-p_E^2;\theta)=\det{\mathbb M}_s(p_E,\theta)\), and verify its
   roots against analytic decoupling and zero-mixing limits.
3. Evaluate the subtracted finite Wilson functional
   \[
   V(\theta)-V(0)=\frac12\sum_s(-1)^{F_s}n_s
   \int\frac{d^4p_E}{(2\pi)^4}
   \log\frac{\rho_s(-p_E^2;\theta)}{\rho_s(-p_E^2;0)}.
   \]
4. Find all gauge-inequivalent stationary points, compare their vacuum
   energies, and compute the complete Wilson-angle Hessian and canonical
   kinetic matrix.  Selecting a desired local minimum while a lower
   colour- or charge-breaking vacuum exists is forbidden.
5. Extract pole masses and residues from spectral zeros, not from
   single-interval approximations.  Run them to the comparison scales with
   the frozen threshold prescription.
6. Match the complete heavy spectrum onto the registered precision and
   flavour operator basis and evolve those coefficients to their measurement
   scales.
7. Repeat the high-edge response at \(r/2,r,2r\) while holding the low
   dimensionless card fixed.  Confirm saturation and absence of a
   positive-power-\(w\) Higgs term.

## 8. Non-data consistency tests

A point is structurally healthy only if all of the following hold before any
comparison with observations.

- The coupled gauge--ghost--fermion domain is self-adjoint and BRST
  compatible, with no tachyon or negative-norm pole.
- Every kinetic Schur complement is positive and has condition number below
  100.
- There are exactly three chiral Standard-Model families; every other fermion
  obeys \(m_{\rm exotic}L\ge1\).  This vetoes a bulk-mass-generated quasi-zero
  mediator independently of experimental limits.
- The global Wilson minimum preserves \(SU(3)_c\times U(1)_{\rm em}\), breaks
  electroweak symmetry, and has a strictly positive physical Hessian.
- The five-dimensional NDA cutoff obeys \(\Lambda_5L\ge10\), every reported
  pole lies below the cutoff, and the largest loop-expansion parameter is
  below \(1/2\).
- Varying the matching scale between \(1/(2L)\) and \(2/L\) leaves the vacuum
  branch intact and changes each forward observable by less than 25 percent.
- The fitted large-\(r\) logarithmic slope of
  \(m_{H,\mathrm{can}}^2L^2\) is compatible with zero within the numerical
  error envelope, no \(w\)-dependent light pole occurs, and an explicit
  \(w^2H^\dagger H\) coefficient is absent.
- The compensated-triality selection leaves every computed
  \(\Delta B=1,2\) Wilson coefficient exactly zero.  Numerical smallness is
  not a substitute for the symmetry zero.
- The fixed eta/Chern--Simons branch is not crossed by a regulator mass-sign
  change.

Failure of an EFT-control item makes the point invalid, not phenomenologically
excluded.  If omitted local operators enter a holdout observable at the same
order as the calculated term, the corresponding Gate-761 statement is
`EXIT X` until those operators are added to a prospectively frozen card.

## 9. Observational holdout tests

Before the first model evaluation, a separate machine-readable data card must
be committed and hashed.  It must identify the data release, renormalization
scheme, central vector, covariance matrices, one-sided likelihoods, and the
fixed theory-error rule.  Updating a measurement requires a new version of
the gate, not an edit to the old card.

The holdout data -- never used in Section 6 matching -- are:

1. the Higgs pole mass and width;
2. the electroweak pole relation and oblique/non-oblique precision set,
   including the complete correlations used for \(S,T,W,Y\) or their chosen
   equivalent basis;
3. Higgs coupling modifiers obtained from spectral residues, especially the
   gauge-Higgs relation and the top coupling;
4. direct limits on gauge, fermion and neutral KK resonances using the
   predicted masses, widths and branching fractions rather than mass-only
   exclusions;
5. the registered \(\Delta F=2\), rare-decay and radiative-flavour set;
6. charged-lepton flavour violation, lepton non-unitarity and electric dipole
   moments;
7. neutrinoless double beta decay and cosmological neutrino-mass bounds for
   each preregistered lightest-mass/phase branch; and
8. perturbative unitarity bounds below \(\Lambda_5\).

For a two-sided correlated block, acceptance means a preregistered profile-
likelihood \(p\)-value of at least 0.05 after adding the frozen EFT theory
covariance.  Every one-sided limit must satisfy the published 95-percent
criterion.  The theory covariance is fixed by scale variation and the NDA
remainder before unblinding; it may not be enlarged after a discrepancy is
seen.

The charged masses, CKM matrix, calibrated neutrino matrix, gauge couplings,
and \(G_F\) must still be reproduced to the numerical tolerance of the
matching solver, but they do not contribute to the holdout goodness of fit.

## 10. “Open and natural” versus “tuned or codimension”

Let \(u\in[0,1]^d\) denote the residual Sobol coordinates after quotienting
redundancies, and let \({\cal A}_r\) be the subset at fixed \(r\) that has a
natural matching root, passes every non-data health test, and passes every
holdout likelihood.

Openness itself is not defined by a Monte Carlo percentage.  Within a
nonsingular spectral chamber the observable map is continuous, so a point
with strict margins has an open neighbourhood.  The numerical certificate
must make that neighbourhood larger than numerical and EFT truncation error:
using interval arithmetic or a validated Taylor model, enclose every
constraint on an intrinsic ball and prove

\[
 B_{r_{\rm cert}}(u_0)\subset{\cal A}_r,
 \qquad r_{\rm cert}\ge0.02,
\]

where the metric uses logarithmic positive coefficients, Frobenius/geodesic
matrix tangents and circular phase distance.  The same inclusion is repeated
after independently rescaling each operator-class metric weight through
\([1/3,3]\).  Sampling discovers candidate centres; it does not prove this
containment.  A ball smaller than the first omitted-order displacement or the
numerical enclosure counts as unresolved.

### 10.1 Global volume

For each slice report

\[
 f_r={N({\cal A}_r)\over2^{18}}
\]

with an exact 95-percent binomial interval.  Although Sobol points are not
independent Bernoulli draws, the binomial interval is retained as a
conservative reporting convention and must be cross-checked with eight equal
Sobol sub-blocks.

This fraction is a diagnostic under the explicitly chosen order-one measure,
not a prior-free probability of the theory.  It must be accompanied by the
validated-ball certificate above and by the result under at least one smooth
alternative radial density on the same compact card.  A qualitative verdict
that reverses under that reweighting is `EXIT R`, not `EXIT C`.

An **open natural region** requires the lower 95-percent bound on \(f_r\) to
exceed \(10^{-2}\) in two adjacent \(r\) slices.  The one-percent threshold is
an operational preregistered meaning of “not a small corner”; it is not
advertised as a fundamental probability.

### 10.2 Local robustness

Take the first 32 accepted points in Sobol order, not the most attractive
ones.  Around each, generate 4096 fixed-seed local points by changing positive
magnitudes multiplicatively by \(e^{\pm0.1}\), signed bulk masses additively by
\(\pm0.1\), phases by \(\pm0.1\) radians, and simplex coordinates by the
corresponding tangent displacement.  Re-run the declared matching map at each
local point.

At least 16 of the 32 centres must retain a local accepted fraction of at
least 0.1.  Each such centre must be at least 0.02 in normalized distance from
the scan-box boundary and from a kinetic, Hessian, spectral, or matching-
Jacobian discriminant.

### 10.3 Sensitivity and cancellation

For the same centres compute normalized singular values of the matching map
and the logarithmic response of every holdout observable.  Require

\[
 \Delta_{\rm max}=\max_{a,i}
 \left|{\partial\ln O_a\over\partial\ln p_i}\right|\le10
\]

for at least 16 centres, with zero observables treated by an absolute
symmetry-preserving derivative.  Also decompose the Wilson curvature into
gauge, ghost, \(Q\), \(L\), high-edge and neutral sectors and require

\[
 {cal T}_H={\sum_s|\partial_\theta^2V_s|\over
 |\sum_s\partial_\theta^2V_s|}\le10.
\]

This prevents a small Higgs curvature obtained only by cancelling two much
larger unrelated contributions.

A point is classified as **tuned/codimension** if it is viable but any of the
following is necessary: an input outside the natural card, a matching
Jacobian condition number at least 100, \(\Delta_{\rm max}>10\),
\({\cal T}_H>10\), proximity below 0.02 to a discriminant or scan boundary,
local accepted fraction below 0.1, or global viable fraction at most one
percent.  An algebraic benchmark on a determinant-zero or Hessian-zero surface
is a codimension witness even if its central observables agree perfectly.

## 11. Deterministic exits and kills

The Gate-761 exit is fixed by the following order.

### `EXIT C / 761-NATURAL-MATCHED-EFT-REGION`

All computations are reproducible; at least one validated intrinsic ball of
radius \(0.02\) is contained in the viable set above numerical and truncation
error; at least two adjacent \(r\) slices meet the global one-percent lower
bound; and the local, sensitivity, cancellation, EFT-control and holdout
criteria all pass under the registered measure stress test.  This licenses a
successor-geometry search for the missing Real/Majorana datum and stabilized
scale relation.  It does not license calling the calibrated flavour or weak
scale predictions.

### `EXIT R / 761-ONLY-TUNED-MATCHED-SOLUTIONS`

At least one fully consistent holdout-viable point exists, but the `EXIT C`
volume or robustness criteria fail.  The point may be retained as a matched
benchmark, but it does **not** license inventing a geometry to reproduce its
parameters.

### `EXIT O / 761-NO-NATURAL-VIABLE-REGION`

No accepted point occurs and, in every relevant \(r\) slice, the 95-percent
upper bound on the viable fraction is below \(10^{-4}\), or a structural kill
proves that no point in the frozen card can pass.  This exit rejects natural
viability, not the mathematical existence of a set smaller than the stated
resolution.

### `EXIT X / 761-NOT-COMPUTATIONALLY-DEFINED`

The spectral determinant, matching-root enumeration, global-minimum search,
data covariance, or EFT uncertainty is incomplete; numerical convergence
fails; or an unsupplied counterterm contributes at leading order.  Missing
calculations may not be converted into permissive nuisance parameters.

Registered kills are:

| kill | trigger |
|---|---|
| `K761-CARD` | a field, operator, projector, range, likelihood or prior is changed after evaluation |
| `K761-MATCH` | no natural, nonsingular calibration root exists |
| `K761-VAC` | no stable global electroweak vacuum preserving colour and electromagnetism |
| `K761-HIGGS` | Higgs mass/couplings fail the holdout card or require \({\cal T}_H>10\) |
| `K761-SPEC` | a quasi-zero exotic, tachyon, ghost or direct-search failure occurs |
| `K761-EW` | the correlated electroweak holdout fails |
| `K761-FLAV` | a quark/lepton flavour, EDM, non-unitarity or neutrino holdout fails |
| `K761-EFT` | cutoff, loop, scale-variation or omitted-operator control fails |
| `K761-W` | a positive-power-\(w\) response or \(w\)-dependent light pole reappears |
| `K761-Z3` | a computed \(\Delta B=1,2\) coefficient is nonzero |
| `K761-TUNE` | only boundary-adjacent, ill-conditioned or high-sensitivity solutions survive |

## 12. Anti-fitting protocol and required artifacts

Before evaluating one physical sample, commit and hash:

1. the structural and finite parameter card;
2. the coordinate map, ranges, Sobol seed and sample count;
3. the calibration data and exact matching convention;
4. the holdout data vector, covariances and one-sided likelihoods;
5. the theory-error and NDA rules;
6. analytic spectral benchmarks and synthetic-data unit tests; and
7. the exit logic above in executable form.

The run must serialize every attempted point, including domain failures; all
matching roots; all stationary points; numerical error estimates; and the
reason for rejection.  The headline report must include the denominator,
viable counts per \(r\) slice, confidence bounds, local-volume results,
sensitivity distributions and the full kill histogram.  Reporting only the
best benchmark is a failed gate.

The data card may be used while constructing the matching targets, but the
holdout vector remains blinded until spectral, RG and validation tests pass on
synthetic cards.  Unblinding is one-way.  A bug fix after unblinding requires
retaining both old and corrected results with a new code hash.

## 13. Recommended interpretation

This design gives option 1 a legitimate but narrow job.  It can establish
that the Wilson-Higgs/two-domain mechanism is a viable matched EFT over a
robust region.  It cannot establish why \(L\), the Majorana tensor or flavour
factorization take their values, and it cannot turn them into predictions.

Only `EXIT C / 761-NATURAL-MATCHED-EFT-REGION` should trigger the proposed
successor-theory gate.  That next gate should then seek one coherent geometry
that derives a Real/charge-conjugating boundary datum, restricts the
Majorana/flavour tensors, stabilizes the length, and preserves the Higgs
firewall and compensated triality.  An `EXIT R` would instead say that the
successor search is likely to encode a fit; `EXIT O` would close this
two-domain dynamics route at the declared resolution.

**DESIGN VERDICT: Gate 761 is well posed only as a prospectively frozen,
matched-EFT viability and validated-open-region test.  The exact finite
coefficient manifest, coupled spectral/RG evaluator, data-card hash and
validated enclosure do not yet exist, so the current physical status is
`NOT EVALUABLE`; no Gate-761 physics result has been computed.**
