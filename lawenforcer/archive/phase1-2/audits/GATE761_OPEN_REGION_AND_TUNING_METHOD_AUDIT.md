# Gate 761 open-region and tuning methodology audit

**Date:** 2026-08-31  
**Scope:** method for the frozen Gate-758--760 external EFT; no physical scan
is claimed here  
**Dependencies:** `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md`,
`gates/700-799/FERMION_DOMAIN_AND_COMPENSATED_TRIALITY_GATE_v94.md`, and
`gates/700-799/FORCED_TRANSMUTATION_AND_HOSOTANI_GATE_v94.md`  
**Companion self-test:**
`audits/GATE761_OPEN_REGION_AND_TUNING_METHOD_PROTOTYPE.py`

## Executive result

The proposed feasibility calculation should not search for a best-fit point
and should not use a prior-dependent Monte Carlo fraction as its main answer.
The right primary question is geometric:

\[
  \textit{does the controlled, quotient parameter manifold contain a
  certified finite ball whose every point is viable?}
\]

A single viable point proves almost nothing: it may sit on a cancellation,
a zero-mode threshold, a singular kinetic matrix, or a bifurcation of the
Hosotani vacuum.  Conversely, a posterior fraction such as "2% of points
work" changes when coordinates, scan limits, or priors are changed.  A
validated ball contained in the viable set is an existence statement and is
independent of the sampling measure used to discover it.

The calculation should therefore report four logically distinct facts.

1. **Existence/open-set certificate:** a rigorously enclosed ball or box lies
   inside all theoretical and observational inequalities.
2. **Robustness:** the certified inradius, the distances to spectral and EFT
   control walls, and the full worst-case margin profile under perturbations.
3. **Naturalness mechanism:** small quantities arise from an enhanced
   symmetry, a stable geometric suppression, or neither; cancellations and
   near-critical thresholds are recorded explicitly.
4. **Predictivity ledger:** every observable used to determine `L`, the
   Majorana matrix, a flavour bridge, or any other matched coefficient is an
   input and cannot also be counted as a successful prediction.

This method can distinguish a robust but nonpredictive EFT from a tuned EFT.
It cannot assign a prior-free probability that the theory is "likely": no
such probability exists without a measure on theory space.

## 1. What must be frozen before a scan

Gates 758--760 define a coherent leading two-domain action, but they do not
yet define a finite numerical parameter vector.  Gate 758 explicitly notes
the infinite tower of symmetry-allowed higher-dimensional operators.  A
feasibility claim therefore requires a declared accuracy and truncation.

Before examining any phenomenological output, freeze:

- the derivative/loop order retained in the bulk and on every boundary;
- the regulator, subtraction prescription, common matching scale and exact
  threshold convention;
- the cutoff/control criterion, including the minimum accepted `Lambda_5 L`
  and the truncation uncertainty assigned to omitted operators;
- every independent leading coefficient, including coefficients that are
  inconvenient for the spectrum or Higgs potential;
- the complete self-adjoint fermion domain and regulator-compatible
  Majorana/eta branch;
- the list of calibration observables, experimental corridors, theoretical
  inequalities and numerical tolerances; and
- the rule for enlarging the search domain if no viable cell is found.

Setting an allowed leading coefficient to zero is permitted only when its
zero is protected by a symmetry of the complete declared action.  Otherwise
it is a slice through the EFT rather than the frozen EFT.  Omitted higher
operators should be represented either by bounded nuisance coefficients with
NDA normalization or by a rigorous theory-error enclosure; treating them as
exactly zero would make a narrow viable region meaningless.

The parameter manifest should have one row for every coefficient with:

\[
 (\text{name},\ \text{support},\ \text{mass dimension},\ \text{reality},
 \ \text{positivity},\ \text{symmetry},\ \beta,\ \text{matching rule},
 \ \text{NDA normalization}).
\]

This freeze is the first Gate-761 deliverable.  Until it exists, an apparent
open region can be enlarged or destroyed by silently changing the theory.

## 2. Dimensionless physical parameter manifold

### 2.1 Separate overall scale from shape

At the matching scale `mu_* = 1/L`, write the parameter space as

\[
  {\cal P}=\mathbb R_{\log L}\times {\cal P}_{\rm shape}.
\]

Useful shape coordinates include

\[
 r={\ell_w\over L},\qquad wL={\pi\over2r},\qquad
 \widehat g_{w,A}^{,2}={g_{w5,A}^2\over\ell_w},\qquad
 \widehat g_{H,B}^{,2}={g_{H5,B}^2\over L},
\]

the dimensionless junction gauge kinetics `z_a`, and

\[
 \widehat M_{\Psi}=\ell_w M_{\Psi},\qquad
 \widehat M_Q=LM_Q,\qquad \widehat M_L=LM_L,\qquad
 \widehat M_R=LM_R.
\]

Every junction mixing is first converted to its dimensionless Wilson
coefficient using its canonical/NDA power of `L` and then canonically
normalized.  Endpoint `F_{mu5}^2` coefficients, abelian kinetic mixing,
radion data and all retained higher operators belong in the same manifest.

Because option 1 explicitly accepts `L` as a matched input, one dimensionful
observable may calibrate it.  For example, after a viable electroweak vacuum
has been found,

\[
  L={f_Z(x)\over m_Z^{\rm input}},\qquad
  m_i={f_i(x)\over L}

\]

can be used.  Then `m_Z` is an input and only the ratios `m_i/m_Z` are tests.
Keeping `L` as a scanned coordinate and imposing an `m_Z` band is equivalent,
but it must not be advertised as predicting the weak scale.

The same rule applies if one neutrino datum is used to set the overall scale
of `M_R`, or charged-fermion data are used to determine flavour-bridge
entries.  Each such datum is removed from the prediction column.

### 2.2 Quotient field-redefinition redundancy

Raw matrix entries are not physical coordinates.  Before computing ranks or
volumes:

1. whiten every positive kinetic matrix;
2. quotient residual unitary family rotations;
3. use singular values, invariant mixing angles and rephasing-invariant
   phases for the flavour bridge;
4. use eigenvalues and invariant relative orientations for Hermitian bulk
   masses; and
5. keep protected zero strata separate from the nonzero logarithmic charts.

For example, a boundary map `lambda` with kinetic matrices `K_h,K_l` enters
through

\[
 \lambda_c=K_h^{-1/2}\lambda K_l^{-1/2}.
\]

Ranks and sensitivities should be computed from `lambda_c`, not from a basis
dependent unwhitened matrix.  A generic complex symmetric Majorana matrix is
treated by a Takagi factorization; its three nonnegative singular values and
physical relative orientation to the Dirac sector replace six arbitrary
complex entries modulo allowed field rotations.

This quotient is essential.  A numerical Jacobian in redundant matrix-entry
coordinates contains exact null directions and gives a fictitious parameter
volume.

### 2.3 Intrinsic perturbation norm

Openness is topological, but a statement that the region is "large" needs a
metric.  Use the action-induced/NDA-normalized local metric, declared before
the scan:

- a positive scalar coefficient uses `d log c`;
- a coefficient whose zero is symmetry-protected uses its linear
  NDA-normalized coordinate near zero;
- a positive matrix `K` uses
  `||K^{-1/2}(dK)K^{-1/2}||_F`;
- a canonically normalized complex matrix uses its invariant singular-value
  and unitary-geodesic tangents; and
- a compact phase uses geodesic distance on its circle, not an unwrapped
  real interval.

Operator-class weights should follow canonical normalization and a stated
NDA convention.  Since relative NDA conventions are not unique, repeat the
reported radius with every class weight rescaled independently over a modest
declared interval, for example `[1/3,3]`.  A conclusion that disappears under
such an equivalent norm is not robust.

## 3. Observable map and viability set

Let `x` denote the nonredundant dimensionless inputs after any declared
calibrations.  The complete calculation defines

\[
 F:{\cal P}_{\rm shape}\longrightarrow {\cal O},
\]

where `F` includes RG evolution, smooth spectral thresholds, the coupled
Hosotani determinant, canonical normalization, pole masses and mixings.
The target is not a vector of central values.  It is an open acceptance set
`U` made from preregistered finite corridors and theoretical inequalities.

For a two-sided corridor `a_j<O_j<b_j`, define

\[
 y_j={2O_j-a_j-b_j\over b_j-a_j},\qquad
 m_j=1-|y_j|.
\]

For one-sided limits and positivity conditions choose an analogous signed,
dimensionless margin.  Numerical and theory errors are enclosed in the
prediction before the margin is evaluated.  A cell passes only when its
entire enclosure, not merely its midpoint, lies inside every corridor.

The viable set is

\[
 {cal V}=F^{-1}(U)\cap {\cal P}_{\rm control}.
\]

`P_control` includes positive kinetic matrices, a self-adjoint domain, the
required zero-mode count, no unwanted light exotic, a stable
`SU(2)_L x U(1)_Y -> U(1)_em` Wilson minimum, a positive physical Higgs
Hessian, adequate separation from the five-dimensional cutoff, and all
existing firewall/triality conditions.

Since `F` is continuous within a controlled spectral chamber, any point with
strict positive margins lies in an open set.  That elementary observation is
not enough: the inradius could be far below numerical error or the expected
effect of the first omitted operator.

## 4. Rank and input-versus-prediction test

### 4.1 Whitened Jacobian

At a viable point compute the tangent map in the intrinsic parameter metric
and in standardized observable coordinates,

\[
 J^a{}_i={\partial y^a\over\partial x^i}.
\]

Use automatic differentiation, complex-step derivatives, or convergence-
tested symmetric differences.  State the singular-value tolerance relative
to numerical and truncation error.  The SVD answers:

- how many observable combinations change independently (`rank J`);
- which input combinations are locally invisible (`dim ker J`);
- whether a constraint is reached only along an extremely stiff direction;
  and
- whether the claimed feasible component changes rank near the point.

Rank is invariant under smooth invertible reparameterizations.  Individual
singular values become meaningful only after the parameter and observable
metrics above have been fixed.

A large null space is not fine tuning, but it is lack of predictivity.  A
model with enough free bridge entries to reproduce every Yukawa may possess a
large viable region while explaining none of flavour.

### 4.2 Matched-input Schur complement

Let `q` be inputs explicitly determined from calibration observables `C`, and
let `u` be the remaining variables.  If `C_q` is nonsingular, the implicit
function theorem gives the response of genuine test observables `P` along
the calibrated surface:

\[
 {dP\over du}\bigg|_{C}
 =P_u-P_q(C_q)^{-1}C_u.
\]

This Schur-complement Jacobian, rather than the raw Jacobian, is the correct
rank and sensitivity matrix after matching `L`, `M_R`, or bridge parameters.
The condition number of `C_q` must also be reported.  An almost singular
calibration means the matched coefficient has to move enormously under a
small change in the datum or another input, which is itself a fragility.

The final table must give

\[
 (N_{\rm physical\ inputs},\ N_{\rm calibration\ data},\
 N_{\rm independent\ tests},\ \operatorname{rank}J_{\rm test}).
\]

No calibration datum may appear again in a prediction count.

## 5. A prior-free robustness certificate

### 5.1 Linear diagnostic

For a margin `m_j` and the dual norm induced by the parameter metric, define

\[
 r_j^{\rm lin}={m_j(x_0)\over\|dm_j(x_0)\|_*},\qquad
 r_{\rm lin}=\min_j r_j^{\rm lin}.
\]

This estimates the smallest adversarial perturbation capable of reaching a
constraint wall.  It is better than a coordinate-wise
Barbieri--Giudice maximum because it handles correlated directions and finite
experimental bands.  It remains a diagnostic, not a proof.

### 5.2 Validated nonlinear ball

The primary certificate is

\[
 r_{\rm cert}=\sup\{r:B_r(x_0)\subseteq{\cal V}\},
\]

with a rigorous lower bound obtained by interval arithmetic, Taylor models
or another validated enclosure.  If `L_j` bounds the gradient and `H_j`
bounds the Hessian throughout a trial ball, the sufficient condition

\[
 m_j(x_0)-L_jr-\frac12H_jr^2-\epsilon_j^{\rm num}>0
\]

for every `j` gives one reproducible lower bound.  Direct interval evaluation
of the spectral determinant and observables is preferable where feasible.

Report the entire worst-case profile

\[
 R(r)=\inf_{x\in B_r(x_0)}\min_j m_j(x),
\]

rather than choosing a single flattering definition of "ten-percent
natural."  Useful reference marks are the perturbation induced by the first
omitted EFT order, one-percent coefficient changes, ten-percent changes and
factor-two changes.  These marks are descriptions, not probabilities.

The minimum acceptable physical result is not merely `r_cert>0`.  The ball
must remain viable after numerical error, regulator/scheme checks and the
predeclared nuisance variation for omitted operators.  If its radius is
smaller than those uncertainties, the leading truncation cannot resolve the
claim.

### 5.3 Component breadth

One ball can miss a long thin structure.  Trace the connected viable
component with validated continuation and report:

- its certified inradius;
- geodesic spans along the principal tangent directions;
- changes of Jacobian rank;
- the number of disconnected components found; and
- the constraint that ends each continuation direction.

An extremely thin tube is open but fragile.  A broad component has both a
non-negligible inradius and finite reach in several independent physical
directions.

## 6. Threshold and critical-surface audit

Step-function beta functions are not adequate for this test.  The Gate-760
spectral functions should provide smooth threshold dependence.  Apparent
jumps caused only by relabelling two crossing eigenvalues must be removed by
using invariant spectral quantities.

Track at least these walls:

1. the smallest long-edge fermion pole approaching zero, including the
   large signed bulk-mass quasi-zero mechanism identified by Gate 759;
2. a kinetic or boundary Schur-complement eigenvalue approaching zero;
3. a Wilson-angle Hessian eigenvalue approaching zero or a competing minimum
   becoming degenerate;
4. an extra vector or scalar zero mode changing the residual gauge group;
5. a regulator-mass sign crossing that changes an eta/Chern--Simons branch;
6. a pole approaching the cutoff or the KK/cutoff separation becoming too
   small; and
7. the firewall control boundary in `wL` and the short-edge response.

For every viable centre report the intrinsic distance to each wall.  The
effective robustness radius is bounded by

\[
 r_{\rm safe}\leq
 \min(r_{\rm cert},d_{\rm gap},d_K,d_{\rm Hessian},d_{\eta},d_{\rm EFT}).
\]

A point that works because a quasi-zero mediator, a kinetic singularity or a
Hosotani bifurcation has been approached is a critical construction, not a
generic open regime.  A benign level degeneracy may lie inside a certified
ball only if the exact determinant is evaluated uniformly through it.

RG flow should start from one declared matching surface and evolve every
independent coefficient.  Within a nonsingular regime, a change of RG scheme
is a smooth reparameterization and cannot change whether `V` is open.  It can
change a finite-truncation radius; that variation belongs in the theory error.

## 7. Cancellation and symmetry naturalness

Numerical sensitivity alone can misclassify symmetry-protected hierarchies.
Each small observable therefore receives a provenance label.

### 7.1 Protected small parameters

- A small Dirac singular value is technically natural if setting that
  singular direction to zero restores a chiral symmetry of the complete
  boundary action.
- A small Majorana singular value is technically natural only if its zero
  restores an exact lepton-number symmetry respected by all other declared
  domain data.
- Exact `Delta B=1,2` zeros remain structural only if the full regulated
  compensated-triality theorem survives; they are not assigned a tuning
  cost.
- The Higgs/high-scale hierarchy is structural only to the extent that the
  positive-power-`w` zero theorem remains uniform over the entire certified
  ball.

Small outputs produced by small protected input singular values are matched
hierarchies, not accidental cancellations.  They are also not predictions.

### 7.2 Accidental cancellations

Where an observable has a regulator- and scheme-independent decomposition
into physical sectors, compute

\[
 C_O={\sum_s|O_s|\over|\sum_sO_s|}.
\]

Large `C_O` flags cancellation.  Use this only for a meaningful fixed
decomposition--for example, complete gauge-plus-ghost and fermion
contributions to the finite subtracted Hosotani Fourier coefficients--not
for arbitrary counterterm pieces.

For the electroweak vacuum, separately report:

- the gauge and each fermion-family contribution to the leading physical
  Wilson harmonics;
- the perturbation needed to remove electroweak breaking;
- the perturbation needed to move the vacuum to a competing phase; and
- the sensitivity of `m_H/m_KK` and `v/m_KK`, after the single overall-scale
  calibration.

A small Wilson angle obtained only from cancellation between independently
matched coefficients is tuned even if a tiny viable ball technically exists.

### 7.3 Flavour factorization

Gate 759 gives, schematically,

\[
 Y_u=\lambda_qF_Q\lambda_u^\dagger,\qquad
 Y_d=\lambda_qF_Q\lambda_d^\dagger,
\]

and analogous lepton matrices.  To distinguish stable hierarchy from
cancellation:

- perturb the invariant singular values and relative unitary orientations,
  not arbitrary raw entries;
- compare output singular values with the products of input singular-value
  bounds;
- test whether small masses disappear through symmetry-restoring small
  singular values or through cancellation of order-one terms; and
- evaluate flavour-changing and nonunitarity observables throughout the same
  certified ball.

The existence of six adjustable complex bridge matrices makes a successful
fit plausible, but by itself says nothing about derivation or naturalness.

## 8. Search strategy without a best fit

The numerical workflow should be:

1. **Preregister.** Freeze the parameter/observable manifests, calibration
   ledger, control cuts, uncertainty model, metrics, derivative tolerances
   and stopping rules.
2. **Build the evaluator.** Solve the coupled spectral determinants, compute
   the finite subtracted Wilson potential and Hessian, run all independent
   coefficients, and extract pole observables.  Unit-test decoupling,
   degeneracy and basis invariance.
3. **Remove calibrations analytically where possible.** Fix one overall scale
   with `L`, and use the implicit calibration map for explicitly matched
   flavour/Majorana data.  Record its condition number.
4. **Discover candidates.** Use deterministic low-discrepancy points and
   adaptive subdivision in nested NDA-normalized geodesic shells.  A
   maximin-margin solver may locate candidate interiors, but it is not a
   likelihood fit and its centre is not a parameter estimate.
5. **Certify cells.** Replace floating-point candidates by interval/Taylor
   enclosures.  Reject cells intersecting uncontrolled threshold or cutoff
   walls unless the evaluation is valid uniformly across them.
6. **Map components.** Continue every certified component, compute the rank,
   inradius, span, threshold distances, cancellation diagnostics and
   robustness profile.
7. **Stress the conventions.** Repeat under allowed scheme changes,
   truncation nuisance ranges and operator-class metric weights.

No aggregate `chi^2` minimum is needed.  If conventional likelihoods are
later shown for comparison, they are secondary and cannot replace the
set-membership certificate.

### Nested-domain stopping rule

For positive nonzero coefficients use logarithmic NDA coordinates and search
nested shells `||x||<=R`.  For protected zeros use their linear strata.  Plot
all results as functions of `R`; do not quote a single scan fraction.

A positive result is local and needs no outer range: one certified ball is
enough to prove a nonempty open viable set.  A negative result is different.
"No point found" is not a no-go on a noncompact parameter space.  Absence may
be claimed only after either:

- an analytic obstruction; or
- an exhaustive validated cover of a compact, physically justified control
  domain, with the domain stated in the verdict.

This asymmetry is unavoidable and prevents scan limits from masquerading as
physics.

## 9. Why volume fractions are secondary

Absolute and fractional parameter volumes depend on coordinates, a measure
and outer limits.  Therefore statements such as "one point in a million
works" are prohibited as primary naturalness claims.

If volume diagnostics are useful, report all of the following:

- the invariant local volume induced by the declared action metric;
- the viable fraction as a function of nested shell radius, not at one
  selected endpoint;
- at least log-uniform/NDA-shell and an explicitly different smooth measure;
- Haar measure for compact unitary orientations and phases; and
- the stability of the qualitative conclusion under the operator-class
  weight stress test.

Sampling is allowed to discover cells and estimate their global prevalence.
Only validated containment certifies openness.

## 10. Minimum physical outputs for the frozen EFT

The first full feasibility map must include, at minimum:

1. the electroweak-breaking Wilson minimum, residual gauge group and full
   physical Hessian;
2. `m_H/m_Z`, `m_W/m_Z`, `v/m_KK`, the first vector and fermion KK gaps, and
   the cutoff separation after one declared scale calibration;
3. gauge-coupling matching and all independent boundary kinetic terms;
4. charged-fermion singular values and CKM invariants, with an explicit
   calibration/prediction ledger;
5. the neutrino spectrum, PMNS invariants and lepton-number observables, again
   distinguishing entries used to match `M_R` from tests;
6. electroweak precision, gauge-coupling and fermion-vertex deviations;
7. flavour-changing and nonunitarity constraints generated by the mediator
   towers;
8. absence of ghosts, tachyons, unintended light exotics and domain
   singularities; and
9. preservation of the high-scale Higgs firewall and compensated triality
   across the whole certified component.

Direct experimental numbers and allowed intervals must be timestamped in a
separate phenomenology manifest.  They should not be hard-coded into the
spectral solver.

## 11. Preregistered interpretation

Use four outcomes rather than a best-fit score.

| result | required evidence | interpretation |
|---|---|---|
| `FEASIBLE-ROBUST` | at least one validated component with positive margins, `r_safe` resolved above truncation/numerical uncertainty, stable under scheme/operator stress, and no unprotected cancellation or threshold criticality | the external EFT is a worthwhile target for a successor derivation |
| `FEASIBLE-FRAGILE` | viable points or an open set exist, but the certified width is below EFT uncertainty, requires large unprotected cancellation, or lies against a critical wall | do not invent successor geometry to reproduce the corner |
| `NO-REGION-IN-DOMAIN` | exhaustive validated exclusion of a preregistered compact control domain or an analytic obstruction | the frozen EFT fails in the stated domain |
| `NOT-EVALUABLE` | the coefficient manifest, full determinant, RG system, error control or finite truncation is missing | no naturalness conclusion is licensed |

`FEASIBLE-ROBUST` does not mean the metric bundle predicted the Standard
Model.  If `L`, all flavour data and the Majorana matrix were calibrated, it
means only that a healthy external EFT exists and is not balanced on a
knife-edge.  Its value to the programme would be to provide a stable target
for a successor geometry.

The successor search should proceed only if the robust component can be
summarized by a small number of invariant structural features--for example a
particular Real boundary class, a restricted Majorana rank/orientation and a
stable dimensionless scale ratio.  A geometry engineered to reproduce a
long list of unrelated fitted matrix entries would merely encode the fit.

## 12. Present status

No Gate-758--760 phenomenology point, Jacobian, viable ball or volume has
been computed in this audit.  The exact coupled spectral evaluator and a
finite power-counting manifest do not yet exist, so the honest current
classification of the feasibility map is

\[
  \boxed{\text{NOT-EVALUABLE pending the frozen finite EFT manifest and
  coupled spectral/RG evaluator}.}
\]

The companion script is only a method self-test.  It verifies on a synthetic
smooth map that Jacobian rank is preserved under an invertible coordinate
change, computes standardized constraint margins and a linear adversarial
radius, and demonstrates why sampling fractions are not the certificate.  It
does not evaluate or pass the metric-bundle EFT.

