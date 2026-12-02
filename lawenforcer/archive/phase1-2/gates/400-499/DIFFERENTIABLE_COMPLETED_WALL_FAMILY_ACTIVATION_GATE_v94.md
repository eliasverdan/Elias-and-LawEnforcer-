# Differentiable completed-wall family / activation gate (v94)

**Registration fixed on 2026-08-04 before the first Script-465 certificate
run.** This gate follows the full-Majorana functional census of Gate 464. It
does not fit oscillation data and it does not reinterpret a scan over cap
position as a vacuum-modulus family.

**Planned certificate:**
scripts/465_differentiable_completed_wall_family_activation.py

## 1. Question

Does the committed record now define a physical \(C^2\) completed-wall family,
its phase-sensitive renormalized effective action, and the constrained
Hessian well enough to prove or disprove an isolated nonzero vacuum?

The required map, with auxiliary regulator/domain choices \(r\) displayed
separately, is

\[
 (x;r)=(q,u;r)\longmapsto
 \bigl(g,A_a,\psi_a,H,\Delta;\,
 m_{12}^2,A,P,d_1,d_2,b_1,b_2;\,
 c,\mu_i,\lambda_{ij},\kappa_r,\mathcal S_{{\rm cap},i}\bigr).
\]

Here \(q\) contains the genuine K3 period and those Kahler/ALE deformation
coordinates independently shown to be dynamical, while \(u\) contains any
independent profile or amplitude coordinates not solved as functions of
\(q\). Product collars, truncation, pregluing scales and a chosen FI ray are
auxiliary \(r\)-coordinates unless a separate action or deformation theorem
promotes them to, or removes them from, the physical configuration space.
They are refined away and are not counted as physical flat directions. The
physical chart is real and must contain every physical direction. A family
rephasing that changes no invariant is gauge; a direction that changes a
normalized overlap or one of the three rephasing-invariant Majorana phases is
physical.

The target conclusion is local isolation on the completed wall. It is not
global uniqueness on the full K3 moduli space.

## 2. Facts not to be conflated

The existing record contains a useful cutoff-preglued Kronheimer--McKay
regulator family \(B_t\), with generalized norm-resolvent and Riesz-projector
convergence along a fixed generic FI ray. That construction controls a
singular limit. It does not by itself provide:

1. an action-selected nonzero FI direction or its first derivative;
2. a common \(C^2\) trivialization over a neighbourhood in all physical
   moduli;
3. normalized spatial zero modes and profile derivatives;
4. derivatives of the seven complex overlaps;
5. the matched activation/coefficient two-jet; or
6. a fixed-branch determinant and counterterm two-jet.

Likewise, the cap computations of scripts 448--451 integrate over a spatial
cap coordinate at one cached quiver representative. That coordinate is not a
vacuum modulus. Their aggregate \(0.51\pm0.03\) magnitude and channel support
therefore remain valid without constituting \(DZ\) or \(D^2Z\).

The internal modes and normalized Spin(10) Clebsch tensor from Gate 460 are
also retained. They determine the internal vertex factor, not the missing
spatial wall modes.

The phrase "cap source" in Gates 447/458 means forced non-flat flux, channel
support and an aggregate overlap proxy. It must not be identified with a
nonzero dynamical linear spurion
\(\mathcal S_{{\rm cap},i}Z_i\). The latter still needs a coefficient, phase,
normalization, matching provenance and two-jet. Fixed-link torsion/eta
characters likewise provide topology weights and a qualitative fingerprint,
not a local complex Majorana coefficient or a moduli Hessian.

## 3. Branch discipline for activation

Three conditional constructions are present and must be kept distinct.

### T -- transferred trace branch

\[
 V_T(M)=\frac{F_0}{2\pi^2}
 \left[\mu\,\operatorname{tr}(M^\dagger M)
 +\frac12\operatorname{tr}(M^\dagger M)^2\right].
\]

It has the exact phase pattern

\[
4\operatorname{Re}(J_1+J_2+J_3)
+8\operatorname{Re}(J_4+J_5+J_6),
\]

but with the committed positive quadratic sign it has the unique
source-free minimum \(M=0\), and it has not been matched to the selected
commutative \(Y^{14}\) EFT.

### E -- Hom-line / Wilsonian branch

A conditional one-dimensional instability can occur only above its declared
critical coupling. Strict matching supplies \(G_4^{\rm bare}=0\) and
\(y_R^{\rm bare}=0\), so that route is not activated in the minimal matched
branch. Even when switched on as an unmatched coupling, it populates one
charged bridge channel rather than the full six-entry, three-phase block.

### P -- parent-deformation branch

The conditional parent functional with coefficients \(a,c\) can select a
rank-one nonzero orbit in its stated coefficient region. The coefficients
are unmatched Wilson data and no physical \(x\)-dependent two-jet is given.

The certificate may prove a negative for the strict minimal branch while
leaving the enlarged unmatched envelope underdetermined. It may not add
T, E and P into one action without an explicit matching theorem.

## 4. Required physical package

The normative file contract is
DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md. Its eight-file package is:

1. family_manifest.json;
2. geometry_connection_family.npz;
3. mode_profile_family.npz;
4. operator_domain_family.npz;
5. overlap_activation_family.npz;
6. matching_counterterms.json;
7. determinant_eta_family.npz; and
8. quotient_constraints.npz.

One package ID, at least two refinements, one common field/domain
trivialization, an activation route chosen before the result, and explicit
error bounds are mandatory. Physical \(x\)-derivatives and auxiliary
\(r\)-refinement must be labeled separately. A one-point overlap vector, an
internal finite basis, or an unconstrained finite-difference Hessian is not a
substitute.

## 5. Exact pullback and quotient test

Write the real overlap vector as

\[
 Z_{\mathbb R}=(\operatorname{Re}Z_1,\operatorname{Im}Z_1,\ldots,
 \operatorname{Re}Z_7,\operatorname{Im}Z_7).
\]

For any itemized contribution \(V(x,Z(x))\),

\[
\begin{aligned}
 D_xV &= V_x+(DZ)^TV_Z,\\
 D_x^2V
 &=V_{xx}+V_{xZ}DZ+(DZ)^TV_{Zx}
 +(DZ)^TV_{ZZ}DZ+\sum_iV_{Z_i}D^2Z_i .
\end{aligned}
\]

Thus the Gauss--Newton block alone is not the completed-wall Hessian. Script
465 must validate the full formula on an analytic synthetic two-jet and
against independent finite differences. It must also exhibit a synthetic
witness for which dropping the explicit-\(x\), mixed, or curvature-of-\(Z\)
terms changes the answer.

Let \(C(x)=0\) be the physical constraints, \(g_x>0\) the tangent metric,
\(G\) the genuine continuous gauge/diffeomorphism generators, and \(\ell\)
the Lagrange multipliers. The physical tangent basis obeys

\[
 DC\,U=0,\qquad G^Tg_xU=0,\qquad U^Tg_xU=I.
\]

The tested Hessian is

\[
 H_{\rm phys}
 =U^T\nabla^2\!\left(\Gamma_R+\ell\!\cdot C\right)U,
 \qquad \Gamma_R=\operatorname{Re}\Gamma_{\rm eff}.
\]

Script 465 must validate this quotient construction on positive, negative,
and null synthetic fixtures. A positive numerical eigenvalue counts only
when its lower enclosure remains positive after the declared discretization,
projector, matching and finite-counterterm errors.

The eta/Pfaffian phase is not inserted into a positivity test. It is audited
separately for gap, branch continuity, crossings and spectral flow.

Conditionally, if a common-domain \(C^2\) operator family and a contour
enclosing a uniformly gapped eigenspace are supplied, Kato/Riesz
differentiation gives

\[
 P_i=\frac{1}{2\pi i}\oint R\,\mathcal O_i\,R\,dz,
\]

with \(P_{ij}\) obtained from the \(\mathcal O_{ij}\) insertion and the two
ordered three-resolvent products. On a declared renormalized trace scheme the
corresponding formal determinant jets are

\[
\partial_i\log\det{}'\mathcal O
 =\operatorname{FPTr}(\mathcal O^{-1}\mathcal O_i),
\]

\[
\partial_i\partial_j\log\det{}'\mathcal O
 =\operatorname{FPTr}\!\left(
 \mathcal O^{-1}\mathcal O_{ij}
 -\mathcal O^{-1}\mathcal O_i\mathcal O^{-1}\mathcal O_j\right),
\]

with zero-mode projection, domain transport and finite matching included.
These are conditional construction formulae, not values: the present
norm-resolvent limit and determinant continuity statements do not imply their
parameter derivatives.

## 6. Certificate tiers

### S -- source and scope audit

1. Confirm that the existing \(B_t\) construction is a regulator family with
   convergence data.
2. Confirm that the selected-vacuum record supplies no canonical nonzero FI
   tangent at the collapsed endpoint.
3. Confirm that cap coordinates in scripts 448--451 are spatial integration
   variables at one representative, not \(x\)-coordinates.
4. Confirm that Gate 460 closes only the internal Clebsch factor and Gate 462
   proves the spatial package nonidentifiable from current invariants.
5. Keep branches T, E and P separated.
6. Distinguish forced cap-flux support from a matched nonzero linear
   activation spurion, and fixed-link eta/torsion from determinant two-jets.

### P -- package and provenance audit

Audit all eight required files, their package/refinement IDs, activation
route, scheme, scale, determinant branch, hashes and empirical-target
exclusion. Absence is a scientific result, not a software failure.

### J -- two-jet chain-rule engine

On a deterministic analytic synthetic fixture:

1. compare exact composite value, gradient and Hessian with the registered
   formula;
2. compare them with central finite differences over decreasing steps;
3. verify Hessian symmetry and convergence; and
4. demonstrate that an incomplete Gauss--Newton-only pullback can change the
   Hessian and its stability classification.

### Q -- constrained physical quotient

1. construct a metric-orthonormal basis of
   \(\ker DC\cap\operatorname{span}(G)^{\perp_{g_x}}\);
2. verify all residuals and the expected dimension;
3. classify stable, unstable and null fixtures correctly; and
4. impose an error-separated eigenvalue criterion.

### N -- identifiability witnesses

Construct analytic synthetic functionals sharing the available one-point
data but having opposite physical curvatures, and a tilt witness changing
stationarity. This proves that a single representative cannot decide local
selection. These fixtures are software/proof witnesses only and are not K3
discretizations.

### A -- physical activation and isolation

If and only if the package passes, audit the frozen activation route,
recompose every contribution to \(\Gamma_R\), enclose a constrained stationary
root, project the Lagrangian Hessian, apply the total error bound, and test
scheme stability. Otherwise stop at the definability verdict.

## 7. Predeclared exits

1. **Exit 1 -- validated isolated nonzero vacuum.** A nonzero constrained root
   and strictly positive physical Hessian are enclosed on a gapped branch,
   stable under the declared matching uncertainty.
2. **Exit 2 -- validated partial selection.** A proper physical subspace
   (for example all three phases) is isolated, with named remaining flat
   directions.
3. **Exit 3 -- defined-branch negative.** A complete branch is supplied and a
   negative/null physical mode or absence of a nonzero root is certified.
4. **Exit 4 -- functional underdetermined / unvalidated.** Required family,
   matching, determinant or error data are absent. Isolated selection and a
   programme-wide no-go are both forbidden.
5. **Exit 5 -- scheme- or branch-dependent selection.** Allowed finite
   matching changes the root or its stability.
6. **Exit 6 -- nonsmooth crossing.** A vanishing gap, projector-rank change or
   eta/Pfaffian branch crossing invalidates the \(C^2\) Hessian test.

The gate may additionally record the strict-minimal activation negative when
the existing matched branches all stabilize or leave the zero configuration.
That restricted statement does not upgrade Exit 4 to a global no-go.

No measured neutrino mass, mixing angle, mass ordering, CP phase or Higgs
target enters the certificate.

---

## 8. Certified result (Script 465: 96/96)

**Primary verdict: Exit 4 -- the physical completed-wall functional remains
underdetermined.** The new validator and its mathematical pullback/quotient
machinery are complete, but the physical \(C^2\) family package is
\(0/8\) present. Consequently the missing physical derivatives are
**undefined, not zero**. Neither an isolated completed-wall vacuum nor a
programme-wide nonexistence theorem follows.

### What the gate closes positively

1. The physical-family input contract is now explicit. It separates the
   physical chart \(x=(q,u)\) from auxiliary collapse, collar, truncation and
   pregluing variables \(r\), requires one common domain/trivialization and
   package ID, and requires two-refinement errors.
2. The complete composite two-jet formula was validated against an analytic
   fixture and independent central finite differences. The fine-grid Hessian
   discrepancy was \(7.39\times10^{-9}\); a deliberately incomplete
   Gauss--Newton-style pullback differed spectrally by \(2.55\) and can reverse
   a stability classification.
3. The metric-aware constrained quotient was constructed and validated:
   \(DC\,U=0\), \(G^Tg_xU=0\), \(U^Tg_xU=I\). Positive, negative and null
   physical-Hessian fixtures were distinguished with an explicit error
   margin.
4. Exact same-base-data witnesses show that one-point values and gradients
   admit opposite unrecorded curvatures, while equal base values admit
   opposite missing tilts. This certifies jet non-identifiability rather than
   merely noting that a file is absent.
5. Synthetic fixtures are segregated from family_data/ and make no numerical
   K3/ALE claim.

### Restricted activation negative

The audited strict-minimal routes do not activate the desired nonzero block:

- the transferred positive source-free trace functional has its minimum at
  \(M=0\);
- strict Hom-line matching gives
  \(G_4^{\rm bare}=y_R^{\rm bare}=0\); and
- the natural direct Hom-line determinant stabilizes the zero
  configuration.

This is a genuine negative for those separated branches. It is not a global
no-go: the conditional parent/Wilsonian families can select nonzero vacua
after unmatched coefficients are supplied. They may not be combined with the
transferred trace functional without a matching theorem.

### Why the existing family theorem does not decide selection

The cutoff-preglued Kronheimer--McKay family remains a valid regulator theorem
for norm-resolvent/Riesz convergence along a chosen ray, away from secondary
walls. Its collapse variable is auxiliary \(r\), not the physical chart
\(x\). The monolith's uniform analytic atlas and determinant
continuity/lower-semicontinuity results do not supply first or second
parameter derivatives. The selected-vacuum record supplies no canonical
nonzero FI tangent at the collapsed endpoint.

Similarly, the cap integration coordinate in scripts 448--451 is spatial,
not a vacuum modulus. Forced cap flux establishes channel support and the
real aggregate proxy \(0.51\pm0.03\); it does not establish a nonzero matched
linear spurion \(\mathcal S_{{\rm cap},i}\), five complex coefficients, or
their two-jets. Fixed-link torsion/eta data do not supply the missing
determinant Hessian.

### Remaining decisive object

A positive rerun requires one common-ID, two-refinement family_data/ package
containing the selected metric/connection family, common-domain operator and
projector family, normalized spatial modes and profiles, seven complex
overlap two-jets, a branch-separated activation/matching two-jet, determinant
modulus plus eta/Pfaffian ledger, and the constrained quotient/error
certificate. Until that object exists, another phase scan or single-point
operator package cannot advance the isolation question.
