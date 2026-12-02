# Full-Majorana K3/ALE vacuum-functional gate (v94)

**Registration written before the script-464 certificate run.**  This is the
clean replacement for Gate 463 after its declared source-completeness exit.

**Planned certificate:**
`scripts/464_full_majorana_k3_ale_vacuum_functional.py`

## 1. Question and physical configuration space

Does the present record define a phase-sensitive effective functional strongly
enough to select an isolated nonzero completed-wall vacuum, rather than merely
allowing phase-sensitive invariants?

Let

\[
 q\in\mathcal Q=\Omega_S^\circ/\Gamma_S,
 \qquad \dim_{\mathbb C}\Omega_S=10,
\]

and retain only genuine gauge, diffeomorphism and family-rephasing directions
in the quotient.  A direction that changes a normalized overlap or a
rephasing-invariant phase is physical and may not be discarded as an
``expected hyperkahler equivalence.''

The full symmetric Majorana overlap matrix is

\[
 M(q)=\begin{pmatrix}
 A(q)&b_1(q)&b_2(q)\\
 b_1(q)&d_1(q)&P(q)\\
 b_2(q)&P(q)&d_2(q)
 \end{pmatrix},
\]

where \(A=M_{00}\) and \(P=M_{12}\) are the committed invariant entries and
\((d_1,d_2,b_1,b_2)\) are the four cap-charged repair entries.  The scalar
mixing overlap \(m_{12}^2(q)\) is retained separately.

Here \(A,P,d_i,b_i\) denote the physical mass-dimension-one entries.  The
dimensionless ratios used by the solar propagation engine arise only after an
overall Majorana normalization has been divided out; they are not the fields
used for the dimension-at-most-four operator count.

## 2. Functional class to be adjudicated

The complete \(U(1)^3\)-rephasing-invariant candidate polynomial through
dimension four has the normal form

\[
 V_M^{(\le4)}(q,Z)
 =c(q)+\sum_i\mu_i(q)|Z_i|^2
  +\sum_{i\le j}\lambda_{ij}(q)|Z_i|^2|Z_j|^2
  +2\operatorname{Re}\sum_{r=1}^{6}\kappa_r(q)J_r,
\]

with \(Z=(A,P,d_1,d_2,b_1,b_2)\) and

\[
\begin{aligned}
J_1&=A d_1\bar b_1^2,&
J_2&=A d_2\bar b_2^2,&
J_3&=d_1d_2\bar P^2,\\
J_4&=AP\bar b_1\bar b_2,&
J_5&=d_2b_1\bar P\bar b_2,&
J_6&=d_1b_2\bar P\bar b_1.
\end{aligned}
\]

This is a \(U(1)^3\) symmetry normal form, not a declaration that Gate 453
established six independent localized counterterms.  Pati--Salam/deck
covariance, reality/Galois conditions, locality, a stronger parent trace or a
Ward identity may restrict or forbid candidate coefficients; the certificate
must state which pattern is actually derived and matched.

One possible explicit activation term is an oppositely charged complex source
spurion,

\[
 V_{\rm src}(q,Z)
 =-2\operatorname{Re}\sum_i\mathcal S_{{\rm cap},i}(q)Z_i.
\]

Here \(\mathcal S_{{\rm cap},i}\) transforms oppositely to \(Z_i\), so the
bilinear is invariant.  This source is **not necessary**: a derived negative
quadratic, cross-quartic instability, Coleman--Weinberg branch or constraint
could also activate a nonzero block.  The missing object is the complete
differentiable activation/coefficient map

\[
 q\longmapsto
 \bigl(c,\mu_i,\lambda_{ij},\kappa_r,\mathcal S_{{\rm cap},i}\bigr),
\]

with its provenance and derivatives.  Establishing that cap flux opens the
channels or fixes an aggregate norm does not supply this map.

For the doublet sector, write \(x=h_a^\dagger h_\nu\).  Its phase-sensitive
local terms have the form

\[
 -2\operatorname{Re}(m_{12}^2x)
 +2\operatorname{Re}\!\left[
   \tfrac12\lambda_5x^2
   +\lambda_6|h_a|^2x
   +\lambda_7|h_\nu|^2x
 \right],
\]

as candidate charged structures, subject to the committed spurion/suppression
rules.  Their \(U(1)\)-allowed form is not a derivation or commitment of their
complex matching coefficients.

The completed-wall pullback to be tested is therefore

\[
\boxed{
\begin{aligned}
 \Gamma_{\rm eff}(q)= {}& C_{\rm top}
 +V_M^{(\le4)}(q,Z(q))+V_{\rm src}(q,Z(q))+V_H^{(\le4)}(q)
 +\Gamma_{\rm prof,kin}(q)\\
 &+\frac12\log\det{}'\mathcal O_B(q)
 -\frac12\log\det{}'\mathcal O_F(q)
 +\frac{i\pi}{2}\eta(q)
 +\Gamma_{\rm ct,fin}(q).
\end{aligned}}
\]

The test distinguishes a displayed formal term from a defined differentiable
functional: coefficients, domains, determinant branches, profiles and first
and second moduli derivatives must all be supplied before a Hessian claim.
Because \(\Gamma_{\rm eff}\) contains an eta/Pfaffian phase, write

\[
 \Gamma_R=\operatorname{Re}\Gamma_{\rm eff},
 \qquad \Theta=\operatorname{Im}\Gamma_{\rm eff}.
\]

Stationarity and positive-Hessian tests apply to \(\Gamma_R\) on a fixed
determinant branch/thimble.  \(\Theta\), including eta jumps at spectral
crossings, is a separate branch/phase-consistency condition; no positivity
ordering is imposed on a complex Hessian.

## 3. Preregistered certificate tiers

### I -- full invariant ring

1. Recompute the rank of the six-entry family-charge matrix.
2. Enumerate every invariant monomial through total degree four.
3. Verify that there are exactly six primitive phase cycles up to conjugation.
4. Express the charged phase
   \(\Phi=\arg(d_2b_1^2/(d_1b_2^2))\) as
   \(\arg J_2-\arg J_1\).

### T -- explicit spectral candidate

1. Expand \(\operatorname{tr}(M^\dagger M)^2\) exactly.
2. Verify its six phase terms and fixed coefficient ratio.
3. Audit whether this transferred finite spectral potential is the same action
   as the commutative \(Y^{14}\) spectral action of the main branch.
4. Minimize the source-free transferred potential and test whether it activates
   a nonzero Majorana block.

### B -- pure background block

On a **deliberately strengthened conditional slice**, impose fixed volume,
compact Ricci-flatness, full-E8-compatible complex period data, and require
each selected root-line harmonic curvature to remain primitive/ASD (its class
orthogonal to the full positive three-plane), and take Gate 456's shrinking-cap
regulator limit.  Audit the Chern--Weil identities,
K3 complex-period dimension, fixed-link eta/torsion data and resolved-E6
constant.  The record itself says full-E8 holomorphic compatibility is extra,
not already forced by the vacuum statement.  Therefore the only rank-zero
claim permitted here is a conditional lemma for this explicit bulk/topological
complex-period slice.  It is not a Hessian theorem for the full hyperkahler
metric/ALE-resolution moduli or for collar, profile and determinant terms.

### F -- functional definability and pullback

Audit the existence of:

1. a differentiable numerical family
   \(q\mapsto(g,A_a,\psi_a,H,\Delta)\);
2. the complex maps
   \(q\mapsto(m_{12}^2,A,P,d_1,d_2,b_1,b_2)\);
3. their first and second derivatives;
4. bosonic/fermionic operator matrices, domains and determinant prescription;
5. the full \(q\)-dependent activation/coefficient map and finite
   quadratic/quartic matching conditions.

For real coordinates on the chosen determinant branch, the exact chain rule is

\[
\begin{aligned}
 D_q^2[V(q,Z(q))]={}&V_{qq}+V_{qZ}DZ+(DZ)^TV_{Zq}\\
 &+(DZ)^TV_{ZZ}(DZ)+\sum_iV_{Z_i}D^2Z_i.
\end{aligned}
\]

Thus neither a rank bound on the Gauss--Newton term
\((DZ)^TV_{ZZ}(DZ)\) nor a single-point 5/5 operator package would determine
the full Hessian.  A differentiable family and explicit coefficient
derivatives are required.

### H -- physical isolated-selection criterion

For constraints \(C(q)=0\), Lagrange multipliers \(\ell\), and a basis \(U\)
of the constraint tangent orthogonal only to genuine gauge generators, require

\[
 \nabla\Gamma_R+DC^T\ell=0,
 \qquad
 H_{\rm phys}
 =U^T\nabla^2(\Gamma_R+\ell\!\cdot C)U>0,
\]

A local positive Hessian is not a global uniqueness theorem; inequivalent
stationary points and CP-conjugate branches must also be audited, while
\(\Theta\) must be consistent on the selected determinant branch.

## 4. Predeclared exits

1. **Exit 1 -- derived isolated vacuum.**  A nonzero stationary completed-wall
   solution and positive physical Hessian of \(\Gamma_R\) are certified with controlled
   numerical/refinement errors.  Emit the selected operator package and
   complex overlap vector.
2. **Exit 2 -- phase selection only.**  The physical phase Hessian is positive
   but geometric/profile flat directions remain.  Record the phase result only.
3. **Exit 3 -- defined but non-isolating/unstable.**  The complete functional
   exists, but a physical null or negative mode is certified.
4. **Exit 4 -- functional underdetermined.**  An activation/coefficient map,
   numerical family, operator/profile package, matching condition or needed
   derivative is absent.  Neither isolated selection nor a full no-go may be
   claimed.
5. **Exit 5 -- scheme-dependent selection.**  Allowed finite matching shifts
   move the stationary point or its phase.  Retain only scheme-stable facts.

No measured neutrino mass, mixing angle or ordering enters the certificate.

---

## 5. Certified result (script 464: 80/80 after adversarial scope audit)

**Exit 4 -- the full effective functional is underdetermined.**  This is not a
phase-blindness result.  The certificate derives the complete rephasing-normal
form through degree four and proves that the full committed Majorana block is
already phase-sensitive.

### 5.1 Exact phase algebra

The full charge matrix has rank three, so six complex entries modulo three
family rephasings leave **three physical phase directions**.  Exhaustive
monomial enumeration gives:

- six quadratic invariants, exactly \(|Z_i|^2\);
- twenty-one radial quartics, exactly
  \(|Z_i|^2|Z_j|^2\) with \(i\le j\);
- six primitive phase-sensitive quartics and their conjugates, exactly the
  \(J_1,\ldots,J_6\) registered above;
- no invariant linear or cubic monomial.

The six phase cycles span the full three-dimensional phase quotient, and

\[
 \Phi_{\rm solar}=\arg J_2-\arg J_1.
\]

Thus the previous four-entry statement -- one physical charged phase whose
first self-contained invariant is degree six -- survives only after freezing
or omitting \(A\) and \(P\).  It is not the full-sector statement.

### 5.2 The explicit bare phase-sensitive candidate

Exact polynomial expansion gives

\[
\boxed{
\left.\operatorname{tr}(M^\dagger M)^2\right|_{\rm phase}
=4\operatorname{Re}(J_1+J_2+J_3)
 +8\operatorname{Re}(J_4+J_5+J_6).}
\]

Consequently the transferred finite spectral potential

\[
 V_{\rm tree}(M)
 =\frac{F_0}{2\pi^2}\left[
   \mu\operatorname{tr}(M^\dagger M)
  +\frac12\operatorname{tr}(M^\dagger M)^2
 \right]
\]

can see all three phase directions.  But with the committed positive
coefficients it has a stronger, unfavorable property:

\[
 V_{\rm tree}(M)\ge0,
 \qquad V_{\rm tree}(M)=0\Longleftrightarrow M=0.
\]

Its source-free global minimum is the zero-Majorana point, with strictly
positive quadratic Hessian.  It does not activate the nonzero completed-wall
texture.  Even if the committed invariant entries \(A,P\) are held fixed, the
same positive trace potential minimizes the charged block at
\(d_i=b_i=0\): the diagonal terms of \(M^\dagger M\) only increase and its
off-diagonal modulus squares are nonnegative.  A nonzero solution therefore
requires a derived activation mechanism -- for example the normalized complex
cap source \(\mathcal S_{\rm cap}(q)\), a negative quadratic/cross-quartic
instability, a Coleman--Weinberg branch, a constraint, or matched additional
terms.  The gate does not assume which mechanism succeeds.

This candidate must also be kept in its proper branch: the paper's primary
spectral action is built from the classical commutative Dirac operator on
\(Y^{14}\), not automatically from an almost-commutative finite Dirac matrix.
The transferred finite spectral potential and the selected relative EFT are
explicitly not yet identified.  Their finite quadratic/quartic matching is a
separate input.

### 5.3 Conditional analytic background lemma

On the deliberately strengthened twenty-real-dimensional
\(S=U\oplus E_8(-1)\)-polarized **complex-period slice**, impose fixed volume,
compact Ricci-flatness, full-E8 compatibility and primitive/ASD harmonic
root-line curvatures, and take the shrinking-cap regulator limit.  Then

\[
 R=\operatorname{Ric}=0,\qquad
 \int_{K3}|\operatorname{Riem}|^2=8\pi^2\chi(K3),\qquad
 \int F_a\wedge *F_b=-\int F_a\wedge F_b.
\]

Consequently the displayed pure bulk background terms reduce to fixed volume,
topology, intersection data, fixed-link eta/torsion values and the resolved-E6
constant.  The resulting conditional lemma is

\[
 \operatorname{rank}
 \operatorname{Hess}_{\Omega_S} \Gamma_{\rm background}^{(\le4)}=0/20.
\]

That restricted block cannot isolate a point inside this ten-complex-dimensional
complex-period slice.  The finite E6 curvature shift changes its constant but
not the local saddle.  However, the record explicitly says full-E8
holomorphicity is an extra compatibility condition: the currently retained
vacuum statement forces only the collapsed E6 periods.  The slice is also not
the full fixed-volume hyperkahler metric/ALE-resolution moduli space.  This
lemma therefore does not include or constrain the excluded Kahler/positive-
three-plane, collar/extrinsic/transgression, profile-dependent or determinant
terms, which may vary.

Gate 456's limit is a controlled power-counting limit, not an exact finite-
pregluing solution.  Finite-neck/gluing dependence is therefore also excluded
from the lemma and belongs to the missing family functional.

This is a conditional analytic no-selection lemma, not a newly derived
rank-zero theorem for the presently retained physical space and deliberately
not a theorem for the complete matter/profile/determinant functional.

### 5.4 Why full isolated selection is not adjudicable yet

The five numerical single-point spatial-package files remain 0/5 present.
Even a future 5/5 package at one point would not by itself give a differentiable
family.  The current record does not supply:

1. a differentiable family of Ricci-flat metrics, harmonic connections,
   normalized eigensections and scalar/Delta/Higgs profiles over
   \(\Omega_S^\circ\);
2. the complex overlap maps and full activation/coefficient maps
   \(q\mapsto(m_{12}^2,A,P,d_1,d_2,b_1,b_2,c,\mu,\lambda,\kappa,
   \mathcal S_{\rm cap})\);
3. their first and second derivatives;
4. the bosonic and fermionic operator families, common domains, relative
   determinant branch and finite matching prescription.

This is decisive because, allowing the coefficients to depend explicitly on
the geometry, the matter pullback obeys

\[
\begin{aligned}
 D_q^2[V(q,Z(q))]={}&V_{qq}+V_{qZ}DZ+(DZ)^TV_{Zq}\\
 &+(DZ)^TV_{ZZ}(DZ)+\sum_iV_{Z_i}D^2Z_i.
\end{aligned}
\]

With all of these derivatives absent, the known information is compatible with
different Hessian ranks.  Script 464 supplies explicit identifiability
witnesses for the Gauss--Newton term: zero and rank-twelve examples both
satisfy the same absent-map record.  It separately exhibits a rank-twenty
second-derivative/determinant witness.  The rank-twelve number is **not** a
bound on the full pullback, because \(V_{qq}\), the mixed terms,
\(\sum_iV_{Z_i}D^2Z_i\), profiles and determinants can lift additional
directions.  These matrices are logical witnesses, not K3 discretizations.

The coefficient phases are likewise not fixed by rephasing symmetry alone.
Two explicit \(U(1)^3\)-invariant candidate potentials give stable partial
minima at \(\Phi=0\) and \(|\Phi|=\pi\), respectively; the third physical
phase is deliberately left flat in this witness.  This does not establish
that both patterns survive the full Pati--Salam/deck/reality/locality audit.
A stronger microscopic trace can relate the coefficients -- as the displayed
trace candidate does -- but its physical matching and activation map still
have to be derived.

### 5.5 Reconciliation with the older isolated-saddle language

The older determinant-active moduli definition fixes the K3 marking and period
three-plane as sector data.  A Hessian computed after that fixing cannot prove
selection of the period point.  Conversely, any period/profile tangent that
changes a normalized overlap or one of the three invariant phases is
observable in the flavour sector and cannot be quotiented as a harmless
hyperkahler equivalence.

## 6. The theorem actually obtained

> **Full-Majorana phase-functional theorem.**  The committed six-entry
> Majorana texture admits exactly six primitive phase-sensitive quartic cycles
> spanning three physical phase directions, and the transferred trace quartic
> contains them with the exact \(4{:}8\) coefficient pattern.  The associated
> source-free positive spectral potential selects \(M=0\), while the
> deliberately strengthened fixed-volume/full-E8/ASD/shrinking-cap bulk-topological
> complex-period slice has no selecting Hessian.  The completed phase-sensitive effective functional is
> not presently defined because its full activation/coefficient map, normalized
> period-dependent profiles/operators, finite matching and moduli derivatives
> are absent.  Existing results therefore neither prove nor disprove isolated
> selection by that completed functional.

No numerical five-vector, phase, solar observable or mass ordering is promoted.

## 7. Decisive next construction

The highest-benefit next object is not another overlap ansatz or phase scan.  It
is the **renormalized differentiable family functional**:

\[
 q\longmapsto
 \left(g(q),A_a(q),\psi_a(q),H(q),\Delta(q),
       c(q),\mu(q),\lambda(q),\kappa(q),\mathcal S_{\rm cap}(q),
       \mathcal O_B(q),\mathcal O_F(q)\right),
\]

with declared finite matching and first/second derivatives.  Once supplied,
the next certificate should solve the constrained stationarity equations for
\(\Gamma_R=\operatorname{Re}\Gamma_{\rm eff}\), audit the eta/Pfaffian branch
phase separately, and evaluate the physical quotient Hessian.  That construction simultaneously
decides nonzero activation, all three physical Majorana phases, the five cap
overlaps and local K3/ALE isolation.
