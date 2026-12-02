# Vacuum marking and Riesz-projector closure

## Executive result

There are two different questions hidden in the phrase "the selected marked
K3", and they have different answers.

1. **Discrete lattice marking.**  The determinant-active configuration space
   already fixes a K3 marking, and the \(E_6\subset E_8\) placement is unique
   only modulo the Weyl/lattice equivalences by which that space is already
   quotiented.  The coordinate basis used in
   'ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md' is therefore a
   representative, not a new continuous physical parameter.
2. **Marked complex/effective K3.**  The vacuum theorem does not canonically
   choose the complex point or effective curve chamber used by the divisor
   calculation.  In fact the \(U\oplus E_8(-1)\)-polarized period space has
   complex dimension \(20-10=10\), so the finite root and boundary data cannot
   single out its continuous point.  The manuscript itself says that its
   stable-saddle result selects a component, not every continuous
   hyperkahler representative.

This failure of pointwise selection does **not** reopen orbifold coercivity.
The fixed-divisor proof is lattice-theoretic and holds on the whole marked
effective chamber.  Hence \(h^1(E_a)=0\) and the ranks \((1,0)\) are independent
of the continuous complex representative in that chamber.  What remains
representative-dependent are normalized zero-mode wavefunctions and their
overlap integrals, not the compression rank or adjoint coercivity.

For the smooth regulator, the cutoff-preglued Kronheimer--McKay family closes
the remaining wall theorem.  The correct comparison is resolvent-smoothed;
raw operator-norm convergence of the collapse/extension maps on all of
\(L^2\) is neither needed nor true.  With this correction the tame coefficient
estimate, the link gap and the absence of ALE \(L^2\) zero modes give
generalized norm-resolvent convergence and therefore Riesz-projector
convergence, raywise and uniformly on compact sets of FI directions away from
secondary walls.

---

## 1. What the vacuum does and does not select

### Proposition 1.1 (the coordinate marking is gauge bookkeeping)

Let \(R\cong E_8(-1)\) be the marked root summand and let
\(R_{E_6}\subset R\) be the selected cap sublattice.  The concrete vectors
\(C_1,\ldots,C_8\) in the rigidity calculation give one simple-root basis for
this pair.  A change of that basis by an allowed K3 lattice isometry or Weyl
transformation changes neither

\[
 R_{E_6}\subset R,\qquad R/R_{E_6},\qquad
 [u_a]\in R/R_{E_6},
\]

nor the clutching class on the cap complement.  It sends the effective
divisors and their coefficient lines isomorphically to the corresponding
objects on the transformed marked surface.  In particular \(h^q(E_a)\), the
orbifold Dirac kernel/cokernel dimensions and the compressed finite algebra
are invariant.

Thus the explicit coordinate list is not an additional physical marking once
the equivalences already stated in the determinant-active configuration space
are enforced.  What was genuinely added in the rigidity calculation was an
**effective complex realization** of the marked lattice data.

### Proposition 1.2 (continuous-selection no-go)

Let

\[
 S=U\oplus E_8(-1)\subset \Lambda_{K3}.
\]

The marked \(S\)-polarized period domain is

\[
 \Omega_S=
 \bigl\{[\Omega]\in\mathbb P(S^\perp\otimes\mathbb C):
 \Omega^2=0,\ \Omega\bar\Omega>0\bigr\},
\]

and has complex dimension

\[
 \dim_{\mathbb C}\Omega_S=20-\operatorname{rk}S=10.
\tag{1.1}
\]

Deleting the root hyperplanes and choosing an effective Weyl chamber removes
walls but does not remove these ten continuous complex dimensions.  Likewise,
choosing the big-nef auxiliary class used in the fixed-divisor proof selects a
chamber, not a unique period point.

The selected-vacuum definition fixes a marking and a positive three-plane as
data of its configuration sector.  Its later theorem establishes uniqueness
of the cap/Wilson **component** modulo expected hyperkahler/ADE equivalences
and expressly disclaims uniqueness of every continuous representative.  It
therefore cannot be read as a dynamical rule selecting one point of
\(\Omega_S\), one complex direction in the hyperkahler sphere, or the
particular Weierstrass coefficients displayed in the rigidity calculation.

There is a second useful diagnostic.  The six \(E_6\) roots together with

\[
 u_0=C_7,\qquad u_1=C_7+C_8
\]

span the full \(E_8\) summand.  Requiring the selected coefficient lines to be
holomorphic therefore requires the complex period two-plane to be orthogonal
to all of \(E_8\).  The presently retained condition only forces the collapsed
\(E_6\) periods.  Holomorphicity of the three global coefficient lines is thus
an extra compatibility condition, not a consequence already present in the
vacuum statement.  This proves the claimed no-go.  \(\square\)

---

## 2. Why coercivity is nevertheless independent of the complex point

### Theorem 2.1 (chamberwise rigidity)

Consider any marked complex K3 in the effective chamber in which
\(C_1,\ldots,C_8\) are the rational curves of the selected \(E_8\)
configuration and an auxiliary big-nef class \(H_{E_8}\) is orthogonal to
their negative-definite support.  Define

\[
\begin{aligned}
 D_0&=C_7,\\
 D_1&=C_7+C_8,\\
 D_2&=2C_1+2C_2+C_4+C_5+2C_6+C_7+2C_8.
\end{aligned}
\tag{2.1}
\]

Then, throughout that chamber,

\[
 |D_a|=\{D_a\},\qquad |-D_a|=\varnothing,
 \qquad h^0(\mathcal O(D_a))=1,
 \qquad h^1(\mathcal O(D_a))=0.
\tag{2.2}
\]

#### Proof

All \(D_a\) are effective and have square \(-2\).  If
\(D'\sim D_a\) is effective, then
\(H_{E_8}\cdot D'=H_{E_8}\cdot D_a=0\), so every component of \(D'\) lies in
the negative-definite \(E_8\) support.  Linear equivalence and negative
definiteness force \(D'=D_a\).  The chosen effective chamber makes \(-D_a\)
anti-effective.  K3 Riemann--Roch and Serre duality then give

\[
 \chi(\mathcal O(D_a))=2+\tfrac12D_a^2=1,
 \qquad h^2(\mathcal O(D_a))=h^0(\mathcal O(-D_a))=0,
\]

which proves (2.2).  No coefficient of the complex period occurs in this
argument.  \(\square\)

### Corollary 2.2

The Leray/McKay identification gives, for every point of this chamber,

\[
 H^{0,1}_{\mathrm{orb}}(X_0,\mathcal E_{a,0})=0,
 \qquad
 \dim\ker A_{0,a}=1,
 \qquad
 \dim\ker A_{0,a}^{*}=0.
\tag{2.3}
\]

Accordingly, the compression theorem needs the chamber only as an existence
proof for the coefficient sheaves.  It does not need the vacuum to select the
particular Weierstrass point.  A numerical zero-mode basis, Berry connection,
or Yukawa overlap still requires a definite representative and is not made
canonical by (2.3).

---

## 3. The correct Hilbert-space comparison

Let \(B_0\) be the doubled self-adjoint orbifold Dirac operator and let \(B_t\)
be its smooth cutoff-preglued Kronheimer--McKay regulator along a fixed generic
unit FI ray \(\eta\).  Put

\[
 r_t=t^\alpha,\qquad 0<\alpha<\frac23,
\]

and let \(J_t:H_0\to H_t\) and \(I_t:H_t\to H_0\) be bounded
extension/collapse maps constructed from the gluing cutoffs and bundle
identifications.

One must **not** require

\[
 \|I_tJ_t-1\|_{H_0\to H_0}\longrightarrow0.
\tag{3.1}
\]

Indeed, unit \(L^2\) sections may concentrate in an arbitrarily small ball
around the orbifold point, so an unregularized cutoff cannot converge in
operator norm.  The needed and true condition is resolvent-smoothed.  For
\(R_0(z)=(B_0-z)^{-1}\), require

\[
 \|(1-I_tJ_t)R_0(z)\|
 +\|(1-J_tI_t)(B_t-z)^{-1}\|\longrightarrow0.
\tag{3.2}
\]

This is exactly the amount of Hilbert-space identification used by generalized
norm-resolvent convergence.

### Lemma 3.1 (resolvent neck gain)

Choose the orbifold domain weight strictly inside the indicial interval fixed
by the link spectral gap.  Then there is \(\nu>0\) such that, for
\(0<r<r_0\) and \(z\) in a compact subset of \(\rho(B_0)\),

\[
 \bigl\|r^{-1}\mathbf1_{\{r<\rho<2r\}}R_0(z)\bigr\|_{L^2\to L^2}
 \le C r^\nu .
\tag{3.3}
\]

The corresponding estimate holds for the resolved resolvent in the neck,
uniformly on \(K_\kappa\), once its approximate kernel is removed.

#### Proof

On the exact cone the radial Dirac operator is

\[
 \operatorname{cl}(d\rho)
 \left(\partial_\rho+\rho^{-1}
 \left(B_L+\frac32\right)\right),
\]

up to the fixed twisting convention.  Expand in the discrete eigenbasis of
the tangential link operator \(B_L\).  The spectral-Witt estimate places every
indicial exponent of the selected minimal domain a positive distance from its
critical \(L^2\) value.  Taking \(\nu\) smaller than that distance, the
one-dimensional radial Green kernels give (3.3) by Schur's test.  The
orbifold coefficients differ from the conic normal operator by lower-order
terms, which are absorbed after reducing \(r_0\).  The resolved estimate
follows by the same neck normal operator and the uniform complement estimate
of linear gluing.  Uniformity on \(K_\kappa\) follows because the link operator
is fixed and the tame constants are uniform there.  \(\square\)

---

## 4. Graph-defect estimate

Let \(e_t\) denote the weighted \(C^1\) difference between an actual family and
the cutoff-preglued one.  Thus \(e_t=0\) when the regulator **is defined** to
be the preglued family, while \(e_t\to0\) is the tame-comparison condition for
an optional exact/action-selected family.  Set

\[
 \tau_t=e_t+t^{\,2-3\alpha}+t^{\,4-4\alpha}.
\tag{4.1}
\]

Let \(\nu>0\) be smaller than the distance from the chosen domain weight to the
nearest link indicial root.  The spectral-Witt/link-gap calculation supplies
such a \(\nu\).

### Proposition 4.1 (resolvent graph defect)

For every compact contour
\(\gamma\Subset\rho(B_0)\), uniformly for
\(\eta\in K_\kappa\),

\[
 \sup_{z\in\gamma}
 \bigl\|(B_tJ_t-J_tB_0)R_0(z)\bigr\|
 \le C_{\gamma,\kappa}
 \bigl(\tau_t+r_t^\nu\bigr).
\tag{4.2}
\]

The same right-hand side controls (3.2).

#### Proof

Use the standard thick/neck/ALE partition from linear gluing.

1. On the thick part, the preglued data equal the orbifold data under the
   identification; an optional actual family contributes \(O(e_t)\).
2. On the neck, the weighted first-order coefficient defect is
   \(O(t^{4-4\alpha})\) for the metric/Clifford part and
   \(O(t^{2-3\alpha})\) for the McKay connection.  These are precisely the two
   non-\(e_t\) terms in (4.1).
3. Commuting \(B_t\) through the radial cutoff produces \(r_t^{-1}\) times a
   neck-supported section.  Weighted orbifold resolvent regularity and the
   link indicial gap give an additional \(r_t^{1+\nu}\), leaving
   \(O(r_t^\nu)\).
4. If either (3.2) or (4.2) failed because normalized mass escaped into the
   resolving region, rescale that region by \(t^{-1}\).  The spectral
   parameter becomes \(tz\to0\), the forcing tends to zero in the adapted
   norm, and a subsequence converges to a nonzero \(L^2\) harmonic spinor on
   the Kronheimer ALE model.  The audited ALE kernel vanishes, a
   contradiction.  Neck-only concentration is excluded by the same link-gap
   Hardy estimate used in step 3.

These four estimates prove (4.2) and its collapse-map analogue.  \(\square\)

For the convenient choice \(\alpha=1/2\),

\[
 \tau_t=e_t+O(t^{1/2}),\qquad r_t^\nu=t^{\nu/2},
\tag{4.3}
\]

so the defect tends to zero.  The constants are uniform on each
\(K_\kappa\), not while \(\eta\) approaches a secondary FI wall.

---

## 5. Uniform complement gap and Riesz convergence

### Lemma 5.1 (no small unaccounted spectrum)

There are \(c>0\) and \(t_0>0\) such that, for \(t<t_0\),

\[
 \|B_t\psi\|\ge c\|\psi\|
\tag{5.1}
\]

on the orthogonal complement of the glued approximate wall kernel.

#### Proof

Otherwise choose \(t_j\downarrow0\) and unit sections \(\psi_j\), orthogonal to
the approximate kernel, with \(B_{t_j}\psi_j\to0\).  Rellich compactness on
the thick part gives an orbifold harmonic limit.  Orthogonality makes that
limit perpendicular to \(\ker B_0\), hence zero.  Any remaining unit mass must
concentrate on the neck or ALE part.  The link estimate excludes the first;
rescaling the second produces a nonzero ALE \(L^2\) zero mode, which has
already been proved absent.  This contradicts \(\|\psi_j\|=1\).  \(\square\)

The linear-gluing exact sequence, (2.3), and the zero ALE obstruction then
give

\[
 \dim\ker A_{t,a}=1,
 \qquad \dim\ker A_{t,a}^{*}=0
\tag{5.2}
\]

for all sufficiently small \(t\).

### Theorem 5.2 (generalized norm-resolvent and projector convergence)

Let \(\gamma\) be a positively oriented contour enclosing \(0\) and no other
point of \(\sigma(B_0)\).  For all sufficiently small \(t\), (5.1) places
\(\gamma\subset\rho(B_t)\), and

\[
\begin{aligned}
 \sup_{z\in\gamma}
 \|(B_t-z)^{-1}J_t-J_t(B_0-z)^{-1}\|
 &\le C_{\gamma,\kappa}(\tau_t+r_t^\nu),\\
 \|P_tJ_t-J_tP_0\|
 &\le
 \frac{\operatorname{length}(\gamma)}{2\pi}
 C_{\gamma,\kappa}(\tau_t+r_t^\nu),
\end{aligned}
\tag{5.3}
\]

with the analogous estimates after applying \(I_t\).

#### Proof

Lemma 5.1 gives a uniform resolvent bound on \(\gamma\).  The exact identity

\[
 (B_t-z)^{-1}J_t-J_t(B_0-z)^{-1}
 =(B_t-z)^{-1}(J_tB_0-B_tJ_t)(B_0-z)^{-1}
\tag{5.4}
\]

and Proposition 4.1 give the first estimate.  Integrating (5.4) around
\(\gamma\) gives the second by

\[
 P_t=\frac1{2\pi i}\int_\gamma(B_t-z)^{-1}\,dz.
\tag{5.5}
\]

The reverse collapse estimate and (5.2) prevent loss or gain of
multiplicity.  \(\square\)

### Corollary 5.3 (wall-regulator theorem)

For the cutoff-preglued regulator, \(e_t=0\), so (5.3) proves convergence to
the same orbifold projector \(P_0\) for every fixed generic FI ray and
uniformly for \(\eta\in K_\kappa\).  Consequently the FI chamber is an
auxiliary regulator choice and \(C_{\mathrm{pol}}\) is absent from the
physical input ledger of the fixed-wall compression theorem.

If an exact Ricci-flat or action-selected smooth family is demanded instead,
the same conclusion follows once its weighted comparison satisfies
\(e_t\to0\).  The current manuscript does not define such a family, so no
stronger statement about it can be proved from the recorded data.  This does
not affect the declared preglued regulator theorem.

---

## 6. Final status

| Obligation | Result |
|---|---|
| Coordinate \(E_8\) marking | Auxiliary representative modulo the lattice/Weyl equivalences already in the vacuum quotient |
| Canonical marked complex K3 point | Not selected; a ten-complex-dimensional \(U\oplus E_8(-1)\)-polarized period domain remains |
| Coercivity dependence on that point | Removed: the fixed-divisor proof is valid throughout the effective chamber |
| Raw \(L^2\) quasi-unitarity | Rejected as too strong and unnecessary |
| Resolvent-smoothed identification | Proved from the link gap, thick-part compactness and ALE no-concentration |
| Preglued graph defect | \(O(t^{2-3\alpha}+t^{4-4\alpha}+t^{\alpha\nu})\) |
| Generalized norm-resolvent convergence | Closed for the preglued regulator |
| Riesz-projector convergence | Closed by (5.3)--(5.5) |
| Raywise chamber independence | Closed for every fixed generic FI ray |
| Uniformity away from secondary walls | Closed on each \(K_\kappa\) |
| Uniformity through secondary walls | Not asserted; would require iterated gluing |
| Optional exact/action-selected family | Still requires its own \(e_t\to0\) comparison because no such family is presently specified |

The conceptual and smooth-regulator qualifications are therefore resolved at
the level needed by the compression theorem: the theorem is chamberwise rather
than pointwise canonical, and its smooth approximation may be taken to be the
declared cutoff-preglued Kronheimer--McKay family.

---

## Source anchors

- 'sm_from_lorentzian_metrics_standalone_clean.tex:4087-4108' includes the K3
  marking and period three-plane in the definition of the configuration
  sector.
- 'sm_from_lorentzian_metrics_standalone_clean.tex:5106-5126' selects one
  cap/Wilson component while expressly excluding uniqueness of all continuous
  hyperkahler resolution parameters.
- 'ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md' supplies the exact
  divisors (2.1) and their negative-definite rigidity calculation.
- 'ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md:382-493' supplies the
  Kronheimer--McKay scaling, preglued tameness and uniformity on
  \(K_\kappa\).
- V. F. Majewski, *Dirac Operators on Orbifold Resolutions: Uniform Elliptic
  Theory*, arXiv:2503.08395v2, Theorem 9.1, Definition 9.4 and Proposition
  9.4, supplies the uniform linear-gluing estimate and its stability under
  tame comparison.  The resolvent-smoothed Hilbert-space upgrade above is the
  additional argument needed here.
