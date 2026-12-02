# Orbifold coercivity and tame-resolution gate

## Executive verdict

The four requested steps close at the level needed by fixed-wall compression
once the cutoff-preglued Kronheimer--McKay family is declared to be the smooth
regulator.  The sharp result is

\[
\boxed{
\begin{array}{c|c}
\text{colour-}A_2\text{ Weyl intertwiner on the global line operator}
 & \text{not implied; generically false over the identity}\cr
\text{one explicit weight in each sector}
 & \text{fixed below}\cr
\text{rigidity of the three full transforms}
 & \text{closed for the concrete marked K3 selected below}\cr
\text{local Kronheimer--McKay family}
 & \text{has the required tame scaling and decay}\cr
\text{the paper's unspecified global ``actual family''}
 & \text{not yet certified tame}\cr
\text{Riesz-projector convergence}
 & \text{closed for the preglued regulator}
\end{array}}
\]

Thus the colour-orbit question is resolved by taking the second option in the
work programme: choose one weight per sector.  This is a discrete marked-lattice
choice, not a smooth polarization.  The follow-up exact calculation in
`ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md` supplies a concrete
\(U\oplus E_8(-1)\)-polarized K3 and exhibits the three sector classes as fixed
 effective root divisors.  Orbifold adjoint coercivity is therefore closed
throughout that effective marked chamber.  The companion theorem
'VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md' proves the resolvent-smoothed graph
defect and Riesz convergence for the preglued regulator.  An optional exact
Ricci-flat/action-selected family still needs its own tame comparison, because
the paper does not specify such a family.

---

## 1. The colour-Weyl intertwiner does not follow from fibre colour

Let \(L_u\to W\) be the global geometric coefficient line with

\[
 c_1(L_u)=i_W^*u,
\]

and let \(D_u\) be the spin Dirac operator coupled to its harmonic unitary
connection.  A unitary intertwiner of geometric Dirac operators covering the
identity and preserving Clifford multiplication has the form

\[
 U=1_S\otimes\varphi,
 \qquad \varphi:L_u\longrightarrow L_{u'}.
\tag{1.1}
\]

Indeed, fibrewise Schur's lemma says that the commutant of the irreducible
complex Clifford action is scalar on the spin factor.  Consequently

\[
 D_{u'}U=UD_u
 \quad\Longrightarrow\quad
 L_u\simeq L_{u'}
 \quad\Longrightarrow\quad
 i_W^*u=i_W^*u'.
\tag{1.2}
\]

This gives a necessary topological test before any analytic calculation.

For an \(E_6\) reflection,

\[
 s_r(u)-u=(u\cdot r)r,
 \qquad r\in R_{E_6},
\]

and \(r\) is supported in the cap.  Hence \(i_W^*r=0\), recovering the
already-proved \(E_6\)-Weyl independence.

For a complementary colour root \(\alpha\in A_2\), however,

\[
 s_\alpha(u)-u=(u\cdot\alpha)\alpha.
\tag{1.3}
\]

The partial contraction deliberately leaves \(A_2\) uncollapsed.  In the
Mayer--Vietoris sequence for
\(X=W\cup_M P_{E_6}\), the free kernel of restriction to \(W\) is the
cap-supported \(E_6\) lattice.  Since \(\alpha\notin E_6\), its restriction is
not killed by the cap.  Thus the three colour weights in a nontrivial mixed
orbit generally give different Chern classes on \(W\), and (1.2) rules out a
unitary line-bundle intertwiner covering the identity.

The fibre/Wilson \(SU(3)_C\) action does not evade this obstruction.  On a
coefficient module of the form

\[
 S\otimes L_u\otimes V_{16}
\]

it acts as \(1_{S\otimes L_u}\otimes\rho(g)\).  It permutes colour vectors in
\(V_{16}\), but it leaves \(L_u\), and therefore \(c_1(L_u)\), unchanged.  The
source itself now realizes physical colour in this fibre/Wilson factor and has
withdrawn the identification of those fibre roots with collapsed K3 cycles.
It would therefore be inconsistent to use the fibre action silently as an
isomorphism between inequivalent K3 line bundles.

There is one possible non-generic escape: a colour Weyl element could be
realized by an isometry \(f_w:(X_0,g_0)\to(X_0,g_0)\) satisfying

\[
 f_w^*\mathcal E_{w u,0}\simeq\mathcal E_{u,0}.
\tag{1.4}
\]

Then pullback followed by the line isomorphism would intertwine the operators.
No such isometric action is selected or constructed in the present package;
a lattice isometry alone is not an isometry of the fixed orbifold metric.

### Proposition 1.1 (colour-Weyl no-go and exact alternative)

The existing fibre/Wilson colour action does not implement the complementary
\(A_2\) Weyl orbit on the global geometric coefficient operators.  Such an
implementation requires either equality of the restricted Chern classes or an
additional metric isometry as in (1.4).  Neither is present.  Therefore the
honest branch is to select one complementary \(A_2\) weight per sector.

---

## 2. A concrete three-weight selection

Use the audited coordinate model of \(E_8\), with negative of the displayed
Euclidean product as the K3 intersection form, and fix

\[
 \alpha=(1,-1,0,0,0,0,0,0),
 \qquad
 \beta=(0,1,-1,0,0,0,0,0)
\]

for the complementary \(A_2\).  The initial orbit audit used the convenient
representatives

\[
\begin{aligned}
 u_0^{\rm old}&=(1,-1,0,0,0,0,0,0),\\
 u_1^{\rm old}&=\tfrac12(1,1,-1,-1,1,1,1,1),\\
 u_2^{\rm old}&=\tfrac12(1,-1,-1,1,1,1,1,1).
\end{aligned}
\tag{2.1}
\]

These establish simultaneous orbit-level McKay normalization but are not the
most convenient effective signs.  The rigidity calculation selects the
Weyl-equivalent, geometry-compatible triple

\[
\begin{aligned}
 u_0&=(1,-1,0,0,0,0,0,0),\\
 u_1&=\tfrac12(1,-1,1,-1,-1,-1,-1,-1),\\
 u_2&=\tfrac12(-1,-1,1,1,-1,-1,-1,-1).
\end{aligned}
\tag{2.2}
\]

These are \(E_8\) roots and hence have K3 square \(-2\).  In the common
effective \(E_6\) chamber their geometric exceptional degree vectors are

\[
 d(u_0)=0,
 \qquad d(u_1)=e_2,
 \qquad d(u_2)=e_3,
\tag{2.3}
\]

where nodes \(2\) and \(3\) are the two minuscule nodes.  After the one common
inversion convention for the primitive boundary generator, (2.3) is precisely
\(0,e_+,e_-\).  Thus it gives one McKay-compatible lift in each of the three
boundary-character sectors.

Let \(\iota:E_8(-1)\hookrightarrow H^2(\overline X_{\rm idx};\mathbb Z)\) be
the fixed marking and define

\[
 c_1(E_a)=\iota(u_a),
 \qquad E_a^W=E_a|_W.
\tag{2.4}
\]

Because the classes are algebraic, each determines a holomorphic line uniquely
once the complex K3 is fixed: \(\operatorname{Pic}^0(K3)=0\).  If necessary,
apply the one common character inversion and choose the sign having positive
degree against a generic wall-near Kähler class.  Equations (2.2)--(2.4) close
the representative ambiguity.  We denote this finite choice by

\[
 C_{\rm wt}:=(\iota;u_0,u_1,u_2).
\]

It is strictly smaller than a polarization: it names three integral classes
but does not select a Kähler ray or an FI chamber.

---

## 3. Why uniqueness of the full transform is not rigidity

Let \(\pi:X_\eta\to X_0\) be a fixed generic crepant resolution, let
\(F_a\) be the reflexive orbifold line determined by the clutching
construction, and let \(E_a=\pi^\dagger F_a\) be its normalized McKay full
transform.  Uniqueness of \(E_a\) says that the global reflexive sheaf and its
relative exceptional normalization determine one line bundle.  It does not
say that the linear system of that line has dimension zero.

For every root line on a K3,

\[
 \chi(E_a)=2+\frac12c_1(E_a)^2=1.
\]

Serre duality therefore gives the exact identity

\[
 h^1(E_a)=h^0(E_a)+h^0(E_a^{-1})-1.
\tag{3.1}
\]

Riemann--Roch proves that at least one sign is effective.  A Kähler chamber can
choose which sign has positive area.  Neither fact proves that the effective
sign has exactly one section.  Relative \(\pi\)-nefness and the McKay degree
vector control the exceptional curves and give \(R^1\pi_*E_a=0\); they do not
control movable divisors on the compact part of the K3.

This failure is structural.  On an elliptic K3, a vertical \((-2)\)-curve
component \(C\) with \(C\cdot F=0\) gives classes

\[
 (C+nF)^2=-2
\]

whose section and \(H^1\) dimensions vary with \(n\).  Local ADE degree and
root norm therefore cannot determine (3.1).  The selected vacuum fixes neither
the divisor of the three classes in (2.1) nor a theorem excluding such movable
global contributions.

### The rigidity certificate that would suffice

For each \(a\), it is enough to prove either of the following equivalent
computable statements for the exact line in (2.3):

\[
\begin{array}{ll}
\text{(R1)}&h^0(E_a)+h^0(E_a^{-1})=1;\\
\text{(R2)}&\text{the effective sign has a zero-dimensional complete linear system;}\\
\text{(R3)}&\text{the effective sign is represented by a fixed ADE root divisor;}\\
\text{(R4)}&\text{in particular, it is represented by one smooth rational }(-2)\text{-curve.}
\end{array}
\tag{3.2}
\]

For (R4), the sequence

\[
 0\longrightarrow\mathcal O_X
 \longrightarrow\mathcal O_X(C_a)
 \longrightarrow\mathcal O_{C_a}(-2)
 \longrightarrow0
\]

together with K3 cohomology and (3.1) gives \(h^0=1\) and \(h^1=0\).
The same fixed-support argument proves (R3).

The original roots in (2.1) have pairings forming an \(A_3\) chain, so there
is no finite root-system obstruction.  The follow-up exhaustive chamber search
does more: it finds the common \(E_8\) curve chamber and the representatives
(2.2) for which the three effective divisors are fixed.

### Proposition 3.1 (abstract rigidity status)

Rigidity of the unique McKay full transforms cannot be derived from the
current orbit, boundary-character, full-transform and \(\pi\)-nef data.  It is
a genuinely global condition on the marked complex K3.  It may be recorded as
the finite certificate

\[
 C_{\rm rig}:\quad
 h^0(E_a)+h^0(E_a^{-1})=1
 \quad(a=0,1,2),
\tag{3.3}
\]

or proved by exhibiting the three fixed root divisors.  Notice that (3.3) does
not require choosing a numerical polarization once the divisors are exhibited.

### Proposition 3.2 (rigidity closes on the concrete marked K3)

Choose the \(U\oplus E_8(-1)\)-polarized K3 and the \(E_8\) curve chamber
constructed in `ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md`.  With
\(C_1,\ldots,C_6\) the contracted \(E_6\) curves, the selected lines have

\[
\begin{aligned}
 D_0&=C_7,\\
 D_1&=C_7+C_8,\\
 D_2&=2C_1+2C_2+C_4+C_5+2C_6+C_7+2C_8.
\end{aligned}
\tag{3.4}
\]

A big nef class orthogonal to the full \(E_8\) configuration forces every
effective divisor in these classes to have that support.  Since the \(E_8\)
intersection matrix is negative definite and unimodular, the coefficient
vectors in (3.4) are unique.  Therefore

\[
 h^0(E_a)=1,
 \qquad h^0(E_a^{-1})=0,
 \qquad h^1(E_a)=0.
\tag{3.5}
\]

Thus \(C_{\rm rig}\) is closed for this marked K3.  What remains unproved is
only that the selected vacuum canonically chooses this marking.

---

## 4. Closure of orbifold adjoint coercivity on the marked K3

For the marked K3 of Proposition 3.2, \(C_{\rm wt}\) and \(C_{\rm rig}\) hold.
For the normalized full transform,
relative McKay vanishing gives

\[
 R^1\pi_*E_a=0,
 \qquad \pi_*E_a\simeq F_a.
\tag{4.1}
\]

Leray and the tame coarse/canonical-stack comparison then give

\[
 H^{0,1}_{\rm orb}(X_0,\mathcal E_{a,0})
 \simeq H^1(X_0,F_a)
 \simeq H^1(X_\eta,E_a)
 =0.
\tag{4.2}
\]

For the Kähler orbifold spin realization, the negative-chiral Dirac kernel is
the Dolbeault group in (4.2).  Hence

\[
 \ker(D^+_{0,a})^*=0.
\tag{4.3}
\]

The conic link gap already proves that the chosen realization is closed with
compact resolvent.  Therefore (4.3) implies a positive smallest singular value
and the estimates

\[
 \|\psi\|_{L^2}\le c_a^{-1}\|(D^+_{0,a})^*\psi\|_{L^2},
 \qquad
 \|\psi\|_{H^1_{\rm conic}}
 \le C_a\|(D^+_{0,a})^*\psi\|_{L^2}.
\tag{4.4}
\]

Since the sector index is one, (4.2) also gives

\[
 \dim\ker D^+_{0,a}=1,
 \qquad \operatorname{coker}D^+_{0,a}=0.
\tag{4.5}
\]

Thus orbifold adjoint coercivity is completely reduced to the three explicit
finite-dimensional divisor tests in (3.3).  It is not yet unconditional.

---

## 5. Kronheimer--McKay tame-resolution certificate

### 5.1 Local estimates

Fix a generic normalized FI ray \(\eta\) and use the homogeneity of the
hyperkähler quotient moment map:

\[
 \boldsymbol\zeta=t^2\eta,
 \qquad Y_{t^2\eta}\cong tY_\eta.
\tag{5.1}
\]

In an ALE gauge at infinity, the Kronheimer metric and the framed McKay
connection have the standard form

\[
\begin{aligned}
 |\nabla^j(g_\eta-g_{\rm euc})|&\le C_{j,\eta}\rho^{-4-j},\\
 |\nabla^j(A_{\eta,a}-A_{\infty,a})|&\le C'_{j,\eta}\rho^{-3-j},\\
 |\nabla^jF_{A_{\eta,a}}|&\le C''_{j,\eta}\rho^{-4-j}.
\end{aligned}
\tag{5.2}
\]

After scaling \(x=t\rho\), these become on a fixed cone annulus

\[
\begin{aligned}
 |\nabla^j(g_{t,\eta}-g_0)|&\le C_{j,\eta}t^4r^{-4-j},\\
 |\nabla^j(A_{t,\eta,a}-A_{0,a})|&\le C'_{j,\eta}t^2r^{-3-j},\\
 |\nabla^jF_{A_{t,\eta,a}}|&\le C''_{j,\eta}t^2r^{-4-j}.
\end{aligned}
\tag{5.3}
\]

Choose a gluing radius

\[
 r_t=t^\alpha,
 \qquad 0<\alpha<\frac23,
\tag{5.4}
\]

and a radial cutoff whose \(j\)-th derivative is \(O(r_t^{-j})\).  On the
neck, the raw zeroth-order errors are

\[
 g_{t,\eta}-g_0=O(t^{4-4\alpha}),
 \qquad
 A_{t,\eta,a}-A_{0,a}=O(t^{2-3\alpha}).
\tag{5.5}
\]

Every derivative has the corresponding radial weight in (5.3), precisely the
weight absorbed by the conic/ACF norms.  Taking, for example, \(\alpha=1/2\)
gives metric error \(O(t^2)\) and connection error \(O(t^{1/2})\) before the
weights are applied.  Hence the cutoff-interpolated Kronheimer metric and
framed McKay connection define a \(k\)-tame *preglued* Dirac bundle for every
fixed finite \(k\).

The constants in (5.2)--(5.5) are uniform for

\[
 K_\kappa=\{\eta:|\eta|=1,
 \operatorname{dist}(\eta,\mathcal W)\ge\kappa\}
\tag{5.6}
\]

by compactness and smooth dependence of the quotient data on a generic FI
parameter.  They are not uniform as \(\eta\) approaches a secondary root wall.

### 5.2 What is and is not verified

Majewski's definition of an actual \(k\)-tame resolution is stronger than the
existence of the preglued family.  It requires bundle isomorphisms from the
actual family to the preglued one such that the Clifford action, Hermitian
metric and connection converge in the adapted weighted \(C^k\) norm.  In the
present notation the missing estimate is

\[
 \bigl\|
 (\operatorname{cl}^{\rm pre}_{t},h^{\rm pre}_{t},\nabla^{\rm pre}_{t})
 -\widehat f_t^{,*}
 (\operatorname{cl}_{t},h_t,\nabla_t)
 \bigr\|_{C^k_{\rm ACF;-1;t}\oplus C^k_{\rm CFS;-1;\epsilon}}
 \longrightarrow0.
\tag{5.7}
\]

The paper supplies Kronheimer's local ALE model and the topological McKay
line, but it does not define a global one-parameter family
\((g_t,A_{t,a})\), a comparison map \(\widehat f_t\), or (5.7).  In
particular, if \(g_t\) is intended to be the exact Ricci-flat K3 metric rather
than the cutoff-preglued metric, one needs a quantitative desingularization
theorem comparing that exact metric with the preglued one.  If \(A_{t,a}\) is
the global harmonic connection, one likewise needs a uniform weighted Hodge
estimate for the correction from the patched McKay connection.

Therefore:

* the local Kronheimer--McKay data pass the tame-resolution test;
* a legitimate smooth regulator may be **defined** to be the preglued family,
  closing tameness for that regulator;
* the source's unspecified action-selected/exact global family is not yet
  proved tame.  Its missing content is exactly (5.7), not another topological
  choice.

Together with the already-proved absence of ALE \(L^2\) kernel and cokernel,
Majewski's uniform linear-gluing theorem then gives uniform right inverses and
the kernel/cokernel exact sequence, raywise and uniformly on each
\(K_\kappa\).

---

## 6. From graph defect to generalized resolvent and Riesz projectors

The complete estimate is Theorem 5.2 of
'VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md'.  One correction to the earlier
formulation is load-bearing: raw operator-norm convergence
\(\|I_tJ_t-1\|\to0\) on all of \(L^2\) is false because \(L^2\) unit sections
can concentrate at the collapsing tip.  The correct hypotheses are the
resolvent-smoothed identification and graph defect

\[
\begin{aligned}
 \|(1-I_tJ_t)(B_0-z)^{-1}\|
 +\|(1-J_tI_t)(B_t-z)^{-1}\|&\longrightarrow0,\\
 \|(B_tJ_t-J_tB_0)(B_0-z)^{-1}\|
 &\le C_{\gamma,\kappa}
 \bigl(e_t+t^{2-3\alpha}+t^{4-4\alpha}+t^{\alpha\nu}\bigr).
\end{aligned}
\tag{6.1}
\]

Here \(\nu>0\) is an indicial-gap margin and \(e_t\) is the weighted
comparison with the preglued family.  For the declared preglued regulator
\(e_t=0\); taking \(\alpha=1/2\) makes every exponent positive.

The proof has four pieces: the tame first-order coefficient comparison on the
neck, the link-gap estimate for cutoff commutators, Rellich compactness on the
thick part, and an ALE blow-up contradiction.  The latter uses the already
proved vanishing of the ALE \(L^2\) kernel.  The same argument gives a uniform
gap on the complement of the glued wall kernel.  The resolvent identity and
Riesz formula then yield

\[
 \|P_tJ_t-J_tP_0\|
 \le C_{\gamma,\kappa}
 \bigl(e_t+t^{2-3\alpha}+t^{4-4\alpha}+t^{\alpha\nu}\bigr)
 \longrightarrow0.
\tag{6.2}
\]

Thus generalized norm-resolvent and Riesz-projector convergence are closed for
the preglued regulator, raywise and uniformly on every \(K_\kappa\).  An
optional exact/action-selected family inherits the result if and only if its
separately supplied tame error satisfies \(e_t\to0\).

---

## 7. Final dependency ledger

| Item | Result |
|---|---|
| \(E_6\)-Weyl ambiguity | Removed: cap-supported differences vanish on \(W\) |
| Colour-\(A_2\) Weyl unitary | Ruled out from the existing fibre action; possible only with a new metric isometry |
| Representative choice | Closed by the rigidity-compatible triple (2.2) |
| Full-transform uniqueness | Closed once the global clutching line is fixed |
| Full-transform rigidity | Closed throughout the effective \(U\oplus E_8(-1)\)-marked chamber by the fixed divisors (3.4) |
| Orbifold \(H^{0,1}\) and adjoint coercivity | Closed throughout that chamber by (3.5) and (4.1)--(4.4) |
| Local Kronheimer metric/connection scaling | Verified by (5.1)--(5.5) |
| Preglued regulator tameness | Verified for every fixed finite \(k\), uniformly on \(K_\kappa\) |
| Exact/action-selected global family tameness | Needs the comparison estimate (5.7) |
| Generalized resolvent convergence | Closed for the preglued regulator by the resolvent-smoothed graph defect (6.1) |
| Riesz-projector convergence | Closed for the preglued regulator by (6.2) |
| Uniformity through secondary FI walls | Not required and not proved; needs iterated gluing |

The three divisor calculations and the smooth preglued regulator theorem have
therefore succeeded.  The selected vacuum does not choose one marked complex
K3 point, but this does not affect coercivity: the rigidity proof is valid on
the whole effective marked chamber.  Only representative-dependent
wavefunctions and overlaps, and any optional exact/action-selected regulator,
retain further geometric dependence.

---

## Primary analytic references

- P. B. Kronheimer, *The construction of ALE spaces as hyper-Kähler
  quotients*, J. Differential Geom. **29** (1989), 665--683,
  DOI `10.4310/jdg/1214443066`.
- P. B. Kronheimer and H. Nakajima, *Yang--Mills instantons on ALE
  gravitational instantons*, Math. Ann. **288** (1990), 263--307,
  DOI `10.1007/BF01444534`.
- V. F. Majewski, *Dirac Operators on Orbifold Resolutions: Uniform Elliptic
  Theory*, arXiv:`2503.08395` (v2, 2025), especially Theorem 9.1,
  Definition 9.4 and Proposition 9.4.
