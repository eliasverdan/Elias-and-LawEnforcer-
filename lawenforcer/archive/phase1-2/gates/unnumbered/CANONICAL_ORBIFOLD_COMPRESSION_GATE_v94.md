# Canonical orbifold compression at the collapsed \(E_6\) wall

## Executive result

The singular-wall route is viable and removes the need to choose a physical
polarization **at the operator-definition stage**.  The construction is
canonical relative to the three coefficient lines on \(W\).  The subsequent
named-root audit shows that the current package specifies their norm,
character and Weyl orbit, but not three global representatives.  Thus the
wall construction removes \(C_{\mathrm{pol}}\), while leaving a smaller
coefficient-lift premise unless orbit-independence is proved.

Let

\[
 X_0=W\cup_M [B^4/T^*],
 \qquad M=S^3/T^*,
\]

be the partial-\(E_6\) orbifold completion selected by the cap/Wilson sector.
For each \(a\in\mathbb Z_3\), glue the fixed coefficient line on \(W\) to

\[
 [B^4\times\mathbb C_{\chi_a}/T^*]
\]

using its prescribed boundary character.  This defines a topological orbifold
line \(\mathcal E_{a,0}\) uniquely up to isomorphism once the coefficient line
on \(W\) is fixed.  For a fixed orbifold metric \(g_0\), choose the harmonic
unitary connection \(A_{a,0}\) in its orbifold Chern class.  On an orbifold K3,
\(b_1=0\), so this connection is unique up to unitary gauge.

The coupled coarse-space Dirac operator has conic normal form

\[
 D_{0,a}=c(dr)\left(
 \partial_r+\frac{3}{2r}+\frac1rB_{\chi_a}+O(1)
 \right).
\]

The round quotient spectrum satisfies

\[
 \operatorname{spec}B_{\chi_a}\cap(-1/2,1/2)=\varnothing.
\]

Consequently the minimal and maximal Dirac domains agree, the orbifold-smooth
realization is the unique self-adjoint realization of the doubled operator,
and it has compact resolvent.  Its kernel projector

\[
 P_{0,a}=\mathbf1_{\{0\}}(\mathscr B_{0,a})
\]

is therefore canonical relative to \((g_0,\mathcal E_{a,0})\).  Cutting at
\(M\) produces the intrinsic transmission domain, which avoids the unresolved
sign in the manuscript's named spectral APS convention.

The chamber-independence problem also has a precise modern analytic framework.
For a generic FI ray \(\eta\), resolve with a scaled Kronheimer ALE space
\(Y_\eta\) at

\[
 \boldsymbol\zeta=t^2\eta,
 \qquad t\downarrow0.
\]

Uniform Dirac gluing on orbifold resolutions reduces convergence to two model
operators: the canonical orbifold operator on \(X_0\) and the weighted Dirac
operator on \(Y_\eta\).  The audited ALE Weitzenbock argument already kills the
local \(L^2\) kernel and cokernel for the harmonic spin\({}^c\) connections.
Thus there is no local ALE obstruction space, provided the resolved line is
the McKay transform of \(\mathcal E_{a,0}\).

The follow-up gates close these obligations.  They select one
rigidity-compatible weight per sector, exhibit the corresponding fixed root
divisors, prove orbifold adjoint coercivity throughout their effective marked
chamber, verify the preglued Kronheimer--McKay family is tame, and prove its
resolvent-smoothed graph defect and Riesz-projector convergence.  Thus this
route replaces the physical premise \(C_{\mathrm{pol}}\) by the proved
analytic package \(C_{\mathrm{orb}}+C_{\mathrm{wall}}\).  Uniform convergence
through secondary FI walls is not claimed or needed.

---

## 1. The canonical wall datum

### 1.1 Orbifold completion

Use the stable cap/Wilson component to form

\[
 X_0=W\cup_M C_{E_6},
 \qquad
 C_{E_6}=[B^4/T^*].
\]

This is deliberately a **partial-\(E_6\)** completion.  A literal full
\(E_8\) contraction has binary-icosahedral isotropy and loses the
\(\mathbb Z_3\) character triple.  The singular theorem must not switch
between those two geometries.

Let \(g_0\) be the orbifold metric represented by the selected positive
three-plane \(\Sigma\), with one volume normalization.  Overall rescaling is
irrelevant to the zero-mode projector: the massless Dirac equation is
conformally covariant, and a constant scale does not change its kernel.

If the present vacuum theorem is not read as selecting one representative of
this orbifold metric, \(g_0\) must still be listed as part of
\(C_{\mathrm{orb}}\).  This is a metric-representative issue, not a
polarization or chamber issue.

### 1.2 Canonical topological orbifold lines

Let \(E_a^W\to W\) be the selected coefficient line, with

\[
 E_a^W|_M\simeq\ell_a,
 \qquad
 \ell_a=[S^3\times\mathbb C_{\chi_a}/T^*].
\]

On the cone chart put

\[
 E_a^C=[B^4\times\mathbb C_{\chi_a}/T^*].
\]

Choose a boundary isomorphism \(E_a^W|_M\simeq E_a^C|_M\) and define

\[
 \mathcal E_{a,0}=E_a^W\cup_M E_a^C.
\tag{1.1}
\]

### Proposition 1.1 (uniqueness of the clutching class)

Once \(E_a^W\) and the character \(\chi_a\) are fixed, (1.1) is unique up to
orbifold-line isomorphism.

#### Proof

Two boundary identifications differ by a gauge map \(M\to U(1)\).  Its
homotopy class lies in

\[
 [M,U(1)]\simeq H^1(M;\mathbb Z).
\]

Since \(H_1(S^3/T^*;\mathbb Z)\simeq\mathbb Z_3\),

\[
 H^1(M;\mathbb Z)
 \simeq\operatorname{Hom}(\mathbb Z_3,\mathbb Z)=0.
\]

The two clutching maps are homotopic; a constant phase is absorbed by an
automorphism of either piece. \(\square\)

This proves topological canonicity.  It does not assert that a previously
named algebraic resolution line is the McKay full transform of
\(\mathcal E_{a,0}\); that is a separate compatibility test needed for the
smooth regulator family.

### 1.3 Canonical harmonic connection

Let \(c_a^{\mathrm{orb}}=c_1^{\mathrm{orb}}(\mathcal E_{a,0})\).  Orbifold
Hodge theory supplies a unique harmonic curvature representative
\(F_{a,0}\) of \(2\pi i c_a^{\mathrm{orb}}\).  Gauge classes of unitary
connections on the fixed line with this curvature form a torsor for
\(H^1_{\mathrm{orb}}(X_0;\mathbb R/\mathbb Z)\), so vanishing of real
\(b_1\) alone would not exclude a finite flat ambiguity.

In the present completion the stronger integral statement follows from the
audited topology.  Orbifold van Kampen gives

\[
 H_1^{\mathrm{orb}}(X_0;\mathbb Z)\simeq H_1(W;\mathbb Z),
\]

because the orbifold ball has fundamental group \(T^*\) and is glued along
the identical boundary group.  Mayer--Vietoris for the smooth K3 completion
shows that \(H_1(W;\mathbb Z)\) is a quotient of
\(H_1(M;\mathbb Z)=\mathbb Z_3\).  The proved no-interior-\(\mathbb Z_3\)
theorem excludes the nonzero quotient, hence \(H_1(W;\mathbb Z)=0\).
Therefore

\[
 H^1_{\mathrm{orb}}(X_0;\mathbb R/\mathbb Z)=0,
\]

and

\[
 A_{a,0}\quad\text{is unique up to unitary gauge.}
\tag{1.2}
\]

Near the orbifold point, radial gauge gives

\[
 A_{a,0}=A_{\chi_a}+O(r),
\]

where \(A_{\chi_a}\) is the flat isotropy-character connection.  The
\(O(r)\) term contributes only \(O(1)\) to the Dirac operator and does not
alter its indicial roots.

If \(c_a^{\mathrm{orb}}\) is orthogonal to the positive three-plane, its
harmonic curvature is anti-self-dual.  It is then hyperholomorphic: for every
twistor complex structure it is of type \((1,1)\).  A complex structure may
therefore be used to compute the kernel without being selected as physical
input; the underlying Riemannian Dirac operator remains the same.

---

## 2. Canonical singular Dirac realization

Let

\[
 D^+_{0,a}:C_c^\infty(X_0^{\mathrm{reg}},S^+\otimes\mathcal E_{a,0})
 \longrightarrow
 C_c^\infty(X_0^{\mathrm{reg}},S^-\otimes\mathcal E_{a,0})
\]

use \((g_0,A_{a,0})\), and put

\[
 \mathscr B_{0,a}=
 \begin{pmatrix}
 0&D^-_{0,a}\\
 D^+_{0,a}&0
 \end{pmatrix}.
\]

### Proposition 2.1 (unique wall realization)

For each character sector:

1. \(\mathscr B_{0,a}\) is essentially self-adjoint on orbifold-smooth
   compactly supported spinors on the regular locus;
2. its closure has the orbifold-regular/minimal domain;
3. the closure has compact resolvent; and
4. its zero-mode projector \(P_{0,a}\) is a canonical finite-rank orthogonal
   projection.

#### Proof

After radial density normalization, the leading conic operator is

\[
 c(dr)\left(\partial_r+r^{-1}B_{\chi_a}\right).
\]

The character sector is a subrepresentation of the round \(S^3\) spinor
spectrum, so

\[
 \operatorname{spec}B_{\chi_a}
 \subset\{\pm(k+3/2):k\ge0\}.
\]

In particular there is no spectrum in \((-1/2,1/2)\).  The conic deficiency
space is therefore zero: minimal and maximal domains agree.  Lower-order
orbifold-smooth metric and connection terms preserve the indicial family.
Standard compact conic elliptic theory then gives compact resolvent.  The
spectral theorem supplies the finite-rank kernel projection. \(\square\)

This is the spectral-Witt mechanism.  It is consistent with the general
domain theorem of Hartmann--Lesch--Vertman and the Fuchs-operator theory of
Lesch.

### 2.2 Intrinsic transmission operator on \(W\)

Let \(C_{0,a}^\pm\) be the Calderon spaces of orbifold-regular solutions on
the cone piece.  Define

\[
 L_{\mathrm{tr},a}^+=J C_{0,a}^+,
\]

and define the negative boundary space as its Green annihilator.  Restriction
and regular harmonic extension give

\[
 \ker D_{0,a}^\pm
 \simeq
 \ker D_{W,a,\mathrm{tr/ad}}^\pm.
\tag{2.1}
\]

This is the canonical relative operator associated with the wall.  It is
independent of whether the manuscript names the outward-\(W\) or transported
cap-oriented tangential operator \(B\).  If the local metric and connection
are flattened radially, then

\[
 C_{0,a}^\pm=E_{<0}(B_{C,a}^\pm),
\]

and the transmission domain becomes an explicit spectral half-space.  For a
general harmonic connection, the intrinsic Calderon definition is the correct
one and remains canonical.

Thus the singular route should formulate the compression with
\(D_{W,a,\mathrm{tr}}\), not assume without proof that it equals the
manuscript's named outward-APS realization.

---

## 3. Smooth FI regulators

Choose a generic

\[
 \eta\in\delta^\perp\otimes\mathbb R^3
\]

and let \(Y_\eta\) be the corresponding Kronheimer ALE resolution of
\(\mathbb C^2/T^*\).  The smoothing scale is introduced by

\[
 \boldsymbol\zeta=t^2\eta.
\]

The power \(t^2\) is the geometric area scaling; the ALE metric itself is
inserted at length scale \(t\).  Glue a truncation of \(tY_\eta\) into the
orbifold and write

\[
 X_{t,\eta}\longrightarrow X_0.
\]

Resolve \(\mathcal E_{a,0}\) by the McKay/tautological line
\(\mathcal E_{a,t,\eta}\), equipped with the compatible harmonic connection.
Let \(\mathscr B_{t,\eta,a}\) be the resulting smooth doubled Dirac operator.

The word “compatible” is load-bearing.  An arbitrary integral lift of the
same boundary character can introduce exceptional degrees and local harmonic
spinors.  The smooth family must resolve the **fixed orbifold bundle**, rather
than choose a new line independently in each chamber.

---

## 4. The local ALE obstruction space

Uniform orbifold-resolution gluing does not compare only
\(\mathscr B_{t,\eta,a}\) and \(\mathscr B_{0,a}\).  It also contains the
weighted Dirac operator

\[
 \mathscr B^{\mathrm{ALE}}_{\eta,a}
\]

on \(Y_\eta\).  Any decaying ALE zero mode produces an additional approximate
kernel and can destroy projector convergence.

### Proposition 4.1 (local ALE obstruction vanishes)

For the audited harmonic spin\({}^c\) connection on an \(E_6\) ALE space,
and for the \(L^2\)/APS weight lying between adjacent indicial roots,

\[
 \ker_{L^2}D^{+,\mathrm{ALE}}_{\eta,a}=0,
 \qquad
 \operatorname{coker}_{L^2}D^{+,\mathrm{ALE}}_{\eta,a}=0.
\tag{4.1}
\]

This holds for every generic FI chamber, provided the coefficient connection
is the harmonic McKay resolution of the same orbifold character.

#### Proof

The ALE metric is scalar-flat hyperkahler.  In the cap orientation the
intersection form is negative definite, so the harmonic determinant
curvature has vanishing self-dual part.  The Weitzenbock identity reduces the
relevant positive-chiral square to the connection Laplacian.  An \(L^2\)
harmonic spinor is parallel, hence has constant norm, and must vanish on the
infinite-volume ALE space.  The audited ALE/APS index is zero, and the link
has no zero mode, so the opposite obstruction space also vanishes.  The
argument uses only hyperkahlerity, negative definiteness, the harmonic
connection and the asymptotic character; it does not choose an FI chamber.
\(\square\)

Equation (4.1) is the crucial positive result.  It says that topology created
by resolving the orbifold point does not add a localized vectorlike pair in
the audited coefficient sector.

For a fully uniform statement in \(\eta\), one must still control constants.
They are uniform on normalized ray sets

\[
 K_\kappa={\eta:|\eta|=1,
 \operatorname{dist}(\eta,\mathcal W)\ge\kappa\},
 \qquad\kappa>0,
\tag{4.2}
\]

where \(\mathcal W\) is the union of secondary root walls.  Uniformity over
all generic rays with no positive \(\kappa\) cannot be inferred: approaching
a secondary wall produces another degeneration and requires an iterated
gluing analysis.

---

## 5. Conditional chamber-independent wall theorem

The recent uniform elliptic theory for Dirac operators on orbifold
resolutions applies precisely to an isolated type-A orbifold stratum: a local
model \(\mathbb R^4/\Gamma\) with \(\Gamma\) acting freely away from the
origin.  The binary tetrahedral \(E_6\) point satisfies this hypothesis.

### Theorem 5.1 (raywise wall-limit theorem)

Fix \(a\in\mathbb Z_3\).  Assume:

1. **Canonical wall data.**  \((X_0,g_0,\mathcal E_{a,0},A_{a,0})\) are as in
   Sections 1--2.
2. **Compatible resolution.**  For every fixed generic \(\eta\), the family
   \((X_{t,\eta},\mathcal E_{a,t,\eta},A_{a,t,\eta})\) is a sufficiently tame
   orbifold resolution of that Dirac bundle.
3. **No local obstruction.**  The weight is chosen in the link gap and
   Proposition 4.1 applies.
4. **Wall adjoint vanishing.**
   \[
    \ker(D^+_{0,a})^*=0.
   \tag{5.1}
   \]
5. **Hilbert-space comparison.**  The extension/collapse maps in the uniform
   gluing construction are upgraded from the adapted weighted estimates to
   quasi-unitary maps \(J_{t,\eta}\) satisfying generalized resolvent
   convergence.

Then for every fixed generic ray \(\eta\), and all sufficiently small \(t\),

\[
 \dim\ker D^+_{t,\eta,a}=1,
 \qquad
 \operatorname{coker}D^+_{t,\eta,a}=0,
\tag{5.2}
\]

and

\[
 \left\|
 (\mathscr B_{t,\eta,a}-i)^{-1}J_{t,\eta}
 -J_{t,\eta}(\mathscr B_{0,a}-i)^{-1}
 \right\|\longrightarrow0.
\tag{5.3}
\]

If \(\gamma\) is a small circle enclosing only zero in the wall spectrum,
then

\[
 P_{t,\eta,a}J_{t,\eta}-J_{t,\eta}P_{0,a}
 =\frac{1}{2\pi i}\int_\gamma
 \left[(z-\mathscr B_{t,\eta,a})^{-1}J_{t,\eta}
 -J_{t,\eta}(z-\mathscr B_{0,a})^{-1}\right]dz
 \longrightarrow0.
\tag{5.4}
\]

The limiting projector is therefore \(P_{0,a}\) for every chamber.  After the
single global convention exchanging \(\chi_1\) and \(\chi_2\) under character
inversion, it is chamber independent.

#### Proof boundary

The uniform linear-gluing theorem gives an exact sequence relating the smooth
kernel/cokernel to the orbifold and ALE model kernel/cokernel, together with a
uniform right inverse when the obstruction map vanishes.  Proposition 4.1
removes the ALE terms; (5.1) removes the orbifold cokernel, so the obstruction
target is zero and the smooth kernel is the orbifold kernel.  The index-one
identity gives (5.2).

The resolvent-smoothed \(L^2\) comparison is proved in
'VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md', Proposition 4.1 and Theorem 5.2.
It combines the weighted estimate with the link gap, Rellich compactness on
the thick part and the absence of ALE concentration.  Notice that this uses
resolvent-smoothed identification maps; raw \(L^2\) quasi-unitarity would be
false for sections concentrating at the collapsing tip.  Equations
(5.3)--(5.4) now follow. \(\square\)

### 5.2 What “chamber independent” can honestly mean

There are three distinct statements:

1. **Raywise:** every fixed generic \(\eta\) has the same wall limit.  This is
   the claim of Theorem 5.1.
2. **Uniform away from walls:** convergence is uniform for
   \(\eta\in K_\kappa\).  This follows once the tame constants and the ALE
   inverse are uniform on the compact set (4.2).
3. **Uniform across secondary walls:** take the supremum over every generic
   unit \(\eta\).  This is not supplied by one-level gluing and should not be
   claimed; it requires an iterated orbifold-resolution theorem.

Raywise independence is already sufficient to remove a physical polarization:
the ray can be an arbitrary regulator because all fixed rays converge to the
same \(P_0\).  Uniformity away from walls is desirable for quantitative error
bounds.  The third statement is stronger than the compression theorem needs.

---

## 6. The remaining adjoint-coercivity problem

The singular route has now produced the actual operator to which coercivity
must be applied:

\[
 A_{0,a}=D^+_{0,a},
 \qquad
 \operatorname{Dom}A_{0,a}=\operatorname{Dom}_{\min}
 =\operatorname{Dom}_{\max}.
\]

Because the orbifold is compact and the realization has compact resolvent,

\[
 \ker A_{0,a}^*=0
\]

is equivalent to the existence of \(\varepsilon_{0,a}>0\) with

\[
 \|A_{0,a}^*\phi\|^2
 \ge\varepsilon_{0,a}\|\phi\|^2.
\tag{6.1}
\]

There are two viable attacks.

### Route O1: hyperholomorphic Dolbeault calculation

If the harmonic curvature is anti-self-dual, choose any twistor complex
structure \(I\).  The connection is then Chern and

\[
 \ker A_{0,a}^*
 \simeq H^{0,1}_{\mathrm{orb}}(X_{0,I},\mathcal E_{a,0}).
\]

The choice of \(I\) is auxiliary: the Riemannian operator and its kernel do
not change.  It is enough to identify the named orbifold line with a reflexive
root sheaf whose McKay full transform is rigid and \(\pi\)-nef.  The existing
orbifold-root theorem then gives

\[
 H^{0,1}_{\mathrm{orb}}=0.
\]

The unresolved input is no longer a polarization.  It is the global
identification/rigidity statement for the three named topological orbifold
lines.  Root norm and boundary character alone do not prove it.

### Route O2: direct orbifold Weitzenbock estimate

Work with \((g_0,A_{a,0})\) directly and establish

\[
 \|A_{0,a}^*\phi\|^2
 =\|\nabla_{A_{a,0}}\phi\|^2
 +\langle\mathcal R_{0,a}\phi,\phi\rangle
 \ge\varepsilon_{0,a}\|\phi\|^2.
\]

This requires a certified lower bound for the connection Laplacian and the
negative part of the curvature endomorphism.  It avoids algebraic effectivity
but is quantitatively harder.

Route O1 remains the fastest because most of its sheaf-theoretic vanishing
theorem is already present.  Its next exact test is:

\[
 \boxed{
 \text{Are the three clutching lines }\mathcal E_{a,0}
 \text{ the rigid McKay root sheaves used in the vanishing theorem?}}
\tag{6.2}
\]

### 6.3 Result of the coefficient-identification test

The existing `named_root_chamber_audit.md` answers (6.2) negatively at the
present theorem level—not because the local McKay classes are wrong, but
because the global objects are under-specified.

What is proved is:

\[
 \begin{array}{c|c}
 \text{datum}&\text{status}\\ \hline
 u_a^2=-2&\text{fixed}\\
 [u_a]_{E_6^*/E_6}=a&\text{fixed}\\
 u_0,u_1,u_2\text{ Weyl orbits}&\text{fixed}\\
 \text{one simultaneous }(0,e_+,e_-)\text{ triple}&\text{exists explicitly}\\
 \text{three named global representatives}&\text{not selected}\\
 \text{rigid effectivity of those representatives}&\text{not proved}.
 \end{array}
\]

The explicit simultaneous lattice triple proves that there is no finite
McKay obstruction.  It does not determine the restrictions \(E_a^W\) used in
(1.1), because tensoring by a global class trivial in the local discriminant
group can preserve the boundary character while changing cohomology.

Therefore Route O1 currently stops at the exact premise

> **\(C_{\mathrm{root}}\): global coefficient-lift premise.**  Choose the
> simultaneous McKay-normalized representatives as the three coefficient
> lines on \(W\) and prove their full transforms are rigid, or prove that all
> representatives in the selected Weyl orbits give unitarily equivalent wall
> operators with the same adjoint kernel.

This is strictly less geometric input than a polarization: it chooses three
orbifold coefficient classes, not a complex/Kahler direction or FI chamber.
It is nevertheless genuine input until a Weyl-equivariant independence
theorem removes it.

There are now two precise next attacks:

1. **Representative route.**  Adopt the explicit simultaneous
   \((0,e_+,e_-)\) triple from the audit, construct the corresponding
   reflexive sheaves, and compute rigidity.
2. **Orbit route.**  Prove that the residual \(E_6\) Weyl action at
   \(\boldsymbol\zeta=0\) lifts to unitary equivalences of the global
   clutching Dirac operators and preserves the Green adjoint domain.  If so,
   the orbit-level vacuum data are sufficient and \(C_{\mathrm{root}}\) is
   auxiliary.

The orbit route is conceptually preferable, but it is not implied by lattice
Weyl equivalence alone: a lattice reflection must be realized on the fixed
orbifold metric, line and connection.

### 6.4 The \(E_6\)-Weyl ambiguity disappears after contraction

There is a stronger topological simplification specific to the wall operator.
Let

\[
 i_W:W\hookrightarrow\overline X_{\mathrm{idx}}
\]

and let \(R_{E_6}\subset H^2(\overline X_{\mathrm{idx}};\mathbb Z)\) be the
root lattice carried by the cap.  Every \(r\in R_{E_6}\) is represented by a
class supported in the cap, hence

\[
 i_W^*r=0.
\tag{6.3}
\]

For a root reflection,

\[
 s_r(u)=u+(u\cdot r)r,
\]

so (6.3) gives

\[
 i_W^*s_r(u)=i_W^*u.
\]

Since \(W(E_6)\) is generated by these reflections, all representatives in
one \(E_6\)-Weyl orbit restrict to the same topological coefficient line on
\(W\).  Their discriminant character is also unchanged.  Proposition 1.1
therefore gives:

### Proposition 6.1 (wall operator is \(E_6\)-Weyl independent)

If \(u' = wu\) with \(w\in W(E_6)\), the orbifold clutching lines defined by
\(u\) and \(u'\) are isomorphic.  With the harmonic normalization, their
connections are gauge equivalent and their wall Dirac operators are unitarily
equivalent.

Thus no choice of an \(E_6\) Weyl chamber or dominant lift belongs in the
physical input ledger of the wall theory.  The \(\pi\)-nef McKay full
transform can be chosen canonically on a smooth resolution as a proof/regulator
normalization.

The remaining orbit ambiguity is the complementary \(A_2\) weight.  The
sector inventory contains

\[
 (\mathbf{27},\mathbf3),
 \qquad
 (\overline{\mathbf{27}},\overline{\mathbf3}),
\]

so quotienting by \(W(E_6)\) still leaves the three weights in the colour
\(A_2\) Weyl orbit.  These classes need not have identical restrictions to
\(W\).  They define unitarily equivalent wall operators if the colour Weyl
action is implemented by the existing gauge action on the coefficient bundle;
that implementation must be written, not inferred from the lattice orbit.

Accordingly \(C_{\mathrm{root}}\) can be sharpened to two obligations:

1. prove colour-\(A_2\) Weyl equivariance of the global coefficient operator,
   or choose one weight per sector; and
2. prove rigidity of the unique McKay full transform of the resulting
   orbifold clutching line.

This is a genuine reduction: the six-dimensional \(E_6\) chamber and its
effective-root orientation have disappeared from the operator data.

---

## 7. Revised compression hypotheses

Replace the smooth premise \(C_{\mathrm{pol}}\) by:

> **\(C_{\mathrm{orb}}\): canonical wall operator.**  The partial-\(E_6\)
> orbifold completion \(X_0\), its selected orbifold metric \(g_0\), the
> clutching lines \(\mathcal E_{a,0}\), their harmonic connections, and the
> unique minimal Dirac domains are fixed as in Sections 1--2.

Until the remaining colour-orbit independence is proved,
\(C_{\mathrm{orb}}\) includes the sharpened \(C_{\mathrm{root}}\): one
complementary \(A_2\) weight per sector (or its unitary gauge quotient) and
rigidity of the associated McKay full transform.  No \(E_6\)-Weyl chamber is
required.

and, only if smooth regulators are used, add:

> **\(C_{\mathrm{wall}}\): chamber-independent regulator theorem.**  Every
> fixed generic McKay-compatible FI resolution is tame, has zero ALE
> obstruction space, and its zero-mode projector converges to \(P_0\) as in
> (5.4).

The fixed-wall compression theorem itself needs \(C_{\mathrm{orb}}\) and
orbifold adjoint vanishing.  It does **not** logically require
\(C_{\mathrm{wall}}\); the latter proves that smooth resolutions are harmless
regulators and connects the wall theorem back to ordinary smooth geometry.

The status is:

| Obligation | Status after this gate |
|---|---|
| Local orbifold coefficient line | Closed canonically from \(\chi_a\) |
| Global topological orbifold line | Closed relative to a fixed line on \(W\), by clutching; the source fixes only its orbit/character, not a named lift |
| Harmonic connection | Canonical up to gauge once \(g_0\) and the orbifold class are fixed |
| Singular Dirac domain | Closed by the link spectral gap |
| Compact resolvent/kernel projector | Closed |
| Intrinsic relative transmission domain | Closed; sign independent |
| Local ALE obstruction space | Zero for the audited harmonic McKay connection |
| \(E_6\)-Weyl representative | Removed from the wall data: cap-supported differences restrict trivially to \(W\) |
| Complementary \(A_2\) weight | Closed by choosing the rigidity-compatible triple (2.2) in `ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md`; the existing fibre-colour action cannot change the global Chern class and hence does not supply the alternative unitary quotient |
| Canonical full transform is rigid | Closed throughout the effective \(U\oplus E_8(-1)\)-marked chamber: the three full transforms are fixed root divisors |
| Orbifold adjoint coercivity | Closed throughout that chamber by the exact \(H^1=0\) calculation, Leray/McKay vanishing and Dolbeault identification |
| Tameness of the actual FI family | Local Kronheimer--McKay and cutoff-preglued regulator verified tame; an exact/action-selected global family still needs the weighted comparison estimate (5.7) of the new gate |
| Generalized norm-resolvent/projector convergence | Closed for the cutoff-preglued regulator by the resolvent-smoothed graph defect |
| Raywise chamber-independent theorem | Closed; uniform also on every \(K_\kappa\) away from secondary walls |

---

## 8. Completed work programme

1. **Coefficient quotient.**  Use Proposition 6.1 to quotient the explicit
   simultaneous triple by \(W(E_6)\), then prove that the remaining colour
   \(A_2\) Weyl orbit is implemented unitarily, or choose one weight per
   sector.
2. **Rigidity test.**  For those exact lifts, prove or disprove
   \[
    h^0(E_a)+h^0(E_a^{-1})=1
   \]
   for those exact transforms.  A positive result closes (6.1).
3. **Tame-family certificate.**  Write the gluing metric and harmonic
   connection at \(\boldsymbol\zeta=t^2\eta\), and verify the weighted error
   estimates in the orbifold-resolution theorem.
4. **Projector upgrade.**  Construct \(J_{t,\eta}\), prove no mass
   concentration in the ALE region using Proposition 4.1, and derive (5.3).
5. **Compression.**  Use
   \(P_0=\bigoplus_a\mathbf1_{\{0\}}(\mathscr B_{0,a})\) in the fixed-wall
   compression theorem.

Items 1--4 are complete by the representative branch, fixed-divisor
calculation and the tame Riesz theorem.  Item 5 is the resulting fixed-wall
compression input.

### 8.1 Outcome of this work programme

`ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md` carries out the analytic
programme, and `ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md` completes
its remaining divisor calculation.
It proves the topological obstruction to deriving a global colour-Weyl
intertwiner from the fibre/Wilson action and therefore takes the permitted
representative branch, selecting one explicit weight in each sector.  The
follow-up exact \(E_8\) chamber search supplies a marked K3 on which the three
lines are the fixed divisors \(C_7\), \(C_7+C_8\), and
\(2C_1+2C_2+C_4+C_5+2C_6+C_7+2C_8\).  It proves \(H^1=0\) and therefore
 orbifold adjoint coercivity throughout the effective marked chamber.  The
companion marking/Riesz gate proves that the coordinate marking is only a
representative modulo the vacuum's lattice/Weyl quotient, while no unique
complex K3 point is dynamically selected.  That continuous non-uniqueness does
not affect coercivity.  It also closes generalized resolvent and projector
convergence for the preglued regulator.  Only an optional exact rather than
preglued smooth family retains the separate weighted comparison obligation.

---

## 9. Sources

### Local package

- `interface_work/proof_round6/cone_aps_domain_match.md` proves the link-gap,
  unique regular domain, intrinsic transmission theorem and kernel
  correspondence.
- `interface_work/proof_round6/conformal_kernel_transfer.md` proves that an
  orbifold Kähler kernel calculation transfers exactly to a conformally
  productized transmission operator when the same connection is held fixed.
- `interface_work/proof_round6/orbifold_root_line_vanishing.md` constructs the
  orbifold/reflexive lines and proves conditional \(H^{0,1}\)-vanishing for
  rigid \(\pi\)-nef McKay full transforms.
- `interface_work/proof_round6/named_root_chamber_audit.md` proves the local
  orbit dictionary and one simultaneous \((0,e_+,e_-)\) triple, while
  identifying the missing global representative/rigidity statement.
- `sm_from_lorentzian_metrics_standalone_clean.tex:6585-6622` proves ALE cap
  kernel/cokernel vanishing by the scalar-flat/ASD Weitzenbock argument.
- `Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md` identifies the selected period
  with the common FI origin.

### External analytic framework

- [Majewski, *Dirac Operators on Orbifold Resolutions: Uniform Elliptic
  Theory*](https://arxiv.org/abs/2503.08395), especially Theorem 9.1, gives
  the uniform linear-gluing exact sequence and bounded right inverses for tame
  type-A orbifold resolutions.
- [Hartmann--Lesch--Vertman, *On the domain of Dirac and Laplace type operators
  on stratified spaces*](https://arxiv.org/abs/1709.01636) proves essential
  self-adjointness under the spectral-Witt condition.
- [Lesch, *Differential operators of Fuchs type, conical singularities, and
  asymptotic methods*](https://arxiv.org/abs/dg-ga/9607005) supplies the
  general conic Fredholm/domain framework.

## Final verdict

\[
 \boxed{C_{\mathrm{pol}}\text{ is not needed to define the wall operator.}}
\]

The collapsed \(E_6\) datum defines a canonical orbifold Dirac operator and
finite kernel projector once the selected global coefficient lifts are fixed,
without choosing a polarization.  The representative branch fixes those
lifts, their full transforms are rigid throughout the effective marked
chamber, and orbifold adjoint coercivity follows.  The tame preglued
Kronheimer--McKay regulators converge to this projector for every fixed
generic FI ray and uniformly away from secondary walls.  Therefore neither a
physical polarization nor a canonically selected complex K3 point is needed
for the compression rank theorem.
