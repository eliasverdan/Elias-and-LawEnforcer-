# The actual-kernel theorem for the Wilson complement

## Executive verdict

For each character sector the present construction proves

\[
 \operatorname{ind}D^+_{W,a,\mathrm{APS}}=1.
\]

It therefore proves the existence of at least one positive-chiral zero
mode.  It does **not** yet prove

\[
 \operatorname{coker}D^+_{W,a,\mathrm{APS}}=0
 \quad\text{or}\quad
 \dim\ker D^+_{W,a,\mathrm{APS}}=1.
\]

The obstruction is now precise.

1. The existing data fix the topology, determinant class, boundary
   character, tangential spectrum and index, but do not select one smooth
   product-type metric and one determinant connection on \(W\).
2. The period condition used to select the \(E_6\) sector is the collapsed
   ADE wall.  At that wall there is no smooth resolved Kähler metric to
   which an ordinary Kodaira or smooth Dirac argument can simply be
   applied.
3. The cap Weitzenböck theorem acts on the other piece, in the other
   chirality, and uses noncompact \(L^2\) decay.  None of those three
   features transfers to the adjoint problem on compact \(W\).
4. Closed-K3 surjectivity, even if established in a chosen smooth chamber,
   does not by itself imply relative APS surjectivity.  The missing datum is
   a zero-energy Calderón/scattering transversality statement.

There is nevertheless a useful positive result.  In the affine space of
unitary coefficient-line connections which are fixed on the collar, the
connections for which the adjoint APS kernel vanishes form an open residual
set, subject to the standard Sard--Smale setup.  Thus actual
multiplicity-one representatives should exist abundantly.  This does not
settle the physical theorem because the spectral-action construction
selects a special harmonic/Chern representative; it has not proved that
this selected representative lies in the regular set.

There is also one sharper singular-limit route, but it contains two operators.
On the **exact** flat orbifold cone \(B^4/T^*\), separation of variables makes
the cone Cauchy space an exact spectral half-space; a radial warped
interpolation reaches a product seam without mixing its link modes.  On a
separate compact Kähler \(E_6\) orbifold, a reflexive full transform defines
an orbifold line and its \(H^{0,1}\) vanishes when the root is rigid and
\(\pi\)-nef.  That computes \((1,0)\) for the Kähler Dolbeault--Dirac
operator, not automatically for the generally non-Kähler radially
productized cone operator.  A uniform no-crossing/coercivity theorem between
them is still required.  The explicit lattice enumeration proves that one
common chamber with \(0,e_+,e_-\) representatives exists, but the named
global roots, rigid effectivity, and partial-\(E_6\) geometry remain
unselected.  The orientation calculation then adds a final domain issue: the
cone half is opposite to named APS under the standard outward-\(W\)
convention and equal only in the cap-oriented convention.

The exact theorem still required is one of the equivalent statements

\[
 \ker D^-_{W,a,\mathrm{ad}}=0,
 \qquad
 \lambda_1(D^+_{W,a}D^-_{W,a,\mathrm{ad}})>0,
 \qquad
 \Lambda^-_{W,a}\cap L^-_{\mathrm{APS},a}=0.
\]

No further index arithmetic can replace this analytic input.

---

## 1. Exact geometric and coefficient data

### 1.1 The two pieces

The compact index completion is a K3-type spin\(^{c}\) four-manifold

\[
 \overline X_{\mathrm{idx}}
 =
 W\cup_M P_{E_6},
 \qquad
 M=S^3/T^*.
\]

Here:

- \(P_{E_6}\) is the negative-definite \(E_6\) plumbing, equivalently a
  compact truncation of its ALE hyper-Kähler completion;
- \(W=\overline{\overline X_{\mathrm{idx}}\setminus P_{E_6}}\);
- \(\partial P_{E_6}=M\) and \(\partial W=-M\);
- \(T^*/Q_8\simeq\mathbb Z_3\), and the canonical boundary cover is
  \(S^3/Q_8\to S^3/T^*\).

This compact index completion is not identified with the physical
Lorentzian four-manifold.

### 1.2 Coefficient line versus determinant line

Use the coefficient-line convention.  Let \(E_a\) be the line by which a
spin structure is twisted and write

\[
 c_1(E_a)=u_a,\qquad u_a^2=-2.
\]

The spin\(^{c}\) determinant line is

\[
 L_a=E_a^2,\qquad c_1(L_a)=c_a=2u_a,\qquad c_a^2=-8.
\]

On \(M\), the coefficient line is one of the flat character lines

\[
 E_a|_M\simeq\ell_a,\qquad
 \chi_a(g)=\omega^a,\qquad a\in\mathbb Z_3.
\]

If instead sectors are labelled by the determinant line, then
\(L_a|_M\simeq\ell_{2a}\).  Since multiplication by two is inversion in
\(\mathbb Z_3\), the two labellings differ only by \(a\mapsto-a\).
This convention change does not affect any kernel or cokernel statement.

The selected classes have distinct boundary discriminant images and all
satisfy \(u_a^2=-2\).  A class and a boundary restriction do not determine
a Hermitian metric or unitary connection on \(E_a\).

### 1.3 Boundary spectrum

For the round metric on \(M\) and the flat character connections, the
tangential operators \(B_a\) obey

\[
 \ker B_a=0,
\]

and

\[
 \eta(B_0)=\frac{167}{144},
 \qquad
 \eta(B_1)=\eta(B_2)=-\frac{25}{144},
 \qquad
 \rho(B_{1,2},B_0)=-\frac43.
\]

Thus the APS domains are Fredholm without a convention for boundary zero
modes.  The round spectrum also supplies a positive boundary gap.  Its
existence controls the collar and the variation of APS projectors; it does
not control a harmonic spinor supported in the interior of \(W\).

### 1.4 Cap and index data

For the ALE hyper-Kähler cap with its audited spin\(^{c}\) structures,

\[
 \ker D^+_{P,a,\mathrm{APS}}
 =
 \operatorname{coker}D^+_{P,a,\mathrm{APS}}
 =0.
\]

For each closed K3 root sector,

\[
 \operatorname{ind}D^+_{\overline X_{\mathrm{idx}},a}
 =
 \frac{c_a^2-\sigma(K3)}8
 =
 \frac{-8+16}{8}
 =1.
\]

Because the boundary operator is invertible and the cap index is zero, APS
index gluing gives

\[
 \boxed{\operatorname{ind}D^+_{W,a,\mathrm{APS}}=1.}
\]

This is index localization.  It is not kernel localization.

---

## 2. The definite operator that must be selected

To speak of the unperturbed operator rather than its topological class, one
must choose:

1. a smooth representative \(W\) with a product collar;
2. a product-type Riemannian metric \(g_W\);
3. a Hermitian line \(E_a\) in the selected topological class;
4. a unitary connection \(A_a\), equal to the audited flat connection on
   the collar;
5. an outward-normal and boundary-orientation convention;
6. a smooth resolution/polarization, or a specified orbifold/singular
   Fredholm extension at the collapsed wall.

For such a choice the collar form is

\[
 D^+_{W,a}
 =
 c(\nu)(\partial_r+B_a)
\]

after the harmless convention-dependent identification of the two boundary
chiral bundles.  The APS realization used in the source is

\[
 A_a^{+}:=
 D^+_{W,a,\mathrm{APS}}:
 \operatorname{Dom}A_a^+\longrightarrow L^2(W,S^-_{\mathfrak s_a}),
\]

\[
 \operatorname{Dom}A_a^+
 =
 \left\{
 \psi\in H^1(W,S^+_{\mathfrak s_a}):
 P_{\ge0}(B_a)\gamma\psi=0
 \right\}.
\]

Put

\[
 L^+_{\mathrm{APS},a}
 :=
 \ker P_{\ge0}(B_a).
\]

The present package specifies a class of compatible choices of
\((g_W,A_a)\), not a displayed representative.  Selection of a stable
cap/Wilson component is not uniqueness of all continuous metric,
resolution and connection data.

---

## 3. The adjoint problem, without a sign guess

The Green formula is

\[
 \langle D^+_{W,a}\psi,\phi\rangle_W
 -
 \langle\psi,D^-_{W,a}\phi\rangle_W
 =
 \langle c(\nu)\gamma\psi,\gamma\phi\rangle_M
\]

up to the single global sign fixed by the chosen outward-normal convention.
Define the Green annihilator

\[
 L^-_{\mathrm{ad},a}
 :=
 \left\{
 y\in H^{1/2}(M,S^-|_M):
 \langle c(\nu)x,y\rangle_M=0
 \text{ for all }x\in L^+_{\mathrm{APS},a}
 \right\}.
\]

Then the Hilbert-space adjoint is exactly

\[
 (A_a^+)^*
 =
 A^-_{a,\mathrm{ad}}
 :=
 D^-_{W,a}
\]

with

\[
 \operatorname{Dom}A^-_{a,\mathrm{ad}}
 =
 \left\{
 \phi\in H^1(W,S^-_{\mathfrak s_a}):
 \gamma\phi\in L^-_{\mathrm{ad},a}
 \right\}.
\]

Because \(\ker B_a=0\), this Green-annihilator condition can be rewritten
as the strict complementary APS spectral projector once the normal and
transport conventions have been fixed.  The Green-annihilator formula is
preferable in a theorem statement because it cannot acquire an erroneous
sign when the orientation of \(M=\partial P=-\partial W\) is reversed.

Fredholm duality gives

\[
 \boxed{
 \operatorname{coker}D^+_{W,a,\mathrm{APS}}
 \simeq
 \ker A^-_{a,\mathrm{ad}}.}
\]

Consequently the exact dimension ledger is

\[
 \boxed{
 \bigl(\dim\ker A_a^+,\dim\operatorname{coker}A_a^+\bigr)
 =
 (1+r_a,r_a),\qquad
 r_a:=\dim\ker A^-_{a,\mathrm{ad}}\ge0.}
\]

The current theorem is \(r_a\ge0\), not \(r_a=0\).

---

## 4. Exact actual-kernel equivalence theorem

### Theorem 4.1

Fix one smooth product-type problem as in Section 2 and assume
\(\ker B_a=0\).  Let \(\Lambda^-_{W,a}\) be the negative-chiral Calderón
space, i.e. the boundary traces of solutions of \(D^-_{W,a}\phi=0\).
The following are equivalent:

1. \(\operatorname{coker}A_a^+=0\);
2. \(\ker A^-_{a,\mathrm{ad}}=0\);
3. the nonnegative second-order realization
   \[
    L^-_a=A_a^+A^-_{a,\mathrm{ad}}
   \]
   has \(\lambda_1(L^-_a)>0\);
4. there is an \(\varepsilon_a>0\) such that
   \[
    \|A^-_{a,\mathrm{ad}}\phi\|_{L^2}^2
    \ge
    \varepsilon_a\|\phi\|_{L^2}^2
   \]
   for every \(\phi\in\operatorname{Dom}A^-_{a,\mathrm{ad}}\);
5. the zero-energy Cauchy data are transverse to the adjoint APS space:
   \[
    \Lambda^-_{W,a}\cap L^-_{\mathrm{ad},a}=\{0\}.
   \]

If these statements hold, then the already established index gives

\[
 \boxed{
 \dim\ker D^+_{W,a,\mathrm{APS}}=1,\qquad
 \operatorname{coker}D^+_{W,a,\mathrm{APS}}=0.}
\]

### Proof

Items 1 and 2 are equivalent by Hilbert-space adjoint duality.  The compact
APS realization of \(L^-_a\) has discrete nonnegative spectrum and

\[
 \ker L^-_a=\ker A^-_{a,\mathrm{ad}},
\]

which proves \(2\Leftrightarrow3\).  The Rayleigh characterization of the
first eigenvalue proves \(3\Leftrightarrow4\).  Boundary trace and the
Poisson operator identify adjoint harmonic spinors with

\[
 \Lambda^-_{W,a}\cap L^-_{\mathrm{ad},a},
\]

giving \(2\Leftrightarrow5\).  Finally,

\[
 1=\operatorname{ind}A_a^+
 =\dim\ker A_a^+-\dim\ker A^-_{a,\mathrm{ad}}
\]

gives the displayed one-dimensional kernel. \(\square\)

For the three sectors, separate estimates imply a uniform estimate by
taking

\[
 \varepsilon=\min_{a=0,1,2}\varepsilon_a>0.
\]

---

## 5. Lichnerowicz--Weitzenböck route

For a fixed smooth representative the negative-chiral formula is, up to
the standard normalization of the determinant curvature,

\[
 A_a^+A^-_{a,\mathrm{ad}}
 =
 \nabla_{A_a}^*\nabla_{A_a}
 \frac{s_{g_W}}4
 \frac12\rho(F^-_{A_a}).
\]

After integration by parts on the adjoint APS domain,

\[
\begin{split}
 \|A^-_{a,\mathrm{ad}}\phi\|^2
 &=
 \|\nabla_{A_a}\phi\|^2\\
 &\quad+
 \int_W
 \left\langle
 \left(
 \frac{s_{g_W}}4+\frac12\rho(F^-_{A_a})
 \right)\phi,\phi
 \right\rangle\\
 &\quad+
 \mathfrak b_{\mathrm{APS},a}(\gamma\phi).
\end{split}
\]

Here \(\mathfrak b_{\mathrm{APS},a}\) is the boundary quadratic form with
the sign fixed by the Green convention of Section 3.

### 5.1 A sufficient numerical theorem

It would suffice to establish

\[
\begin{split}
 &\|\nabla_{A_a}\phi\|^2
 +
 \int_W
 \left\langle
 \left(
 \frac{s_{g_W}}4+\frac12\rho(F^-_{A_a})
 \right)\phi,\phi
 \right\rangle\\
 &\hspace{35mm}
 +
 \mathfrak b_{\mathrm{APS},a}(\gamma\phi)
 \ge
 \varepsilon_a\|\phi\|^2
\end{split}
\]

for every adjoint-domain spinor.  A cruder but usable route would be:

1. obtain a lower bound \(\mu_a\) for the connection-Laplacian plus
   boundary form;
2. obtain
   \[
    \left\|
    \left(
    \frac{s_{g_W}}4+\frac12\rho(F^-_{A_a})
    \right)_-
    \right\|_{L^\infty}
    \le\kappa_a;
   \]
3. prove \(\mu_a>\kappa_a\).

No values of \(\mu_a\) or \(\kappa_a\) have been computed in the current
package.

### 5.2 Why the cap proof does not transfer

The cap theorem uses:

- the positive-chiral formula \(D^-D^+\);
- scalar curvature \(s=0\);
- \(F^+=0\) on the negative-definite ALE cap;
- noncompact \(L^2\) decay, which excludes a nonzero parallel spinor.

The Wilson cokernel instead uses:

- the negative-chiral formula \(D^+D^-\);
- \(F^-_{A_a}\), not \(F^+_{A_a}\);
- a compact manifold with boundary, on which a parallel spinor is \(L^2\);
- a metric and connection not explicitly selected by the cap theorem.

For a nonzero real anti-self-dual two-form, its Clifford action on the
rank-two negative spinor bundle is traceless.  Pointwise it has eigenvalues
of opposite sign.  Thus the selected root curvature does not itself give a
positive zeroth-order endomorphism on \(S^-\).  If the smooth metric were
scalar-flat, no scalar-curvature term would dominate that negative
eigenvalue.

The boundary gap also cannot repair the missing interior estimate by
itself: test spinors compactly supported away from the collar have zero
boundary term.  A bulk lower bound is indispensable.

### 5.3 The singular-wall problem

The load-bearing period condition is

\[
 \Sigma\perp E_6
\]

and, after the colour condition, \(\Sigma\perp E_8^{(1)}\).  In the
Kronheimer period/FI dictionary this is

\[
 \zeta=0,
\]

the common ADE wall.  The exceptional areas vanish there.  Hence the
programme currently selects the orbifold endpoint, not a smooth resolution
ray and not a smooth polarized K3 representative.

A smooth Weitzenböck proof must therefore do one of two things:

1. choose a generic resolution ray \(\zeta=\epsilon\eta\), prove the estimate
   uniformly as \(\epsilon\downarrow0\), and show it is chamber independent;
2. construct the singular/orbifold spin\(^{c}\) operator and prove the
   corresponding domain and coercivity theorem directly.

Neither construction is present.

---

## 6. Kähler, Kodaira and Serre routes

### 6.1 The exact closed-K3 calculation

Assume a smooth complex K3 \(X\), a holomorphic line \(E_a\) with
\(c_1(E_a)=u_a\), and its Chern connection.  Then

\[
 S^+\otimes E_a
 \simeq
 \Omega^{0,0}(E_a)\oplus\Omega^{0,2}(E_a),
 \qquad
 S^-\otimes E_a
 \simeq
 \Omega^{0,1}(E_a),
\]

and

\[
 D^+_{X,a}
 =
 \sqrt2(\bar\partial_{E_a}+\bar\partial_{E_a}^*).
\]

Therefore

\[
 \ker D^+_{X,a}
 \simeq H^0(X,E_a)\oplus H^2(X,E_a),
 \qquad
 \operatorname{coker}D^+_{X,a}
 \simeq H^1(X,E_a).
\]

For \(u_a^2=-2\), Riemann--Roch and Serre duality give

\[
 \chi(E_a)=2+\frac12u_a^2=1,
\]

\[
 \boxed{
 h^1(E_a)=h^0(E_a)+h^0(E_a^{-1})-1.}
\]

Consequently a sufficient closed-manifold hypothesis is:

- exactly one of \(u_a,-u_a\) is represented by one rigid effective
  \((-2)\)-divisor;
- the other sign is not effective.

Then

\[
 h^0(E_a)+h^0(E_a^{-1})=1,
 \qquad
 h^1(E_a)=0.
\]

This is a plausible route after choosing a smooth chamber in which the
selected simple roots are rigid exceptional curves.

### 6.2 Why ordinary Kodaira vanishing is unavailable

The root line has negative square and is not ample.  At the selected wall it
has zero Kähler area.  Thus the standard positive-line hypotheses of
Kodaira--Nakano vanishing are not satisfied.  The relevant argument is the
special K3 Riemann--Roch/rigid-root calculation, not a generic invocation of
Kodaira vanishing.

### 6.3 Exact root-norm counterexample

The implication

\[
 u^2=-2\quad\Longrightarrow\quad H^1(X,E)=0
\]

is false, even on a smooth Kähler K3.

Let \(\pi:X\to\mathbb P^1\) be an elliptic K3 with a section, no multiple
fibres, and a reducible fibre; let
\(F\) be the fibre class, and let \(C\) be a \((-2)\)-component of a
reducible fibre.  Then

\[
 F^2=0,\qquad C^2=-2,\qquad C\cdot F=0.
\]

For \(n\ge1\), set

\[
 E_n=\mathcal O_X(C+nF).
\]

Its first Chern class is primitive and

\[
 c_1(E_n)^2=-2.
\]

The divisor sequence

\[
 0\longrightarrow\mathcal O_X(nF)
 \longrightarrow\mathcal O_X(C+nF)
 \longrightarrow\mathcal O_C(C+nF)
 \longrightarrow0
\]

has

\[
 \deg\mathcal O_C(C+nF)=-2,
\]

so

\[
 h^0(E_n)=h^0(\mathcal O_X(nF))=n+1.
\]

The inverse line has no effective divisor, hence

\[
 h^0(E_n^{-1})=0.
\]

Since \(\chi(E_n)=1\),

\[
 \boxed{h^1(E_n)=n.}
\]

The corresponding closed spin\(^{c}\) Dirac operator has

\[
 \bigl(\dim\ker D^+_{E_n},
 \dim\operatorname{coker}D^+_{E_n}\bigr)
 =
 (n+1,n)
\]

while its determinant class has square

\[
 c_1(E_n^2)^2=4(-2)=-8
\]

and its index is still one.  For \(n=1\) this gives the exact pair
\((2,1)\).

This example is not asserted to be the selected action-minimizing sector of
v94.  It proves the narrower and decisive point that the K3 topology,
root norm and index do not imply closed cokernel vanishing.  The required
rigidity/effectivity statement is genuine extra geometry.

### 6.4 Closed surjectivity still does not prove relative surjectivity

Let

\[
 \Lambda^-_{W,a},\qquad \Lambda^-_{P,a}
\]

be the negative-chiral Cauchy-data spaces of \(W\) and the cap, with the
orientation-reversing boundary identification \(J\).  Closed harmonic
spinors are controlled by

\[
 \Lambda^-_{W,a}\cap J\Lambda^-_{P,a},
\]

whereas the Wilson APS cokernel is controlled by

\[
 \Lambda^-_{W,a}\cap L^-_{\mathrm{ad},a}.
\]

The cap Calderón projector and the APS spectral projector have the same
principal symbol, but generally differ by lower-order or smoothing terms.
Cap APS invertibility does not imply

\[
 J\Lambda^-_{P,a}=L^-_{\mathrm{ad},a}.
\]

Therefore even

\[
 H^1(X,E_a)=0
\]

does not imply the Wilson-complement claim without a zero-energy
matching theorem.  A long-neck proof would have to establish:

1. invertibility of the limiting scattering/matching operator;
2. absence of spectral flow through zero while the neck is stretched from
   the selected metric to the adiabatic limit.

Neither is contained in index gluing.

### 6.5 Exact collapsed-cone test

The singular wall deserves a separate test because an exact cone is more
rigid than a general smooth cap.

#### 6.5.1 Cone Cauchy data

At the collapsed \(E_6\) wall the local model is

\[
 C_{T^*}=B^4/T^*
\]

with flat conic metric

\[
 g_C=dr^2+r^2g_{S^3/T^*}.
\]

For a flat character twist \(\chi_a\), the conic Dirac operator has radial
normal form

\[
 D_C
 =
 c(dr)
 \left(
 \partial_r+\frac{3}{2r}+\frac1r B_a
 \right),
\]

up to the global sign used to define \(B_a\).  If

\[
 B_a\varphi_\lambda=\lambda\varphi_\lambda,
\]

then after the unitary radial rescaling the zero-energy equation is a
one-dimensional indicial equation and its solutions are powers
\(r^{-\lambda}\varphi_\lambda\), with the exponent shifted back by the
displayed \(3/2\) weight.

The twisted quotient spectrum is inherited from the round \(S^3\) spectrum
and has

\[
 \operatorname{spec}B_a\cap\left(-\frac12,\frac12\right)=\varnothing.
\]

Thus:

1. there is no critical indicial root;
2. the minimal and maximal \(L^2\) extensions agree in the relevant
   zero-energy sector;
3. orbifold-smooth solutions (equivalently zero modes in the Friedrichs
   domain of \(D_C^2\)) select exactly one spectral half-space of \(B_a\);
4. every mode in that half-space is the boundary value of a unique regular
   separated solution on the quotient ball.

Consequently the cone Calderón projector is an **exact** spectral
projector, not merely a pseudodifferential projector with the same
principal symbol.

This is a statement about the cone at its conic boundary normal form.
At \(r=1\), \(dr^2+r^2g_M\) is not an exact product collar.  The seam can be
removed without mixing modes by choosing a radial warped product
\(dr^2+f(r)^2g_M\), with \(f(r)=r\) near the cone point and \(f(r)=1\)
near the boundary.  The radial ODE remains diagonal in the link eigenspaces,
so the same spectral half-space reaches the product boundary exactly.
An unspecified nonradial smoothing instead produces a Calderón graph and
does not prove literal spectral equality.

The orientation sign can be computed invariantly.  Let

\[
 \Lambda^\pm_{C,a}
\]

be the orbifold-regular Cauchy space on the cone and let \(J\) be the
orientation-reversing Clifford identification from \(\partial C=M\) to
\(\partial W=-M\).  If \(B_{W,\mathrm{out}}^\pm\) uses the outward normal of
\(W\), then

\[
 JB^\pm_{C,a}J^{-1}=-B^\pm_{W,\mathrm{out},a},
\qquad
J\Lambda^\pm_{C,a}=E_{>0}(B^\pm_{W,\mathrm{out},a}).
\]

Write the manuscript's named operator as

\[
B^\pm_{\mathrm{named},W,a}
=sB^\pm_{W,\mathrm{out},a},
\qquad s\in\{+1,-1\}.
\]

Since \(P_{\ge0}(B)\gamma\psi=0\) permits \(E_{<0}(B)\), the proposed
cone/APS equalities hold exactly for \(s=-1\), when the named operator keeps
the cap orientation.  For the standard outward-\(W\) convention \(s=+1\),
both cone spaces are the orthogonal complements of the named APS/adjoint
spaces.  The plus-\(\rho/2\) Wilson correction is strong evidence that the
index calculation uses \(s=+1\), but the source never defines the projector
normal explicitly enough to settle this binary choice.

The convention-independent replacement is the transmission domain

\[
L^+_{\mathrm{tr},W,a}:=J\Lambda^+_{C,a},
\qquad
L^{-,\mathrm{ad}}_{\mathrm{tr},W,a}:=J\Lambda^-_{C,a}.
\]

With the radial seam just specified, separation of variables gives actual
kernel isomorphisms

\[
 \ker D^\pm_{X_0,\mathrm{orb}}
 \simeq
 \ker D^\pm_{W,\mathrm{tr/ad}},
\]

where

\[
 X_0=W\cup_M(B^4/T^*)
\]

is the contracted orbifold completion equipped with this same radial
warped-product metric and the orbifold-smooth/minimal Dirac domain at its
singular point (equivalently, the Friedrichs domain for the corresponding
square).  A negative-kernel vanishing theorem proved **for this operator**
would therefore transfer exactly to the transmission realization on \(W\),
and to the named APS realization only if \(s=-1\) or a separate comparison
theorem is proved.  Vanishing for a different compact Kähler-orbifold Dirac
operator cannot be substituted without a no-crossing theorem.

The stable index and the actual kernels behave differently.  The domain
identification and global orbifold line by themselves do not rule out regular
zero modes.  Transmission gluing does give

\[
 \operatorname{ind}D^+_{X_0,\mathrm{orb}}
 =
 \operatorname{ind}D^+_{W,a,\mathrm{tr}}.
\]

Equality with the audited spectral-APS value \(1\) holds only after the
named domain is shown to equal the transmission domain or their relative
index is computed.  A Kawasaki calculation must therefore reproduce the
transmission index first; it cannot silently import the APS integer while
the sign \(s\) is unresolved.

The separate dimensions need not survive a degenerating family:

\[
 (\dim\ker D^+,\dim\ker D^-)
\]

may jump by \((r,r)\) while their difference stays one.  Consequently a
smooth-resolution cokernel theorem does not pass to \(X_0\) without a
uniform spectral gap or a cohomology-and-base-change theorem.  Conversely,
an orbifold vanishing theorem proved directly at \(X_0\) would be enough;
it need not be obtained as a limit of the smooth kernels.

#### 6.5.2 Extension of the primitive character lines

The two nontrivial boundary lines do not extend as nontrivial ordinary
lines over the coarse topological cone: the coarse cone is contractible.
They do extend canonically as orbifold lines.  For every one-dimensional
character

\[
 \chi_a:T^*\longrightarrow U(1)
\]

define

\[
 \mathcal L_a^{\mathrm{orb}}
 =
 [B^4\times\mathbb C_{\chi_a}/T^*].
\]

Its restriction to the boundary orbifold is exactly \(\ell_a\).  The
determinant-line character is \(\chi_{2a}\), consistently with
\(L_a=E_a^2\).  Thus the local orbifold extension problem is solved.

The global construction is also exact once a holomorphic model is selected.
Let \(\pi:X\to X_0\) contract a holomorphic \(E_6\) configuration in a
complex K3 and let \(q:\mathcal X_0\to X_0\) be the canonical stack.  For a
holomorphic root line \(E_a\), put

\[
F_a=(\pi_*E_a)^{**},
\qquad
\mathcal E_a=(q^*F_a)^{**}.
\]

Then \(F_a\) is a rank-one reflexive sheaf and \(\mathcal E_a\) is the
corresponding global orbifold line.  Its local character is the image of the
exceptional degree vector
\((c_1(E_a)\!\cdot\!C_1,\ldots,c_1(E_a)\!\cdot\!C_6)\) in
\(E_6^*/E_6\cong\mathbb Z_3\).  Thus global existence is proved
conditionally on an actual holomorphic contraction and root line; boundary
character data alone still do not select them.

On the coarse singular surface, the corresponding object is generally a
rank-one reflexive sheaf rather than a locally free line.  Descent of an
ordinary line from the resolution would require zero degree on every
contracted exceptional curve; the primitive character sectors deliberately
carry nontrivial local discriminant data, so ordinary coarse-space descent
is not available.  The orbifold-stack formulation is essential.

#### 6.5.3 Conditional compact Kähler-orbifold Dolbeault theorem

Let the canonical stack carry a Kähler orbifold metric, choose the canonical
K3 spin lift, and use the Chern connection of the coefficient line.  For a
rank-one reflexive coarse sheaf \(F_a\), reflexive pullback to the smooth
canonical stack is invertible and pushes forward to \(F_a\).  Because the
stack is tame in characteristic zero, its coarse map is cohomologically
affine:

\[
R^iq_*=0\quad(i>0),
\qquad
H^i(\mathcal X_0,\mathcal E_a)\cong H^i(X_0,F_a).
\]

For the McKay full transforms the exceptional degree vectors are
\(0,e_+,e_-\).  They are \(\pi\)-nef, so relative Lipman vanishing gives
\(R^1\pi_*E_a=0\).  Leray then gives

\[
H^1(X_0,F_a)\cong H^1(X,E_a).
\]

If exactly one of \(E_a,E_a^{-1}\) is a rigid effective \((-2)\)-root line,
K3 Riemann--Roch and Serre duality give \(H^1(X,E_a)=0\).  Hence the proved
conditional theorem is

\[
 \boxed{
 H^{0,1}_{\mathrm{orb}}(X_0,\mathcal E_a)=0}
\]

for the three globally constructed orbifold coefficient lines
\(\mathcal E_a\).  Kähler-orbifold Hodge theory gives

\[
 \ker D^-_{X_0,\mathcal E_a}=0,
\]

This statement concerns the compact Kähler-orbifold Dirac operator.  The
radial productization used in Section 6.5.1 is generally non-Kähler, so the
exact-cone kernel isomorphism does **not** yet imply
\(\operatorname{coker}D^+_{W,a,\mathrm{tr}}=0\).  That implication requires
a uniform gap/no-crossing theorem along a Kähler-to-radial
metric/connection deformation, or a direct vanishing theorem for the radial
operator.  Identification with the manuscript's named APS realization would
then additionally require \(s=-1\) or an independent comparison of the two
spectral halves.

Kawasaki Riemann--Roch independently closes to index one.  With compatible
complex/link orientation the local corrections are

\[
\delta_0=\frac{167}{288},
\qquad
\delta_1=\delta_2=-\frac{25}{288},
\]

and the identity-sector rational self-intersections give total orbifold
Euler characteristic \(1\) in every sector.

The explicit \(E_8\) enumeration now proves existence of one fixed
\(E_6\) chamber containing simultaneous lattice representatives with degree
vectors \(0,e_+,e_-\), up to one common inversion of the two primitive
characters.  What remains is to select those as the *named global
holomorphic* roots and prove

\[
h^0(E_a)+h^0(E_a^{-1})=1
\]

must hold in one fixed effective chamber.  A non-nef extension with the same
boundary character can have \(R^1\pi_*E_a\ne0\), and root norm alone does not
force rigidity.

#### 6.5.4 Verdict on the cone route

The exact cone removes one genuine obstruction:

\[
 \boxed{
 \text{on }B^4/T^*,
 \text{Calderón data are an exact spectral half-space}.}
\]

It also admits the primitive twists:

\[
 \boxed{
 \ell_a\text{ extends locally as the orbifold line }
 [B^4\times\mathbb C_{\chi_a}/T^*].}
\]

But the programme has not yet supplied:

1. an explicit choice of the manuscript's normal convention: the computed
   equality with the named APS domains holds for \(s=-1\) and fails for the
   standard outward-\(W\) choice \(s=+1\); the radial warped seam must also
   be adopted if literal spectral equality is claimed;
2. a selection of the explicit simultaneous \(0,e_+,e_-\) lattice
   representatives as named global \(\pi\)-nef full transforms, followed by
   rigid effectivity in one projective chamber;
3. a no-crossing/coercivity theorem transferring the compact Kähler-orbifold
   \((1,0)\) dimensions to the radial productized conic operator;
4. a decision that the geometric contraction is the intended partial
   \(E_6\) contraction.  Contracting the full \(E_8\) changes the local group
   to the binary icosahedral group, whose abelianization does not supply the
   \(\mathbb Z_3\) character triple.

The global sheaf construction, tame coarse/orbifold comparison,
\(R^1\pi_*\)-vanishing for full transforms, conditional Kähler
\(H^{0,1}\)-vanishing, fixed-chamber lattice existence, and Kawasaki index
check are now proved.  The remaining route is both geometric and analytic,
not merely a finite audit, and it is not yet a completed vanishing proof for
the radial transmission or named APS operator.

---

## 7. APS boundary coercivity and scattering

The exact eta ledger proves boundary invertibility, not a lower bound for
the Wilson adjoint square.  The most economical boundary formulation of the
missing theorem is

\[
 \boxed{
 \Lambda^-_{W,a}\cap L^-_{\mathrm{ad},a}=0.}
\]

Equivalently, if \(C^-_{W,a}\) is the Calderón projector,

\[
 C^-_{W,a}|_{L^-_{\mathrm{ad},a}}
\]

must have no fixed zero-energy Cauchy datum.  In scattering language the
zero-energy cap/Wilson matching matrix must be invertible; in symplectic
boundary language the two Fredholm Lagrangians must have zero
intersection.

This statement depends on the order-zero part of the Calderón projector.
It cannot be read from:

- the principal symbol;
- the eta invariant;
- the fact that \(B_a\) has a gap;
- the cap APS index;
- the closed index.

A rigorous computation could proceed by a stretched collar and a
Dirichlet-to-Neumann operator.  The numerical inputs would be:

1. the collar radius and product metric;
2. a lower bound for \(|B_a|\);
3. the zero-energy cap scattering matrix;
4. the Wilson Dirichlet-to-Neumann map;
5. a certified lower bound for their difference.

None of these zero-energy matching numbers has yet been computed.

---

## 8. Unique continuation

Strong unique continuation gives two useful facts:

1. a nonzero adjoint harmonic spinor cannot vanish on an open subset;
2. the Poisson/trace description of the Cauchy-data space is faithful.

It does **not** prove that the adjoint harmonic-spinor space is zero.
Unique continuation is therefore an ingredient in a transversality or
overlap proof, not a substitute for coercivity.

In particular, the existence of a nonzero boundary gap does not combine
with unique continuation to exclude a mode whose nonzero trace lies in the
allowed adjoint APS subspace.

---

## 9. Generic transversality: a genuine but nonselecting positive result

Let \(\mathcal A^k_a(A_\partial)\) be the affine Banach space of Sobolev
unitary connections on \(E_a\) which agree with the fixed flat connection
on a collar of \(M\).  The boundary operator and adjoint APS domain are then
fixed throughout this affine space.

### Proposition 9.1

Take \(k\) large enough that the Sobolev multiplication and parameter
dependence below are \(C^r\) for the Sard--Smale theorem; the affine
\(W^{k,2}\) connection space is separable.  Use the fixed
\(H^1\) adjoint-APS Banach domain, which is independent of \(A\) because
every connection is fixed on the whole boundary collar.  Subject to this
setup, the subset

\[
 \mathcal A^{\mathrm{surj}}_a
 =
 \left\{
 A\in\mathcal A^k_a(A_\partial):
 \ker D^-_{W,A,\mathrm{ad}}=0
 \right\}
\]

is residual.  It is open at every member with a positive adjoint spectral
gap.  Since \(\operatorname{ind}D^+_{W,A}=1\), every such member has

\[
 \dim\ker D^+_{W,A,\mathrm{APS}}=1.
\]

### Proof sketch

On the unit sphere in the adjoint APS domain consider the universal
section

\[
 \mathfrak F(A,\phi)=D^-_{W,A,\mathrm{ad}}\phi.
\]

Its linearization is

\[
D\mathfrak F_{(A,\phi)}(\alpha,\dot\phi)
=
D^-_{W,A,\mathrm{ad}}\dot\phi
+\frac12c(i\alpha)\phi,
\]

where \(\alpha\) is an imaginary one-form compactly supported in the
interior.

Elliptic regularity makes all zero-set spinors smooth in the interior.  If a
spinor \(\eta\) annihilates the range of this linearization, then it
solves the dual positive-chiral equation and

\[
 \operatorname{Re}
 \langle\eta,c(i\alpha)\phi\rangle=0
\]

for every compactly supported \(\alpha\).  Wherever \(\phi\ne0\), the map

\[
 T_x^*W\longrightarrow S_x^+,\qquad
 \alpha\longmapsto c(i\alpha)\phi
\]

is a real-linear isomorphism.  Thus \(\eta=0\) on the open set where
\(\phi\ne0\), and strong unique continuation for Dirac-type solutions gives
\(\eta=0\) everywhere.  The
universal section is transverse to zero.

The complex index of the adjoint problem is \(-1\); after normalizing
\(\phi\), the projection of the universal zero set to connection space has
negative Fredholm index.  Sard--Smale regular values therefore have empty
fibres.  These are precisely the connections with no adjoint zero mode.
Openness follows from continuity of the first eigenvalue of the adjoint
square. \(\square\)

For the three independently variable coefficient lines, the product

\[
 \prod_{a=0}^2\mathcal A^{\mathrm{surj}}_a
\]

is residual in the product connection space.  This says nothing about the
intersection of that product set with a constrained diagonal family arising
from one common metric, cocharacter, or action saddle.

### Why this does not finish the physical proof

The spectral-action/lattice construction does not choose an arbitrary
connection in \(\mathcal A^k_a(A_\partial)\).  It aims to choose a
harmonic, Chern, or action-minimizing representative, and the period
condition places it on a highly nongeneric enhanced-symmetry wall.
Compactly supported generic perturbations generally:

- destroy harmonicity;
- move away from the selected saddle;
- alter the local spectral action;
- need not preserve a coupled condition relating the three sectors.

Thus Proposition 9.1 proves abundance of actual-kernel representatives, not
that the physical representative is one of them.  To use genericity
physically one must prove that the action-selected family intersects the
regular set, or add a symmetry-compatible perturbation and derive its
nonzero coefficient from the metric-bundle action.

---

## 10. Exact countermodel to a broad APS implication

There is no theorem of the form

\[
\left[
\operatorname{ind}A^+=1,
B\text{ invertible},\
\text{cap APS operator invertible}
\right]
\Longrightarrow
\operatorname{coker}A^+=0
\]

for Dirac-type APS operators with those fixed symbol and boundary data.

Let \(A_0^+\) be any surjective index-one APS representative.  Then

\[
 \dim\ker A_0^+=1.
\]

Choose a smooth unit vector

\[
 f\in C^\infty_c(W^\circ,S^-)
\]

and choose \(e\) orthogonal to \(\ker A_0^+\) with

\[
 A_0^+e=f.
\]

Let \(P_f\) be orthogonal projection onto \(\mathbb Cf\), and define

\[
 T^+
 =
 (1-P_f)A_0^+
 =
 A_0^++Q,
\qquad
 Q=-P_fA_0^+.
\]

Because \(f\) is smooth and compactly supported, integration by parts
rewrites \(Q\) as a finite-rank smoothing operator with interior-supported
smooth kernel.  Hence:

- \(T^+\) has the same principal symbol as \(A_0^+\);
- it has the same product collar and tangential operator \(B\);
- it has the same APS domain;
- it has the same index;
- it does not alter the cap problem.

But

\[
 \operatorname{ran}T^+=f^\perp,
\]

so

\[
 \dim\operatorname{coker}T^+=1,
\]

and

\[
 \ker T^+
 =
 \ker A_0^+\oplus\mathbb Ce,
\]

so

\[
 \dim\ker T^+=2.
\]

Thus

\[
 \boxed{
 \operatorname{ind}T^+=1,\qquad
 (\dim\ker T^+,\dim\operatorname{coker}T^+)=(2,1).}
\]

Adding \(Q^*\) in the opposite block gives a self-adjoint full Dirac-type
operator if desired.

This is not a counterexample to a theorem about one future, explicitly
selected pure spin\(^{c}\) connection Dirac operator.  It is an exact
counterexample to the claim that the present topological, symbol, boundary,
eta, cap and index data alone force cokernel vanishing.

The elliptic-K3 example in Section 6.3 independently shows that even within
unperturbed Chern Dirac operators, root norm and index one do not force
closed cokernel vanishing.

---

## 11. Strongest conditional actual-kernel theorem

### Theorem 11.1

For each \(a\in\mathbb Z_3\), assume:

1. **Definite smooth realization.**
   A smooth product-type \(W,g_W,E_a,A_a\) and the exact adjoint APS domain
   are fixed, or a singular Fredholm realization at the ADE wall is
   explicitly constructed.

2. **Audited topology and boundary.**
   \(c_1(E_a)^2=-2\), the boundary coefficient is \(\ell_a\),
   \(\ker B_a=0\), cap APS invertibility holds, and
   \[
    \operatorname{ind}D^+_{W,a,\mathrm{APS}}=1.
   \]

3. **One unstable analytic input.**
   At least one of the following is proved for the selected representative:

   (a) the direct adjoint coercive estimate
   \[
    \|D^-_{W,a,\mathrm{ad}}\phi\|^2
    \ge\varepsilon_a\|\phi\|^2;
   \]

   (b) zero-energy transversality
   \[
    \Lambda^-_{W,a}\cap L^-_{\mathrm{ad},a}=0;
   \]

   (c) a smooth polarized K3 rigid-root vanishing theorem together with an
   invertible cap/Wilson scattering match and no intervening neck spectral
   flow;

   (d) a proof that the action-selected connection lies in the residual
   regular set of Proposition 9.1;

   (e) the cap-oriented sign convention \(s=-1\), or a separate comparison
   theorem, so that the exact-cone domain identities
   \[
    J\Lambda^\pm_{C,a}=L^\pm_{\mathrm{APS/ad},W,a}
   \]
   together with a holomorphic partial \(E_6\) contraction for which the
   named root line is the rigid \(\pi\)-nef McKay full transform with degree
   vector \(0,e_+\), or \(e_-\).  Section 6.5.3 then supplies
   \[
     H^{0,1}_{\mathrm{orb}}(X_0,\mathcal E_a)=0.
   \]

Then

\[
 \boxed{
 \ker D^+_{W,a,\mathrm{APS}}\simeq\mathbb C,\qquad
 \operatorname{coker}D^+_{W,a,\mathrm{APS}}=0.}
\]

If the estimates or transversality are uniform in \(a\), the external
three-sector operator has actual coefficient kernel

\[
 \bigoplus_{a=0}^2\ker D^+_{W,a,\mathrm{APS}}
 \simeq
 \chi_0\oplus\chi_1\oplus\chi_2
\]

after the external character action is declared.

### Proof

Each alternative in item 3 is one of, or implies, the equivalent conditions
of Theorem 4.1.  Hence the adjoint kernel vanishes.  The index-one formula
then gives a one-dimensional positive kernel.  Taking the external direct
sum yields the final display. \(\square\)

This theorem concerns the auxiliary index-completion operator.  Identifying
its kernel with physical Pati--Salam matter still separately requires the
physical realization/product hypotheses.  Cokernel vanishing does not
construct that bridge.

---

## 12. Missing inputs and the most efficient attack

| Input | Present status | What must be computed or proved |
|---|---|---|
| A single smooth \(g_W\) | Not displayed | Select a resolution and product collar, or define the singular operator |
| A single \(A_a\) | Only class and boundary holonomy are fixed | Give the harmonic/Chern connection and its curvature |
| Adjoint APS projector | Defined abstractly, sign not written in the monolith | Derive it once from the Green formula |
| Scalar-curvature bound | Missing on \(W\) | Lower bound for \(s_{g_W}\) |
| Curvature-endomorphism bound | Missing | Bound the negative part of \(\frac12\rho(F^-_{A_a})\) |
| Connection-Laplacian/Poincaré constant | Missing | Certified lower bound \(\mu_a\) |
| Smooth root effectivity | Wall selects no chamber | Choose a polarization and prove one rigid effective sign |
| Calderón/APS angle | Missing | Prove \(\Lambda^-_{W,a}\cap L^-_{\mathrm{ad},a}=0\) |
| Cone-domain sign match | Computed but the manuscript convention is ambiguous | Equality holds for cap-oriented \(s=-1\); for outward-\(W\) \(s=+1\) the spaces are opposite |
| Global orbifold line/sheaf | Constructed from a reflexive coarse sheaf on the smooth canonical stack | Verify the named resolution roots are its genuine McKay full transforms |
| Fixed-chamber local degrees | Simultaneous \(0,e_+,e_-\) representatives constructed explicitly | Select them as global holomorphic coefficient lines |
| Orbifold Dolbeault vanishing | Proved for rigid \(\pi\)-nef full transforms of the compact Kähler operator | Prove rigid effectivity for the named global roots |
| Kähler-to-radial kernel transfer | Missing | Prove a uniform gap/coercivity or direct radial cokernel vanishing |
| Contraction spectral stability | Not needed inside the compact Kähler proof | Needed for any deformation used to reach the radial/product operator |
| Neck spectral flow | Missing | Show no zero crossing between selected and adiabatic metrics |
| Physical regularity selection | Missing | Show the saddle-selected \(A_a\) lies in the generic surjective set |

The highest-leverage sequence is:

1. first decide between a smooth-resolution proof and a partial-\(E_6\)
   compact-orbifold proof;
2. for the orbifold route, select a projective partial-\(E_6\) model and
   declare the named normal sign and radial warped seam;
3. use the already constructed simultaneous \(0,e_+,e_-\) representatives
   as named full transforms and prove rigid effectivity; the global sheaf,
   conditional \(H^1\), and Kawasaki index are then available;
4. prove a uniform no-crossing/coercivity theorem from the Kähler operator to
   the radial productized operator, or prove radial vanishing directly;
5. for the smooth route, choose one explicit resolution ray and write the
   corresponding Chern/harmonic \(A_a\) and product collar;
6. test the rigid-root condition
   \(h^0(E_a)+h^0(E_a^{-1})=1\);
7. compute the zero-energy Calderón or Dirichlet-to-Neumann matching
   operator, or prove a certified lower bound for \(\lambda_1(L^-_a)\);
8. only then claim an actual one-mode kernel.

Trying additional APS-index, eta, \(K\)-theory or spectral-section
reformulations cannot decide \(r_a\), because all of those constructions
retain only the stable index.

---

## 13. Final status

The broad actual-kernel claim is **disproved as a consequence of the current
stable data**.  The exact unperturbed geometric claim is **open because its
operator has not been uniquely selected**.

What can be asserted now is:

\[
 \boxed{
 \operatorname{ind}D^+_{W,a}=1
 \Longrightarrow
 \dim\ker D^+_{W,a}\ge1.}
\]

What would close the theorem is:

\[
 \boxed{
 \lambda_1(D^+_{W,a}D^-_{W,a,\mathrm{ad}})>0
 \quad\text{or equivalently}\quad
 \Lambda^-_{W,a}\cap L^-_{\mathrm{ad},a}=0.}
\]

Generic transversality shows that this is not an implausible condition.
The unresolved task is to prove it for the metric/connection selected by
the programme rather than for a generic compatible perturbation.  At a
selected partial-\(E_6\) collapsed wall, the most structured version of that
task is now the chain

\[
 B_{\mathrm{named},W}=-B_{W,\mathrm{out}}
 \ \text{(or a separate APS/transmission comparison)},\qquad
 H^{0,1}_{\mathrm{orb}}(X_0,\mathcal E_a)=0,
 \qquad
 \text{Kähler-to-radial no crossing}.
\]

The middle statement is conditionally proved for rigid \(\pi\)-nef full
transforms of the compact Kähler-orbifold operator.  The last statement is
not.

---

## Source anchors

- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 3671--3717:
  K3 index completion, cap, Wilson complement and boundary lines.
- Same source, lines 6104--6305: exact \(E_6\) rho/eta ledger and boundary
  invertibility.
- Same source, lines 6389--6427: cap Weitzenböck vanishing and index
  localization.
- Same source, lines 6545--6620: three external sector problems and
  per-sector index one.
- Same source, lines 6864--6922: period/root-norm action selection.
- `Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md`, Sections 1--4:
  the selected period is the singular FI wall and no resolution chamber is
  chosen.
- `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md`, Sections 3--6:
  exact relative operator, APS domain, index/kernel distinction.
- `interface_work/family_boundary_bulk_map.md`, Sections 1, 3, 4 and 11:
  coefficient conventions, Calderón/Poisson map and analytic hypotheses.
- `interface_work/proof_round2/wilson_cokernel_vanishing.md`: previous
  underdetermination audit, adjoint formulation and closed-K3 route.
