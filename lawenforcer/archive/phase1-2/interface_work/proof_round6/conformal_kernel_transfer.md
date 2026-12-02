# Conformal productization closes the intrinsic transmission-kernel theorem

## Verdict

The Kähler-to-radial gap has an exact repair.  It does not require a
spectral-flow or generic no-crossing argument.

Let \(X_0\) be a compact complex orbifold surface with one selected
\(E_6\) quotient point

\[
 p\simeq 0\in\mathbb C^2/T^*,
\]

and let \(\mathcal L\) be an orbifold holomorphic line.  Choose:

1. an orbifold Kähler metric \(g_K\) which is the flat quotient metric
   \(d\rho^2+\rho^2g_M\) on a quotient ball around \(p\);
2. a Hermitian metric on \(\mathcal L\) whose Chern connection \(A\) is the
   flat character connection on that ball;
3. a round link \(M=\{\rho=\rho_*\}/T^*\) inside the flat ball.

There is a smooth radial orbifold function \(\omega\), equal to zero near
\(p\), such that

\[
 g_P=e^{2\omega}g_K
\]

is an exact product across \(M\).  The twisted four-dimensional Dirac
operators satisfy

\[
 D_{g_P,A}^{\pm}
 \left(e^{-3\omega/2}\beta_\omega^\pm\psi\right)
 =
 e^{-5\omega/2}\beta_\omega^\mp D_{g_K,A}^{\pm}\psi,
\]

where \(\beta_\omega\) is the canonical conformal spinor-bundle
identification.  Hence chiral kernels and cokernels are preserved exactly.
Because \(\omega=0\) near the quotient point, the orbifold-regular/minimal
domain is unchanged there.

Cutting \((X_0,g_P)\) along \(M\) and imposing the genuine cap-transmission
domain on the complement \(W\) therefore gives

\[
 \ker D_{W,\mathrm{tr}}^\pm
 \cong
 \ker D_{X_0,g_P,A}^\pm
 \cong
 \ker D_{X_0,g_K,A}^\pm.
\]

Consequently the conditional orbifold root-line theorem really does imply

\[
 \boxed{
 \dim\ker D^+_{W,\mathrm{tr}}=1,\qquad
 \operatorname{coker}D^+_{W,\mathrm{tr}}=0}
\]

for the conformally productized operator.  What remains open is the
identification of this transmission domain with the manuscript's named APS
domain and the global geometric selection of the required rigid full
transforms in a partial-\(E_6\) model.

---

## 1. Local Kähler and coefficient normalization

### 1.1 Flat Kähler quotient metric

Work in a quotient chart

\[
 U=[B_\epsilon(0)/T^*].
\]

The standard form

\[
 \omega_{\mathrm{flat}}
 =\frac{i}{2}\sum_{j=1}^2 dz_j\wedge d\bar z_j
\]

is \(T^*\)-invariant and descends to \(U\).  In invariant holomorphic normal
coordinates a local potential for a global orbifold Kähler form has the form

\[
 \phi=q+O(\rho^3),
\qquad
 q=\tfrac12|z|^2.
\]

For a \(T^*\)-invariant cutoff \(\eta\), set

\[
 \widetilde\phi
 =q+\eta(\rho/\epsilon)(\phi-q).
\]

It equals \(q\) on a smaller ball and \(\phi\) outside the cutoff annulus.
After taking two derivatives, every cutoff error is \(O(\epsilon)\); hence
\(dd^c\widetilde\phi\) remains positive for sufficiently small
\(\epsilon\).  The change is compactly supported and \(dd^c\)-exact, so the
global Kähler class is unchanged.  Averaging the coordinates, potential and
cutoff over \(T^*\) keeps the construction equivariant.

Thus flatness near \(p\) is a constructible metric normalization, not an
extra topological condition.  For maximum formal clarity it can also be
listed as an explicit hypothesis of the transmission theorem.

### 1.2 Flat local Chern connection

On the quotient chart the orbifold line is

\[
 \mathcal L|_U
 \simeq[B_\epsilon\times\mathbb C_\chi/T^*].
\]

Choose the constant Hermitian metric in the equivariant frame near zero.
Interpolate its logarithm with any global Hermitian metric by a
\(T^*\)-invariant cutoff.  The resulting Chern connection is flat near
\(p\), retains the same holomorphic line and local character, and is smooth
on the orbifold.

These two normalizations allow the compact Kähler operator to be identified
with Dolbeault cohomology while giving an exactly separable flat cone on the
chosen cap.  They are legitimate choices of auxiliary data, but not harmless
normalizations of every dynamically selected representative.  If one insists
on the Ricci-flat/Yau metric, local flatness would force global flatness by
Einstein analyticity, which is impossible for a compact K3.  Likewise, a
nonzero harmonic \(U(1)\) curvature cannot vanish on this ball by unique
continuation.  The theorem below therefore selects a Chern connection and
Kähler metric adapted to the proof; a separate argument is needed to identify
them with action-selected Ricci-flat/harmonic data.

---

## 2. Explicit conformal productization

On the flat quotient ball write

\[
 g_K=d\rho^2+\rho^2g_M.
\]

Choose radii

\[
 0<\rho_0<\rho_1<\rho_*<\rho_2<\epsilon
\]

and a smooth radial function \(\omega(\rho)\) satisfying

\[
 \omega(\rho)=0\quad(\rho\le\rho_0),
\qquad
 \omega(\rho)=\log\frac{R}{\rho}
 \quad(\rho_1\le\rho\le\rho_2),
\]

where \(R:=\rho_*\) fixes the boundary scale and makes
\(\omega|_M=0\).  Extend \(\omega\) smoothly to zero
outside \(U\).  On the annulus containing \(M=\{\rho=\rho_*\}/T^*\),

\[
\begin{aligned}
 g_P
 &=e^{2\omega}g_K\\
 &=\frac{R^2}{\rho^2}d\rho^2+R^2g_M\\
 &=dt^2+R^2g_M,
\end{aligned}
\qquad
t=R\log\frac{\rho}{\rho_*}.
\]

Thus \(g_P\) is:

- identical to the flat Kähler cone near \(p\);
- a smooth positive conformal rescaling of \(g_K\) everywhere;
- an exact product on a two-sided collar of \(M\).

Equivalently, every radial warped metric

\[
 dr^2+f(r)^2g_M
\]

with \(f(r)=r\) near the vertex is conformal to a cone.  Define

\[
 \frac{d\rho}{\rho}=\frac{dr}{f(r)}.
\]

Then

\[
 d\rho^2+\rho^2g_M
 =
 \frac{\rho^2}{f(r)^2}
 \bigl(dr^2+f(r)^2g_M\bigr).
\]

The conformal factor is smooth and bounded when the warped metric agrees
with the cone near the vertex.

---

## 3. Twisted spin conformal covariance

Fix the K3 spin lift

\[
 K_{\mathcal X_0}^{1/2}\simeq\mathcal O
\]

and let \(A\) be the fixed Chern connection on the coefficient line.  Let
\(\widehat g=e^{2\omega}g\) on the oriented \(n\)-dimensional spin orbifold,
and let

\[
 \beta_\omega:S_g\longrightarrow S_{\widehat g}
\]

be the canonical fibrewise conformal identification.  The usual local
calculation on a spin chart is equivariant under every finite isotropy group,
so it descends to orbifolds and remains valid after twisting by \(A\):

\[
 D_{\widehat g,A}
 \left(e^{-(n-1)\omega/2}\beta_\omega\psi\right)
 =
 e^{-(n+1)\omega/2}\beta_\omega D_{g,A}\psi.
\]

For \(n=4\),

\[
 T_\omega^\pm:
 \ker D_{g,A}^\pm\longrightarrow\ker D_{\widehat g,A}^\pm,
\qquad
 T_\omega^\pm\psi=e^{-3\omega/2}\beta_\omega^\pm\psi
\]

is an isomorphism with inverse \(T_{-\omega}^\pm\).  The conformal
identification preserves chirality.  Applying the same formula to \(D^-\)
gives

\[
 \dim\ker D_{\widehat g,A}^\pm
 =
 \dim\ker D_{g,A}^\pm.
\]

On the compact orbifold,

\[
 \operatorname{coker}D^+_{g,A}\simeq\ker D^-_{g,A},
\]

so cokernel dimension is preserved as well.

The multiplication maps above are bounded and invertible between the
relevant Sobolev spaces because \(\omega\) is smooth and bounded.  More
strongly, \(\omega=0\) on a neighbourhood of \(p\).  Hence the conic
asymptotics, minimal/maximal extension, Friedrichs domain of the square, and
orbifold-smooth regularity condition are literally unchanged near the
singular point.  There is no hidden domain change.

The same statement can be phrased for Spin\(^c\) Dirac operators only if both
the determinant-line connection and the coefficient-line connection are held
fixed during the conformal change.  Recomputing the canonical Chern
determinant connection from \(g_P\) defines a different operator and is not
the conformal-covariance argument used here.

---

## 4. Exact cap spectral half-space

Let \(C=\{\rho\le\rho_*\}/T^*\).  The productized cap metric \(g_P\) is
radial and the connection \(A\) is flat.  Conformal covariance maps every
regular flat-cone harmonic mode to a \(g_P\)-harmonic mode.  At \(M\),
\(\omega\) is constant, so the trace is multiplied by one nonzero scalar.
Consequently the Cauchy-data subspace is unchanged as a subspace of the
boundary spinors after the canonical bundle identification.

Equivalently, separation of variables remains exact.  If \(B_C^\pm\) is the
cap-oriented tangential operator, the gap at zero gives

\[
 \Lambda_C^\pm=E_{<0}(B_C^\pm)
\]

in the conventions of `cone_aps_domain_match.md`.  Rescaling the round
boundary metric by \(R^2\) rescales eigenvalues by \(R^{-1}\) and therefore
does not change their signs.

---

## 5. Transmission gluing and actual dimensions

Write

\[
 X_0=W\cup_M C
\]

and let \(J\) be the orientation-reversing Clifford boundary
identification.  Define the positive transmission domain by

\[
 L^+_{\mathrm{tr},W}:=J\Lambda_C^+.
\]

Define the negative domain as its Green annihilator.  The cap Green identity
and chirality anticommutation identify that annihilator with

\[
 L^{-,\mathrm{ad}}_{\mathrm{tr},W}:=J\Lambda_C^-.
\]

Restriction of a global regular harmonic spinor to \(W\) has trace in this
space.  Conversely, a \(W\)-solution with trace in
\(J\Lambda_C^\pm\) has a unique regular harmonic extension over \(C\);
matching traces and elliptic transmission regularity give a global orbifold
spinor.  Hence

\[
 \ker D^\pm_{X_0,g_P,A}
 \cong
 \ker D^\pm_{W,\mathrm{tr/ad}}.
\]

Assume now the hypotheses of the compact Kähler-orbifold root-line theorem:
\(\mathcal L\) comes from a \(\pi\)-nef McKay full transform and exactly one
root sign is rigid effective.  Then

\[
 \dim\ker D^+_{X_0,g_K,A}=1,
\qquad
 \dim\ker D^-_{X_0,g_K,A}=0.
\]

Conformal covariance and transmission gluing give

\[
\boxed{
\dim\ker D^+_{W,\mathrm{tr}}=1,\qquad
\dim\ker D^-_{W,\mathrm{tr/ad}}=0.}
\]

By Fredholm duality, the second equality is

\[
 \operatorname{coker}D^+_{W,\mathrm{tr}}=0.
\]

This is an actual-kernel theorem, not an index inference.

---

## 6. APS convention and exact theorem boundary

Let \(B_{W,\mathrm{out}}\) use the genuine outward normal of \(W\).  The
orientation calculation gives

\[
 J\Lambda_C^\pm=E_{>0}(B^\pm_{W,\mathrm{out}}).
\]

Therefore:

1. if
   \(B_{\mathrm{named},W}=-B_{W,\mathrm{out}}\), the named allowed APS half
   is exactly the transmission half and the \((1,0)\) theorem applies;
2. if
   \(B_{\mathrm{named},W}=B_{W,\mathrm{out}}\), the named APS half is the
   opposite subspace and this theorem gives no equality of kernels.  The
   dimensions could coincide accidentally, so this is a failure of
   implication, not a proof of inequality.

The conformal argument closes the metric/collar bridge.  It does not alter
the orientation sign and does not prove that opposite spectral
realizations have the same kernel.

The resulting conditional theorem is:

> Let a projective partial-\(E_6\) orbifold K3 carry the three named
> reflexive coefficient sheaves whose resolution lines are the
> \(\pi\)-nef McKay full transforms with degrees \(0,e_+,e_-\).  Suppose
> exactly one sign of each root is rigid effective.  Choose the flat local
> Kähler/Chern normalization and its conformal productization above.  Then
> every intrinsic Wilson transmission block has kernel/cokernel dimensions
> \((1,0)\).  The result transfers directly to a named spectral APS block
> when its boundary operator uses the cap-oriented sign, or after an
> independent APS/transmission comparison theorem.

The remaining inputs are therefore geometric and conventional:

- select a partial-\(E_6\), rather than literal full-\(E_8\), contraction;
- identify the explicit simultaneous chamber representatives with the named
  global full transforms and prove rigid effectivity;
- define the named boundary normal/sign;
- show that the auxiliary conformally productized operator is the operator
  intended by the physical realization.  The local flattening and Chern
  normalization need not preserve an action-selected Ricci-flat/hyperkähler
  metric or harmonic/Hermite--Einstein connection.

No Kähler-to-radial spectral-flow theorem remains necessary for this
carefully chosen conformal productization.
