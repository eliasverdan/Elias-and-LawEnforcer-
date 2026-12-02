# Collapsed-cone versus APS domains: the exact orientation and chirality match

## Verdict

Let
\[
C=(B^4/T^*,g_{\mathrm{cone}}),\qquad \partial C=M,
\qquad \partial W=-M,
\]
and let \(J_\pm:H_C^\pm\to H_W^\pm\) be the unitary boundary
identification used in the gluing.  Define \(B_C^\pm\) and
\(B_{W,\mathrm{out}}^\pm\) using the **outward normal of the indicated
piece**.  Then
\[
J_\pm B_C^\pm J_\pm^{-1}=-B_{W,\mathrm{out}}^\pm.
\tag{1}
\]
The regular cone Cauchy spaces (equivalently, those induced by the
Friedrichs domain of \(D_C^2\) in this gap case) are
\[
\Lambda_C^\pm=E_{<0}(B_C^\pm),
\tag{2}
\]
and hence
\[
J_\pm\Lambda_C^\pm
   =E_{>0}(B_{W,\mathrm{out}}^\pm).
\tag{3}
\]

Consequently, if the \(B\) in the manuscript's Wilson-side condition
\[
P_{\geq0}(B)\gamma\psi=0
\tag{4}
\]
is the genuine outward-\(W\) operator, then
\[
J_+\Lambda_C^+=(L_{\mathrm{APS},W}^+)^\perp,
\qquad
J_-\Lambda_C^-=(L_{\mathrm{ad},W}^-)^\perp.
\tag{5}
\]
Thus the two proposed equalities are then **opposite**, not equal.

If instead the manuscript transports the cap-oriented operator to the
Wilson boundary and continues to call it \(B\), so that
\[
B=-B_{W,\mathrm{out}},
\tag{6}
\]
then the two proposed equalities are exactly correct:
\[
J_+\Lambda_C^+=L_{\mathrm{APS},W}^+,
\qquad
J_-\Lambda_C^-=L_{\mathrm{ad},W}^-.
\tag{7}
\]

The present notation does not explicitly say whether (4) uses
\(B_{W,\mathrm{out}}\) or the transported cap-oriented operator.  This
is the only unresolved binary sign **in the domain-identification theorem**;
it does not settle the separate actual-kernel dimensions.  It is best
isolated as
\[
B_{\mathrm{named},W}^\pm=s\,B_{W,\mathrm{out}}^\pm,
\qquad s\in\{+1,-1\}.
\tag{8}
\]
The answer is (5) for \(s=+1\) and (7) for \(s=-1\).

There is a separate collar-model qualification.  An exact cone is not
product at \(r=1\), whereas the displayed APS collar is product.  This
does **not** obstruct the result: a radial warped-product interpolation
to a product collar preserves the spectral subspace in (2) exactly.
An unspecified, non-radial smoothing remains in the same elliptic
Fredholm class but need not preserve literal equality of Cauchy-data
subspaces.  Thus the
monolith must either choose the canonical radial interpolation below or
replace the spectral space by the intrinsic cone Calderón space.

## 1. Fixed geometric conventions

Let \(n_C\) be the outward unit normal of the cone at \(M\).  In the
radial coordinate it is \(n_C=\partial_r\).  Since the two pieces are
glued with opposite boundary orientations,
\[
(dj)(n_C)=-n_W,\qquad \partial C=M,\qquad \partial W=-M,
\tag{9}
\]
where \(j\) is the boundary gluing map and \(J\) is its spin lift.
The gluing identification preserves the four-dimensional grading and
reverses the normal:
\[
J_\mp c_C(n_C)=-c_W(n_W)J_\pm.
\tag{10}
\]

After the standard boundary-density normalization and productization,
write the outward-normal collar form of an even-dimensional Dirac
operator as
\[
D_Y=c(n_Y)\bigl(\partial_{u_Y}+B_{Y,\mathrm{out}}\bigr),
\tag{11}
\]
where \(u_Y\) increases in the \(n_Y\) direction.  Replacing \(n_Y\) by
\(-n_Y\) changes both \(\partial_{u_Y}\) and
\(c(n_Y)\) by a sign.  Equality of the full glued Dirac operator then
forces the tangential operator to change sign as well.  Equations
(9)--(11) give (1):
\[
B_{W,\mathrm{out}}^\pm
   =-J_\pm B_C^\pm J_\pm^{-1}.
\tag{12}
\]

This is also why the bare display
\[
D=c(\nu)(\partial_u+B)
\tag{13}
\]
does not determine the answer.  The simultaneous replacement
\[
(\nu,u,B)\longmapsto(-\nu,-u,-B)
\tag{14}
\]
leaves (13) unchanged.  One must additionally say whether \(\nu\) is
outward for \(W\), outward for the cap/cone, or a common normal retained
while crossing the interface.

## 2. Radial regularity selects the negative cone spectrum

On the four-dimensional exact cone, after the standard spinor
identification,
\[
D_C^\pm
 =c(dr)\left(
       \partial_r+\frac{3}{2r}+\frac1r B_C^\pm
     \right).
\tag{15}
\]
The scalar term \(3/(2r)\) is the radial density/mean-curvature term.  It
is removed by the standard radial rescaling by \(r^{3/2}\); it is not an
additional shift of the self-adjoint link operator \(B_C^\pm\) used in
the APS spectral projection.

If
\[
B_C^\pm\varphi_\lambda=\lambda\varphi_\lambda,
\tag{16}
\]
then a harmonic separated mode has radial coefficient
\[
f_\lambda(r)=r^{-3/2-\lambda}.
\tag{17}
\]
For the round spherical quotient \(S^3/T^*\), including every flat
character sector used here, the possible Dirac eigenvalues are drawn
from
\[
\lambda=\pm\left(k+\frac32\right),\qquad k=0,1,2,\ldots .
\tag{18}
\]
Passing to an equivariant character sector can remove multiplicities,
but cannot introduce an eigenvalue in
\((-1/2,1/2)\).  In particular, zero is absent.

For a negative eigenvalue
\(\lambda=-(k+3/2)\), (17) becomes \(r^k\), the regular branch.  For the
corresponding positive eigenvalue it becomes \(r^{-k-3}\), the singular
and non-\(L^2\) branch.  Equivalently, with cone volume
\(r^3\,dr\,d\mathrm{vol}_M\),
\[
\|f_\lambda\varphi_\lambda\|^2
 \sim \int_0 r^{-2\lambda}\,dr,
\tag{19}
\]
which is finite precisely when \(\lambda<1/2\).  The spectral gap turns
this condition into \(\lambda<0\).  Therefore the regular trace spaces,
or equivalently those induced by the Friedrichs domain of \(D_C^2\),
are exactly (2):
\[
\Lambda_C^\pm=E_{<0}(B_C^\pm).
\tag{20}
\]

Applying (12) immediately yields (3):
\[
J_\pm\Lambda_C^\pm
 =E_{<0}(-B_{W,\mathrm{out}}^\pm)
 =E_{>0}(B_{W,\mathrm{out}}^\pm).
\tag{21}
\]

### The conic-to-product seam

Choose a positive warping function \(f\) with
\[
f(r)=r\quad\text{near }0,
\qquad
f(r)=1\quad\text{near }1,
\tag{S1}
\]
and put
\[
g_f=dr^2+f(r)^2g_M.
\tag{S2}
\]
This is the exact cone near the singular point and a product near the
gluing boundary.  Its Dirac operator is
\[
D_f^\pm
=c(dr)\left(
  \partial_r+\frac32\frac{f'(r)}{f(r)}
  +\frac1{f(r)}B_C^\pm
\right).
\tag{S3}
\]
For a \(B_C^\pm\)-eigenmode of eigenvalue \(\lambda\), rescale its
coefficient by \(f^{3/2}\).  The remaining scalar equation is
\[
\partial_r\widetilde f_\lambda
+ \frac{\lambda}{f(r)}\widetilde f_\lambda=0,
\qquad
\widetilde f_\lambda(r)
=C\exp\left(-\lambda\int^r\frac{dt}{f(t)}\right).
\tag{S4}
\]
Near zero this has exactly the powers in (17), while the radial
interpolation never mixes eigenspaces of \(B_C^\pm\).  Its trace at
\(r=1\) therefore still spans precisely
\(E_{<0}(B_C^\pm)\).  The radial productization removes the metric seam
without changing (20) or (21).

By contrast, an arbitrary non-radial metric, connection, or zeroth-order
perturbation in the interpolation annulus can mix the eigenspaces.
Then the correct regular trace is its Calderón space
\(\Lambda_{C,\mathrm{Cal}}^\pm\), generally a graph over
\(E_{<0}(B_C^\pm)\), rather than literally that spectral half.  This is
not an index obstruction, but it does block an exact domain equality
unless the interpolation is specified.  The round radial choice
(S1)--(S4) is available and is sufficient for the theorem.

## 3. The Wilson APS space and its Green adjoint

For the named Wilson operator, condition (4) permits the boundary
subspace
\[
L_{\mathrm{APS},W}^+
 :=\ker P_{\geq0}(B_{\mathrm{named},W}^+)
 =E_{<0}(B_{\mathrm{named},W}^+),
\tag{22}
\]
where the final equality uses the absence of zero modes.

The Green formula is, up to one harmless overall sign,
\[
\langle D_W^+\psi,\phi\rangle_W
 -\langle\psi,D_W^-\phi\rangle_W
 =\langle c(n_W)\gamma\psi,\gamma\phi\rangle_M.
\tag{23}
\]
Hence the adjoint boundary space is
\[
L_{\mathrm{ad},W}^-
 :=\left\{
 y\in H_W^-:
 \langle c(n_W)x,y\rangle_M=0
 \ \text{for every }x\in L_{\mathrm{APS},W}^+
 \right\}.
\tag{24}
\]
The tangential operators on the two bulk chiralities satisfy
\[
B_{\mathrm{named},W}^-c(n_W)
 =-c(n_W)B_{\mathrm{named},W}^+.
\tag{25}
\]
Thus \(c(n_W)\) maps
\(E_{<0}(B_{\mathrm{named},W}^+)\) unitarily onto
\(E_{>0}(B_{\mathrm{named},W}^-)\).  Taking the orthogonal complement in
(24) gives
\[
L_{\mathrm{ad},W}^-
 =E_{<0}(B_{\mathrm{named},W}^-).
\tag{26}
\]

There is no contradiction between (26) and the usual statement that
the adjoint condition is the complementary spectral condition.  It is
the negative half of the **negative-chiral** boundary operator.  After
identifying the two boundary chiralities by \(c(n_W)\), it is the
complement of the positive-chiral allowed half.

## 4. Exhaustive sign comparison

Substitute (8) into (22), (26), and (21).

| Meaning of the manuscript's \(B\) | \(L_{\mathrm{APS},W}^+\) | \(J_+\Lambda_C^+\) | \(L_{\mathrm{ad},W}^-\) | \(J_-\Lambda_C^-\) |
|---|---:|---:|---:|---:|
| \(s=+1\): outward-\(W\) | \(E_{<0}(B_{W,\mathrm{out}}^+)\) | \(E_{>0}(B_{W,\mathrm{out}}^+)\) | \(E_{<0}(B_{W,\mathrm{out}}^-)\) | \(E_{>0}(B_{W,\mathrm{out}}^-)\) |
| \(s=-1\): cap-oriented \(B\) transported to \(W\) | \(E_{>0}(B_{W,\mathrm{out}}^+)\) | \(E_{>0}(B_{W,\mathrm{out}}^+)\) | \(E_{>0}(B_{W,\mathrm{out}}^-)\) | \(E_{>0}(B_{W,\mathrm{out}}^-)\) |

Because \(\ker B=0\), the positive and negative spectral spaces are
orthogonal complements.  The table proves both alternatives in the
Verdict and shows that there is no further independent chirality sign:
once \(s\) is chosen on \(H^+\), equation (25) fixes the answer on
\(H^-\).

There is a useful index-theoretic consistency check.  If \(B_C\) is the
operator used in the cap eta invariant, then
\[
\eta(B_{W,\mathrm{out}})=-\eta(B_C).
\tag{27}
\]
The outward-\(W\) APS correction
\(-\eta(B_{W,\mathrm{out}})/2\) consequently appears as
\(+\eta(B_C)/2\) when it is written using cap-oriented eta data.  This
explains the plus sign in the Wilson-side rho correction.  It is strong
evidence that the index calculation itself uses \(s=+1\).  It does not,
however, define the \(B\) occurring in (4), because the text also
retains cap-oriented boundary labels.  An explicit sentence fixing
\(\nu\) and the direction of \(u\) is still required before the named
domain can be identified unambiguously.

## 5. Convention-invariant replacement theorem

The proof needed for the collapsed completion can be stated without
ever choosing the sign of a named tangential operator.

**Theorem (regular-cone transmission domain).**  Define
\[
L_{\mathrm{tr},W}^+:=J_+\Lambda_C^+
\tag{28}
\]
and define its Green adjoint intrinsically by
\[
L_{\mathrm{tr},W}^{-,\mathrm{ad}}
 :=\left\{
 y\in H_W^-:
 \langle c(n_W)x,y\rangle_M=0
 \ \text{for every }x\in L_{\mathrm{tr},W}^+
 \right\}.
\tag{29}
\]
Then
\[
L_{\mathrm{tr},W}^{-,\mathrm{ad}}=J_-\Lambda_C^-.
\tag{30}
\]
Consequently the mutually adjoint transmission realizations are
\[
\begin{aligned}
\operatorname{Dom}D_{W,\mathrm{tr}}^+
 &=\{\psi:\gamma\psi\in J_+\Lambda_C^+\},\\
\operatorname{Dom}D_{W,\mathrm{tr}}^-
 &=\{\phi:\gamma\phi\in J_-\Lambda_C^-\}.
\end{aligned}
\tag{31}
\]
These domains are invariant under every simultaneous normal/collar
sign change in (14).

**Proof.**  Let \(\psi_+\) and \(\phi_-\) be regular harmonic spinors on
the cone, and truncate the cone at \(r=\varepsilon\).  Green's formula
on \(C_\varepsilon\) gives
\[
0=
\langle c(n_C)\gamma_1\psi_+,\gamma_1\phi_-\rangle_M
-
\langle c(\partial_r)\gamma_\varepsilon\psi_+,
              \gamma_\varepsilon\phi_-\rangle_{M_\varepsilon},
\tag{32}
\]
up to the same irrelevant global sign.  The regular asymptotics
\(r^k\), together with the \(r^3\) hypersurface measure, make the inner
boundary term tend to zero as \(\varepsilon\downarrow0\).  Therefore
\[
\langle c(n_C)x,z\rangle_M=0
\qquad
(x\in\Lambda_C^+,\ z\in\Lambda_C^-).
\tag{33}
\]
Equation (20) and the cone analogue of the anticommutation relation
(25) show that
\(\Lambda_C^-\) is the full Green annihilator of \(\Lambda_C^+\), not
merely a subspace of it.  Transport by \(J\) and use
\((dj)(n_C)=-n_W\).  The extra minus sign does not change an annihilator, so
(33) becomes (30).  Green's formula on \(W\) then proves that the two
domains in (31) are adjoints. \(\square\)

Let
\[
X_0=W\cup_M C
\tag{34}
\]
be the collapsed orbifold completion, and let
\(D_{X_0,\mathrm{reg}}\) use the regular domain at the cone
point.  Restriction to \(W\), followed by regular harmonic extension
over \(C\), gives the sign-free kernel correspondence
\[
\ker D_{X_0,\mathrm{reg}}^\pm
\cong
\ker D_{W,\mathrm{tr}}^\pm.
\tag{35}
\]
Indeed, a regular cone solution has boundary value in
\(\Lambda_C^\pm\), while every smooth value in
\(\Lambda_C^\pm=E_{<0}(B_C^\pm)\) has the unique mode-by-mode regular
harmonic extension (17).  Equality of traces is precisely the
condition in (31).

## 6. Consequence for the current kernel programme

The collapsed-cone argument proves the exact domain and kernel-correspondence
theorem (35) for the **same radially productized conic operator**.  It does not
by itself compute the dimensions in (35).  In particular, a separate
Dolbeault calculation for a compact Kähler-orbifold metric cannot be imported
through the radial productization: that metric is generally non-Kähler, and
index invariance does not prevent simultaneous kernel/cokernel jumps.

Actual dimensions can be supplied either by a direct coercivity theorem for
the productized conic operator or by a no-crossing theorem along a deformation
from an operator whose \((1,0)\) dimensions are already known.  Even after
that analytic bridge, the desired theorem for the manuscript's named APS
domain needs one of the following:

1. a convention statement showing
   \(B_{\mathrm{named},W}=-B_{W,\mathrm{out}}\), hence \(s=-1\); or
2. a separate theorem comparing the named APS realization with the
   transmission realization.

If the standard outward-\(W\) convention \(s=+1\) is intended, no
notational repair can turn (3) into the proposed equalities: the
collapsed cone imposes the anti-APS/transmission half relative to that
operator.  One must either reformulate the kernel target using
\(D_{W,\mathrm{tr}}\), or supply a genuine argument relating the
opposite spectral realizations.  Their indices and kernels are not
equal merely by orientation bookkeeping.

The clean manuscript repair is therefore to define the collapsed
problem by (28)--(31), state (35), and only afterward translate to a
spectral projector once the normal convention has been fixed.
