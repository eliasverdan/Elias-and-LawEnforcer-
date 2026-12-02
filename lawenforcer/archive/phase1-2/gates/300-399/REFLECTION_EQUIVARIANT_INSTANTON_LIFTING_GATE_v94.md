# Reflection-equivariant affine-$E_6$ instanton lifting gate (v94)

## Executive verdict

The final microscopic lifting gate closes negatively for the committed
theory, with a stronger result than the source inventory of Gate 336.

At a regular point of the Wilson-framed affine-$E_6$ quiver variety, the
real deformation complex is

\[
 0\longrightarrow C^0=\mathfrak g_v
 \xrightarrow{d_0}C^1=T_x\mathbb M(v,w)
 \xrightarrow{d_1=d\vec\mu}
 C^2=\mathfrak g_v^*\otimes\mathbb R^3_{\rm HK}
 \longrightarrow0,
\]

with dimensions

\[
 \dim C^0=106,
 \qquad \dim C^1=448,
 \qquad \dim C^2=318.
\]

Stability and regularity give $H^0=H^2=0$, hence

\[
 T_{[x]}\mathfrak M_\zeta(v,w)
 \simeq H^1(\mathcal C_{\rm def}^\bullet),
 \qquad \dim_{\mathbb R}H^1=448-106-318=24.
\]

The centre/traceless projectors $P_z,P_{ss}$ act on $C^2$, not on
$H^1$.  Their only canonical Hodge pullbacks to the ambient deformation
space are

\[
 \widetilde T_A=d_1^\dagger P_A d_1,
 \qquad A=z,ss.
\]

If $P_H$ is the Hodge projector onto $H^1$, then

\[
 d_1P_H=0,
 \qquad P_Hd_1^\dagger=0,
\]

and therefore

\[
 \boxed{
 P_Hd_1^\dagger P_zd_1P_H
 =P_Hd_1^\dagger P_{ss}d_1P_H=0.}
\]

The same zero holds after inserting the normal Green operator

$(d_1d_1^\dagger)^{-1}$.  Thus the characteristic rank-$18/300$ split is
transverse to the instanton moduli: it distinguishes constraint-normal
fluctuations but does not descend to two collective-coordinate lifting
tensors.

There is also no canonical linear collective-coordinate source.  The tangent
space has quaternionic dimension six, and the hyperkähler metric, orientation
and complex structures define no invariant covector.  Equivalently, the
quaternionic frame group contains $-1$, acting by $-1$ on a tangent vector,
so

\[
 \left((H^1)^*\right)^{Sp(6)}=0.
\]

Consequently the requested source matrix is

\[
 \boxed{L_{\rm can}=0_{24\times2},
 \qquad \operatorname{rank}L_{\rm can}=0.}
\]

The strongest reflection-covariant quadratic lift available from the
canonical hyperkähler metric is nonzero but still insufficient.  Locally,

\[
 V_{\rm lift}^{\rm met}(u;Q)
 =\frac12\left(M^2+aQ_z+bQ_{ss}\right)g_H(u,u),
 \qquad u\in H^1.
\]

For $M^2>0$, integrating the 24 real Gaussian collective fluctuations
gives

\[
 \Gamma_{\rm coll}(Q)
 =12\log(M^2+aQ_z+bQ_{ss}),
\]

so the attractive quadratic-current kernel is

\[
 \boxed{
 \Lambda_{\rm met}
 =\frac{12}{M^4}
 \begin{pmatrix}a^2&ab\\ab&b^2\end{pmatrix}
 \succeq0,
 \qquad \operatorname{rank}\Lambda_{\rm met}\le1.}
\]

Thus neither the canonical linear route nor the first invariant quadratic
route produces two attractive eigenchannels.  A rank-two result requires two
nonproportional tangent Hessians or two nonparallel tangent covectors.  The
committed deformation complex, universal carrier sections and wall data do
not supply them.  A framed-node/polarization selector can do so
conditionally, but is precisely new physical input.

The emergence route is therefore exhausted under the present assumptions.
The two mediators of Gate 334 should be treated as irreducible boundary EFT
fields unless a new $Y^{14}$ boundary functional is specified.

## 1. The tangent/normal separation theorem

Choose the Hodge representative

\[
 \mathcal H^1=\ker d_1\cap\ker d_0^\dagger\subset C^1,
 \qquad P_H:C^1\to\mathcal H^1.
\]

At a stable regular point, $d_0$ is injective, $d_1$ is surjective, and

\[
 C^1=\operatorname{im}d_0
 \oplus\mathcal H^1
 \oplus\operatorname{im}d_1^\dagger.
\]

The last summand is the constraint-normal space.  In particular,

\[
 \operatorname{im}d_1^\dagger\perp\mathcal H^1.
\]

Let $B:C^2\to C^2$ be any endomorphism.  Then

\[
 P_Hd_1^\dagger B,d_1P_H=0.
\]

This applies not only to $P_z,P_{ss}$, but to every node projector, Weyl
average, normal Hessian and normal Green insertion constructed solely on the
moment-map target.  For example,

\[
 P_Hd_1^\dagger
 (d_1d_1^\dagger)^{-1}P_A=0,
\]

so taking a right inverse of the moment-map differential does not create a
tangent source.

### Theorem 1 (no descent of the characteristic normal split)

Every lifting tensor or linear source obtained functorially from

$d_1,d_1^\dagger$, the normal Green operator and $P_z,P_{ss}$ vanishes
after restriction to the instanton tangent cohomology $H^1$.

### Proof

Every such expression has a left factor $P_Hd_1^\dagger$, a right factor
$d_1P_H$, or both.  Both are zero by the Hodge decomposition.  Reflection
functors act by quasi-isomorphisms, so the identity is reflection covariant.

\(\square\)

This result identifies why the two channels found in Gate 334 did not emerge
from the instanton moduli automatically.  The (18+300) split lives in the
degree-two obstruction/constraint term of the deformation complex, whereas
the collective coordinates live in degree-one cohomology.

## 2. Linear boundary lifting/source maps

A local tree-level exchange would require

\[
 V_{\rm lin}(u;Q)
 =\frac12u^THu-u^TLQ,
 \qquad H>0,
 \qquad L:H_Q\simeq\mathbb R^2\to\mathcal H^1,
\]

where $H_Q=\operatorname{span}\{Q_z,Q_{ss}\}$.  Eliminating $u$ gives

\[
 \Delta\mathcal L_{QQ}
 =-\frac12Q^TL^TH^{-1}LQ,
\]

and hence

\[
 \Lambda_{\rm tree}=L^TH^{-1}L\succeq0,
 \qquad
 \operatorname{rank}\Lambda_{\rm tree}=\operatorname{rank}L.
\]

The metric converts a canonical source column into a canonical tangent
covector.  But the hyperkähler structure supplies no vector or covector:

- (g_H) is rank two as a tensor, not a covector;
- the three Kähler forms are antisymmetric;
- the quaternionic complex structures rotate tangent directions and select
  no line;
- the orientation is degree 24;
- the reflection determinant lift has character (+1), but an oriented
  determinant line does not produce a tangent vector.

Therefore $L_{\rm can}=0$.  Selecting a saddle $x_\star$, a resolution ray

\(\eta\), a gradient of a new boundary Morse function, or a nonzero instanton
size can produce a covector.  None is selected by the wall condition.

The finite-(E_6) root representation gives the same obstruction on the FI
side.  It has no Weyl-invariant vector, while its invariant symmetric
bilinear-form space is one-dimensional.  The basic invariant degrees are

\[
 2,5,6,8,9,12.
\]

All invariant gradients vanish at the wall origin.  Only the degree-two
invariant has a nonzero Hessian there, and that Hessian is the scalar root
metric.  A nonzero ray makes higher gradients available, but then the result
depends on the chosen polarization.

## 3. Strongest canonical quadratic lift

Although no invariant covector exists, the hyperkähler metric gives a
canonical symmetric tangent bilinear.  The strongest local scalar lift using
only that line is

\[
 V_{\rm lift}^{\rm met}
 =\frac12u^T
 \left[M^2g_H+Q_zT_z+Q_{ss}T_{ss}\right]u,
\]

with

\[
 T_z=a g_H,
 \qquad T_{ss}=b g_H.
\]

The scale (M), coefficients (a,b), and even the selected expansion point
are not fixed by the committed theory.  Nevertheless this is the optimal
symmetry-preserving ansatz, so its rank can be decided independently of those
values.

For a general positive lift $H$ and symmetric tangent tensors $T_A$, the
Gaussian determinant is

\[
 \Gamma_{\rm coll}(Q)
 =\frac12\operatorname{Tr}_{H^1}
 \log(H+Q_AT_A).
\]

Its expansion is

\[
 \Gamma_{\rm coll}(Q)
 =\Gamma_{\rm coll}(0)
 +\frac12\operatorname{Tr}(H^{-1}T_A)Q_A
 -\frac14\operatorname{Tr}
 (H^{-1}T_AH^{-1}T_B)Q_AQ_B+O(Q^3).
\]

Therefore

\[
 \boxed{
 \Lambda^{\rm loop}_{AB}
 =\frac12\operatorname{Tr}
 (H^{-1}T_AH^{-1}T_B).}
\]

Writing

\[
 S_A=H^{-1/2}T_AH^{-1/2},
\]

shows that $2\Lambda_{AB}=\operatorname{Tr}(S_AS_B)$ is a Gram matrix.
It is positive semidefinite and

\[
 \operatorname{rank}\Lambda^{\rm loop}
 =\dim\operatorname{span}\{S_z,S_{ss}\}.
\]

For the metric line, (S_z,S_{ss}) are proportional, so the kernel has rank
one.  The determinant sign is attractive, but one composite pole direction
remains absent.

## 4. Why the universal carrier sections do not close the lift

Gate 327 constructs reflection-functorial carrier sections

\[
 \mathscr D=P_{\ker}\iota_W\Delta^T,
 \qquad
 \mathscr A=\wedge^2\mathscr D.
\]

They do not presently define two scalar Morse functions on

\(\mathfrak M_\zeta\).  The same gate proves that obtaining a scalar still
requires an ALE pushforward with a physical boundary/Green kernel, cycle and
normalization.  Those data are absent.

There are two further obstructions:

1. both sections belong to the parent (Delta) lane; no physical (S)-lane
   intertwiner has been constructed;
2. pulling the fundamental and exterior-square trace forms through one
   parent (SU(4)) intertwiner gives proportional forms, with index ratio
   two, rather than two tangent Hessians.

Thus $\mathscr D,\mathscr A$ are legitimate carrier data but not a hidden
rank-two boundary lifting functional.

## 5. Conditional evasions

### 5.1 A framed-node or chamber selector

A chosen framed-node projector such as $P_4$, or a chosen FI ray, can define
a second tensor.  Gate 330 already shows that this loses full finite-(E_6)
wall invariance and introduces a polarization plus independent matching
coefficients.  On tangent cohomology one would additionally need a boundary
evaluation map before $P_4$ could act; the moment-map pullback itself is
zero by Theorem 1.

### 5.2 Two new tangent Hessians

If a new boundary action supplies positive (H) and two symmetric tensors

\(T_z,T_{ss}\) with

\[
 H^{-1/2}T_zH^{-1/2}
 \not\propto
 H^{-1/2}T_{ss}H^{-1/2},
\]

then the one-loop kernel is generically rank two and attractive.  This is a
valid microscopic completion criterion, not a result of the present
geometry.

### 5.3 Two new tangent covectors

If two nonparallel source columns $\ell_z,\ell_{ss}\in H^1$ are supplied,
tree exchange gives a rank-two positive kernel.  Again the required columns
are new boundary data.

## 6. Exact status table

| construction | reflection covariant? | acts on $H^1$? | induced $QQ$ rank | status |
|---|---:|---:|---:|---|
| $d_1^\dagger P_zd_1,d_1^\dagger P_{ss}d_1$ | yes | zero | 0 | derived no-go |
| normal Green/pseudoinverse insertion | yes | zero | 0 | derived no-go |
| canonical linear hyperkähler source | yes | no invariant covector | 0 | derived no-go |
| Weyl-invariant FI gradient at the wall | yes | gradient vanishes | 0 | derived no-go |
| canonical metric quadratic lift | yes | yes | at most 1 | conditional coefficients, rank fixed |
| universal $\mathscr D,\mathscr A$ norms | carrier-covariant | scalar pushforward absent | uncomputed | not a physical lift |
| framed-node/ray selector | only after choice | potentially | potentially 2 | new polarization/Wilson data |
| two independent tangent tensors/covectors | if imposed | yes | 2 | new boundary functional |

## 7. Final theorem

### Theorem 2 (reflection-equivariant instanton lifting no-go)

Assume:

1. the committed Wilson-framed affine-$E_6$ quiver sector;
2. a regular stable family approaching the unpolarized wall;
3. reflection-functor covariance and the canonical hyperkähler Hodge data;
4. no new boundary Morse function, saddle section, ALE pushforward kernel,
   framed-node selector or physical/quiver symmetry lock.

Then:

\[
 L_{\rm can}=0,
\]

the characteristic normal projectors induce zero tensors on tangent
cohomology, and the unique canonical metric-line quadratic lift produces an
attractive (QQ) kernel of rank at most one.  Hence no rank-two microscopic
boundary mediator emerges from the instanton collective coordinates.

\(\square\)

The result does not say that a rank-two boundary functional is mathematically
impossible.  It says that specifying one is additional physics.  This was the
last remaining route by which the Gate-334 mediator plane might have emerged
from already committed structure.  Since it fails, the honest v94 status is:

\[
 \boxed{
 \text{generation carrier: derived by Haar pushforward},\qquad
 \text{two ALE channels: derived},\qquad
 \text{rank-two mediator dynamics: irreducible EFT input}.}
\]

The executable audit is
`scripts/337_reflection_equivariant_instanton_lifting.py`.
