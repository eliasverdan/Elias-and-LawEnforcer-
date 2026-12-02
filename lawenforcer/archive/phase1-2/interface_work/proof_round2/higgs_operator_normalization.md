# Metric-to-finite-operator Higgs intertwiner and normalization

## Result

There is an explicit, reality-preserving, \(G_{\rm PS}\)-equivariant map
from the metric electroweak four-vector to the quaternionic real form of the
Pati--Salam bidoublet.  In a normalized metric basis it is
\[
 \mathcal I_0(x_0,x_1,x_2,x_3)
 =x_0\,1_2+i\sum_{j=1}^3x_j\sigma_j .
\]
It is unique up to a **real** scale \(\kappa\).  Its norm is fixed relative
to the quaternion trace:
\[
 \frac12\operatorname{tr}_2
 \bigl(\mathcal I_0(x)^\dagger\mathcal I_0(x)\bigr)
 =\sum_{A=0}^3x_A^2.
\]

This settles the kinematic intertwiner but exposes an operator-level
obstruction:

- the fully Pati--Salam-equivariant image is fixed by the quaternionic
  involution, \(\widetilde Q=Q\);
- inserting \(\phi=\kappa Q\) into the parent finite one-form combines
  \(Y_\nu,Y_e\) into \(Y_\nu+Y_e\), and \(Y_u,Y_d\) into \(Y_u+Y_d\);
- the standard four-Yukawa Higgs operator instead requires
  \[
    \phi_H=P_+Q(H),\qquad
    \widetilde\phi_H=P_-Q(H),\qquad
    P_\pm=\frac{1\pm\sigma_3}{2}.
  \]
  This split is equivariant only after an \(SU(2)_R\) direction has been
  selected, or if \(P_\pm\) are promoted to transforming
  \(\Delta_R\)-dependent spurions.

Thus one cannot simultaneously demand:

1. a literal metric-real-slice identification;
2. unbroken Pati--Salam equivariance; and
3. the generic Standard-Model operator with four independent Yukawa
   matrices.

After right breaking, the standard operator and its normalization are exact.
With
\[
\begin{aligned}
 a&=\operatorname{Tr}\!\left(
 Y_\nu^\dagger Y_\nu+Y_e^\dagger Y_e+
 3Y_u^\dagger Y_u+3Y_d^\dagger Y_d\right),\\
 b&=\operatorname{Tr}\!\left(
 (Y_\nu^\dagger Y_\nu)^2+(Y_e^\dagger Y_e)^2+
 3(Y_u^\dagger Y_u)^2+3(Y_d^\dagger Y_d)^2\right),
\end{aligned}
\]
the archived spectral-action convention gives
\[
 Z_H=\frac{F_0a}{2\pi^2},\qquad
 H_{\rm can}=\sqrt{Z_H}\,H,
\]
\[
 \mu_{\rm can}^2=\frac{2F_2\Lambda^2}{F_0},\qquad
 \lambda_{\rm can}=\frac{2\pi^2b}{F_0a^2}
\]
for the standard complex-doublet convention
\(\mathcal L_{\rm kin}=|D_\mu H_{\rm can}|^2\) and
\(V=-\mu_{\rm can}^2H_{\rm can}^\dagger H_{\rm can}
+\lambda_{\rm can}(H_{\rm can}^\dagger H_{\rm can})^2\).

Metric kinematics fixes the representation, real structure, relative
quaternion trace, and vacuum direction.  It fixes neither the scale
\(\kappa\), the cutoff moments, the Yukawa traces, nor the identification of
the metric background with a propagating finite one-form.

## 1. Conventions and source dictionary

Use
\[
 G_{\rm PS}=SU(4)_C\times SU(2)_L\times SU(2)_R.
\]
The Pati--Salam spectral-action source orders the weak factors first and
writes
\[
 \phi_{\dot a}{}^b\in(2_R,\bar2_L,1).
\]
In the present ordering this is
\((1,\bar2_L,2_R)\simeq(1,2_L,2_R)\).

The metric sector is
\[
 R_-^4=\langle\hat v,f_{01},f_{02},f_{03}\rangle .
\]
At the general-relativity value \(\lambda_{\rm DW}=-1/2\), the restriction
of the DeWitt form is negative definite with unit magnitude on this
normalized basis.  Define the positive internal norm
\[
 \|x\|_-^2:=-G_{-1/2}(x,x)
 =x_0^2+x_1^2+x_2^2+x_3^2
\]
for
\[
 x=x_0\hat v+x_1f_{01}+x_2f_{02}+x_3f_{03}.
\]
The source definitions and signs are
`sm_from_lorentzian_metrics_standalone_clean.tex:770-806` and
`sm_from_lorentzian_metrics_standalone_clean.tex:1279-1293`.

The actual metric section has
\[
 \sigma_g=g_p|_{R_-^4}=2\hat v
\]
in the orthonormal frame
(`sm_from_lorentzian_metrics_standalone_clean.tex:7477-7507`).
This is a fixed geometric normalization; it is not an electroweak mass
normalization.

For the spectral cutoff, reserve the notation
\[
 F_4=2f_4,\qquad F_2=2f_2,\qquad F_0=f(0),
\]
and set
\[
 \widehat F_2:=F_2\Lambda^2.
\]
The moment definitions and expansion
\[
 \operatorname{Tr}f(D_A/\Lambda)
 =F_4\Lambda^4a_0+F_2\Lambda^2a_2+F_0a_4+\cdots
\]
are in
`tmp/arxiv_1304_8050/patisalam2.tex:840-890` and
`tmp/arxiv_1304_8050/patisalam2.tex:1008-1012`.
The compact Y14 potential absorbs the cutoff power into its symbol \(F_2\);
see `Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:67-104`.

## 2. The quaternionic real-slice intertwiner

### 2.1 Real structure

On \(M_2(\mathbb C)\), define the antilinear involution
\[
 \rho(X):=\sigma_2\overline X\,\sigma_2,\qquad \rho^2=1.
\]
The fixed space
\[
 \mathbb H_{\mathbb C}^{\rho}
 :=\{Q\in M_2(\mathbb C):\rho(Q)=Q\}
\]
is a four-real-dimensional copy of the quaternions.

Define
\[
 \boxed{\quad
 \mathcal I_0:R_-^4\longrightarrow\mathbb H_{\mathbb C}^{\rho},
 \qquad
 \mathcal I_0(x)=x_0\,1_2+i x_j\sigma_j .
 \quad}
\]
Explicitly,
\[
 \mathcal I_0(x)=
 \begin{pmatrix}
  x_0+i x_3&x_2+i x_1\\
  -x_2+i x_1&x_0-i x_3
 \end{pmatrix}.
\]
For real \(x_A\),
\[
 \rho(\mathcal I_0(x))=\mathcal I_0(x),\qquad
 \mathcal I_0(x)^\dagger\mathcal I_0(x)=\|x\|_-^2\,1_2.
\]
Consequently
\[
 \frac12\operatorname{tr}_2
 \bigl(\mathcal I_0(x)^\dagger\mathcal I_0(y)\bigr)
 =\langle x,y\rangle_-
\]
after taking the real part in the polarized expression.

### 2.2 Gauge equivariance

Choose the quaternion action convention
\[
 Q\longmapsto u_RQ\,u_L^\dagger,
 \qquad (u_L,u_R)\in SU(2)_L\times SU(2)_R .
\]
Pseudoreality gives
\[
 \sigma_2\bar u\,\sigma_2=u,
\]
so the fixed real form is stable:
\[
 \rho(u_RQu_L^\dagger)=u_R\rho(Q)u_L^\dagger.
\]
This is the defining real four-vector action of
\[
 \operatorname{Spin}(4)=SU(2)_L\times SU(2)_R
\]
up to the harmless exchange of the labels \(L,R\).  Therefore
\(\mathcal I_0\) is equivariant.  Since the real
\((2,2)\) is irreducible of real type,
\[
 \operatorname{Hom}_{G_{\rm PS},\mathbb R}
   (R_-^4,\mathbb H_{\mathbb C}^{\rho})\simeq\mathbb R.
\]
Every reality-preserving intertwiner is
\[
 \mathcal I_\kappa=\kappa\mathcal I_0,\qquad \kappa\in\mathbb R.
\]
A complex phase would leave the complex representation unchanged but would
violate \(\rho(\mathcal I_\kappa x)=\mathcal I_\kappa x\), except for a real
phase.

With Hermitian generators, the covariant derivative is
\[
 D_\mu Q
 =\partial_\mu Q
 -\frac{i g_R}{2}W^a_{R\mu}\sigma_aQ
 +\frac{i g_L}{2}QW^a_{L\mu}\sigma_a.
\]
If the metric-bundle \(Spin(4)\) connection is identified with these
connections in the same generator normalization, then
\[
 \mathcal I_0(D_\mu^{\rm met}x)=D_\mu^{\rm PS}\mathcal I_0(x).
\]
Equivariance fixes the algebraic form of this equation, not the equality of
the two gauge-coupling normalizations.

### 2.3 Complex-doublet coordinates and trace factors

Set
\[
 H(x)=
 \begin{pmatrix}
  -x_2-i x_1\\
  x_0+i x_3
 \end{pmatrix}.
\]
Then
\[
 Q(H):=\mathcal I_0(x)
 =\begin{pmatrix}
  H_2&-H_1\\
  \bar H_1&\bar H_2
 \end{pmatrix},
\qquad \rho(Q(H))=Q(H).
\]
This is precisely the two-row completion appearing in the Standard-Model
truncation of the Pati--Salam source:
\[
 \phi_H=P_+Q(H)
 =\begin{pmatrix}H_2&-H_1\\0&0\end{pmatrix},
\qquad
 \widetilde\phi_H=P_-Q(H)
 =\begin{pmatrix}0&0\\\bar H_1&\bar H_2\end{pmatrix}.
\]
It obeys
\[
\begin{aligned}
 Q(H)^\dagger Q(H)&=(H^\dagger H)1_2,\\
 \frac12\operatorname{tr}_2(Q^\dagger Q)&=H^\dagger H,\\
 \frac12\operatorname{tr}_2((D_\mu Q)^\dagger D^\mu Q)
   &=(D_\mu H)^\dagger D^\mu H,\\
 \frac12\operatorname{tr}_2((Q^\dagger Q)^2)
   &=(H^\dagger H)^2.
\end{aligned}
\]
These identities are the required quaternion trace factors.

The source truncation
\(\phi_{\dot a}{}^b
=\delta_{\dot a}^{\dot1}\epsilon^{bc}H_c\), together with the two
Yukawa-weighted rows of the operator, is displayed in
`tmp/arxiv_1304_8050/patisalam2.tex:1099-1124`.
The relation
\(\widetilde\phi=\sigma_2\bar\phi\sigma_2\) is stated in
`tmp/arxiv_1304_8050/patisalam2.tex:773-783`.

## 3. Explicit finite-operator map

### 3.1 Parent particle block

Let \(\Sigma_C\) be the colour--lepton endomorphism in
\((1,1,1\oplus15)\), and let the Yukawa matrices act only on generation
space.  The parent directed particle block is
\[
\boxed{
\begin{aligned}
 K(\phi,\Sigma_C)={}&
 (Y_\nu\phi+Y_e\rho(\phi))\otimes\Sigma_C\\
 &+(Y_u\phi+Y_d\rho(\phi))\otimes(1_4-\Sigma_C).
\end{aligned}}
\]
This is the matrix form of
`tmp/arxiv_1304_8050/patisalam2.tex:761-783` and
`Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:43-65`.

Under
\[
 \phi\mapsto u_R\phi u_L^\dagger,\qquad
 \Sigma_C\mapsto u_4\Sigma_Cu_4^\dagger,
\]
the block transforms by the corresponding left/right fermion
representations.  The Yukawa matrices are gauge spectators.  Hence the
operator is gauge covariant.

In the block order
\[
 \mathcal H_F=
 \mathcal H_{PL}\oplus\mathcal H_{PR}\oplus
 \mathcal H_{AL}\oplus\mathcal H_{AR},
\]
one convenient self-adjoint/CPT completion is
\[
 \mathscr D_H(K)=
 \begin{pmatrix}
  0&K^\dagger&0&0\\
  K&0&0&0\\
  0&0&0&K^T\\
  0&0&\bar K&0
 \end{pmatrix}.
\]
Up to exchanging which chiral block is called \(K\), this satisfies
\[
 \mathscr D_H^\dagger=\mathscr D_H,\qquad
 J_F\mathscr D_H=\mathscr D_HJ_F,\qquad
 \{\gamma_F,\mathscr D_H\}=0.
\]
The Y14 block order, \(J_F\), grading, and allowed finite-Dirac pattern are
in `spectral_algebra_paper/y14_spectral_algebra.tex:862-947`.

The explicit bundle-to-operator map is therefore
\[
 \boxed{\quad
 \mathfrak I_{\kappa,\Sigma_C}(x)
 :=\mathscr D_H\!\left(
 K(\kappa\mathcal I_0(x),\Sigma_C)\right).
 \quad}
\]
It is real-linear, gauge equivariant, odd, self-adjoint after completion,
and compatible with the finite real structure.

### 3.2 The literal Pati--Salam real slice

If
\[
 \phi=\kappa Q,\qquad \rho(Q)=Q,
\]
then
\[
\begin{aligned}
 K_{\rm real}(Q,\Sigma_C)=\kappa Q\big[
 &(Y_\nu+Y_e)\Sigma_C\\
 &+(Y_u+Y_d)(1_4-\Sigma_C)\big].
\end{aligned}
\]
Thus the full-group real slice does not preserve the generic four-Yukawa
operator.  On the Standard-Model colour--lepton background
\[
 \Sigma_C=P_\ell,\qquad
 P_\ell=\operatorname{diag}(1,0,0,0),\qquad
 P_q=1-P_\ell,
\]
define
\[
\begin{aligned}
 A_\ell&:=Y_\nu+Y_e,&
 A_q&:=Y_u+Y_d,\\
 a_+&:=\operatorname{Tr}(A_\ell^\dagger A_\ell
                   +3A_q^\dagger A_q),\\
 b_+&:=\operatorname{Tr}((A_\ell^\dagger A_\ell)^2
                   +3(A_q^\dagger A_q)^2).
\end{aligned}
\]
For \(r^2=\|x\|_-^2\),
\[
\begin{aligned}
 \operatorname{Tr}_{\rm dir}
   (K_{\rm real}^\dagger K_{\rm real})
   &=2\kappa^2a_+r^2,\\
 \operatorname{Tr}_{\rm dir}
   ((K_{\rm real}^\dagger K_{\rm real})^2)
   &=2\kappa^4b_+r^4.
\end{aligned}
\]
The factor two is exactly
\(\operatorname{tr}_2(Q^\dagger Q)=2r^2\).
The invariants \(a_+,b_+\) contain interference terms such as
\(\operatorname{Tr}(Y_\nu^\dagger Y_e)\); they are not the standard
\(a,b\).

### 3.3 The post-breaking Standard-Model operator

After the \(T_{3R}\) direction and the colour--lepton line have been
selected, use
\[
 P_\pm=\frac{1\pm\sigma_3}{2}
\]
on \(2_R\).  The standard directed block is
\[
\boxed{
\begin{aligned}
 K_{\rm SM}(Q)={}&P_\ell\big(
   Y_\nu P_+Q+Y_eP_-Q\big)\\
 &+P_q\big(
   Y_uP_+Q+Y_dP_-Q\big).
\end{aligned}}
\]
Generation matrices commute with the weak matrices; the quark term carries
the identity on its three-dimensional colour support.

Because
\[
 QQ^\dagger=r^2\,1_2,\qquad P_+P_-=0,
\]
all up/down cross terms vanish in the finite trace:
\[
\begin{aligned}
 \operatorname{Tr}_{\rm dir}(K_{\rm SM}^\dagger K_{\rm SM})
   &=a\,r^2,\\
 \operatorname{Tr}_{\rm dir}
   ((K_{\rm SM}^\dagger K_{\rm SM})^2)
   &=b\,r^4.
\end{aligned}
\]
The self-adjoint particle pair doubles these traces, and the CPT pair
doubles them again.  Hence, with a radial factor \(v\),
\[
 \operatorname{Tr}_{\mathcal H_F}D_F(v)^2=4av^2,\qquad
 \operatorname{Tr}_{\mathcal H_F}D_F(v)^4=4bv^4
\]
before the Majorana sector is added.  Including it gives
\[
\begin{aligned}
 \operatorname{Tr}D_F(v,w)^2
  &=4av^2+2cw^2,\\
 \operatorname{Tr}D_F(v,w)^4
  &=4bv^4+2dw^4+8ev^2w^2,
\end{aligned}
\]
where
\[
\begin{aligned}
 c&=\operatorname{Tr}(M_R^\dagger M_R),\\
 d&=\operatorname{Tr}((M_R^\dagger M_R)^2),\\
 e&=\operatorname{Tr}(M_R^\dagger M_RY_\nu^\dagger Y_\nu).
\end{aligned}
\]
These are exactly the Y14 transfer identities in
`PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md:74-101`.

The projectors \(P_\pm,P_\ell\) are not invariant under the unbroken parent
group.  They are invariant under the selected Standard-Model subgroup.
They can be written covariantly in terms of right-breaking data, as in the
\(\Delta\)-projector lift of
`M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:210-265`.

## 4. Exact heat-kernel normalization

### 4.1 Unrescaled Standard-Model Higgs

The Higgs terms in the archived convention are
\[
\begin{aligned}
\mathcal L_{H,\rm raw}={}&
\frac{F_0}{2\pi^2}\left[
 a(D_\mu H)^\dagger D^\mu H
 +\frac a6 RH^\dagger H
 +b(H^\dagger H)^2
 +2eH^\dagger H\,w^2
\right]\\
&-\frac{\widehat F_2}{\pi^2}aH^\dagger H,
\end{aligned}
\]
while the Majorana singlet terms are
\[
\begin{aligned}
\mathcal L_{w,\rm raw}={}&
\frac{F_0}{2\pi^2}\left[
 \frac c2(\partial_\mu w)^2+\frac c{12}Rw^2+\frac d2w^4
\right]
-\frac{\widehat F_2}{2\pi^2}cw^2 .
\end{aligned}
\]
The exact source is
`tmp/arxiv_1304_8050/patisalam2.tex:1159-1183` and
`tmp/arxiv_1304_8050/patisalam2.tex:1213-1252`.

Thus
\[
 Z_H=\frac{F_0a}{2\pi^2},\qquad
 H_{\rm can}=\sqrt{Z_H}\,H
\]
gives the standard complex-doublet kinetic term
\[
 (D_\mu H_{\rm can})^\dagger D^\mu H_{\rm can}.
\]
The canonical coefficients are
\[
\boxed{
\begin{aligned}
 \mu_H^2&=\frac{2\widehat F_2}{F_0},\\
 \xi_H&=\frac16,\\
 \lambda_H&=\frac{2\pi^2b}{F_0a^2}.
\end{aligned}}
\]

For the real singlet convention
\(\frac12(\partial_\mu w_{\rm can})^2\), set
\[
 w_{\rm can}=\sqrt{\frac{F_0c}{2\pi^2}}\,w.
\]
Then, writing
\[
 V\supset
 -\frac12\mu_w^2w_{\rm can}^2
 +\frac{\lambda_w}{4}w_{\rm can}^4
 +\lambda_{Hw}H_{\rm can}^\dagger H_{\rm can}w_{\rm can}^2,
\]
one obtains
\[
\boxed{
\begin{aligned}
 \mu_w^2&=\frac{2\widehat F_2}{F_0},&
 \xi_w&=\frac16,\\
 \lambda_w&=\frac{4\pi^2d}{F_0c^2},&
 \lambda_{Hw}&=\frac{4\pi^2e}{F_0ac}.
\end{aligned}}
\]

### 4.2 The recurring factor-of-two convention

Write the two complex entries of \(H\) as four real fields without a
\(1/\sqrt2\):
\[
 H^\dagger H=\sum_Ax_A^2.
\]
Then
\[
 |D_\mu H|^2=\sum_A(D_\mu x_A)^2.
\]
If one instead wants four real fields \(\varphi_A\) with the convention
\[
 \frac12\sum_A(D_\mu\varphi_A)^2,
\]
then
\[
 \varphi_A=\sqrt{2Z_H}\,x_A
 =\frac{\sqrt{F_0a}}{\pi}x_A .
\]
This explains the alternative rescaling \(\sqrt{F_0a}/\pi\) often quoted
in spectral-action notation.  It is \(\sqrt2\) times the rescaling of the
complex doublet whose kinetic coefficient is one.

Equivalently, if a symbol \(H_{1/2}=\sqrt2H_{\rm can}\) is assigned kinetic
term \(\frac12|DH_{1/2}|^2\), the coefficient multiplying
\((H_{1/2}^\dagger H_{1/2})^2\) is
\[
 \lambda_{1/2}
 =\frac{\lambda_H}{4}
 =\frac{\pi^2b}{2F_0a^2}.
\]
The two conventions describe the same four real fields; their symbols
called "the quartic" differ by four.

### 4.3 Gauge normalization

The archived action has
\[
 \frac{F_0}{2\pi^2}g_2^2W_{\mu\nu}^aW^{a\mu\nu}.
\]
If this is normalized to
\(\frac14W_{\mu\nu}^aW^{a\mu\nu}\), then
\[
 \frac{F_0g_2^2}{2\pi^2}=\frac14,\qquad
 F_0=\frac{\pi^2}{2g_2^2}.
\]
In the complex-doublet convention,
\[
 \lambda_H=4g_2^2\frac b{a^2},
\]
whereas in the half-kinetic symbol convention
\[
 \lambda_{1/2}=g_2^2\frac b{a^2}.
\]
The gauge trace ratios themselves are transferred in
`PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md:50-72`.

## 5. Pullback to the metric four-vector

### 5.1 Standard post-breaking pullback

Let
\[
 Q(H)=\kappa\mathcal I_0(x),\qquad \kappa\in\mathbb R.
\]
Then
\[
 H^\dagger H=\kappa^2r^2,\qquad
 |D_\mu H|^2=\kappa^2|D_\mu x|_-^2,
\qquad r^2=\|x\|_-^2.
\]
The Higgs-sector pullback is
\[
\boxed{
\begin{aligned}
\mathcal L_{\rm pull}={}&
Z_H\kappa^2|D_\mu x|_-^2
+\frac{Z_H\kappa^2}{6}Rr^2\\
&-\frac{\widehat F_2a}{\pi^2}\kappa^2r^2
+\frac{F_0b}{2\pi^2}\kappa^4r^4
+\frac{F_0e}{\pi^2}\kappa^2r^2w^2 .
\end{aligned}}
\]

If \(x\) is promoted to a dynamical scalar, its standard complex-doublet
canonical image is
\[
 H_{\rm can}(x)=\sqrt{Z_H}\,\kappa H(x).
\]
The scale \(\kappa\) cancels from \(\mu_H^2\) and \(\lambda_H\) after
canonical rescaling.  It does **not** cancel from the relation between the
fixed metric background and the physical electroweak VEV.

For the actual metric background \(x_g=2\hat v\),
\[
 \mathcal I_0(x_g)=2\,1_2,\qquad H(x_g)=(0,2)^T.
\]
If
\[
 \langle H_{\rm can}\rangle=
 \begin{pmatrix}0\\v_{\rm EW}/\sqrt2\end{pmatrix},
\]
then
\[
 \boxed{\quad
 |\kappa|=\frac{v_{\rm EW}}{2\sqrt{2Z_H}}
 =\frac{\pi v_{\rm EW}}{2\sqrt{F_0a}}.
 \quad}
\]
This is a matching equation, not a geometric prediction.

If one additionally demands that the fixed metric radius coincide with the
nonzero stationary radius of the unrescaled spectral potential, then
\[
 H^\dagger H\big|_{\min}
 =\frac{\widehat F_2a}{F_0b}
\]
and, because \(\|2\hat v\|_-^2=4\),
\[
 \boxed{\quad
 \kappa^2=\frac{\widehat F_2a}{4F_0b}.
 \quad}
\]
Equivalently,
\[
 v_{\rm EW}^2=\frac{\widehat F_2a^2}{\pi^2b}.
\]
This conclusion uses the spectral potential and its moments; it is not
fixed by the metric representation or by the norm of \(\sigma_g\).

### 5.2 Literal Pati--Salam real-slice pullback

For \(\phi=\kappa Q=\rho(\phi)\), the doubled trace in Section 3.2 gives
\[
\begin{aligned}
 Z_+&=\frac{F_0}{\pi^2}\kappa^2a_+,\\
 m_{+,{\rm raw}}^2&=\frac{2\widehat F_2}{\pi^2}\kappa^2a_+,\\
 \beta_{+,{\rm raw}}&=\frac{F_0}{\pi^2}\kappa^4b_+.
\end{aligned}
\]
After canonical rescaling,
\[
\boxed{
 \mu_+^2=\frac{2\widehat F_2}{F_0},\qquad
 \lambda_+=\frac{\pi^2b_+}{F_0a_+^2}.}
\]
The free \(\kappa\) again cancels.  Therefore a scale choice cannot convert
this branch into the standard branch.  Equality of canonical quartics would
require the nongeneric condition
\[
 \frac{b_+}{a_+^2}=2\frac b{a^2},
\]
while equality of the operator would still fail because the fermions see
the sums \(Y_\nu+Y_e\) and \(Y_u+Y_d\).

### 5.3 Canonically normalized matched Pati--Salam EFT

The matched Y14 EFT uses
\[
 \mathcal L_{\rm kin,\Phi}
 =\operatorname{Tr}(D_\mu\Phi)^\dagger D^\mu\Phi
\]
(`M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:107-116`).
On
\(\Phi=\kappa\mathcal I_0(x)\),
\[
 \operatorname{Tr}(D_\mu\Phi)^\dagger D^\mu\Phi
 =2\kappa^2|D_\mu x|_-^2.
\]
Choosing \(\kappa=1/\sqrt2\) would make this coefficient one in the
\(x_A\) convention, but that is a normalization convention for an already
canonically rescaled EFT field.  It is not supplied by the metric
kinematics.

For the general bidoublet potential
\[
 V_\Phi=m_\Phi^2\operatorname{Tr}\Phi^\dagger\Phi
 +\lambda_{\Phi1}(\operatorname{Tr}\Phi^\dagger\Phi)^2
 +\lambda_{\Phi2}\operatorname{Tr}
   (\Phi^\dagger\Phi\Phi^\dagger\Phi),
\]
the exact real-slice pullback is
\[
\boxed{
 V_\Phi|_{\rm real}
 =2m_\Phi^2\kappa^2r^2
 +(4\lambda_{\Phi1}+2\lambda_{\Phi2})\kappa^4r^4.}
\]
The source potential and its one-light-doublet decoupling condition are in
`M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:158-189`.
The pullback fixes only the displayed combination of the two parent
quartics; it cannot reconstruct them separately.

## 6. Relation to the Y14 radial-slice notation

The two Y14 spectral manuscripts write
\[
 V(v,w)
 =-\kappa_{\rm tr}(4av^2+2cw^2)
 +\lambda_{\rm tr}(4bv^4+2dw^4+8ev^2w^2).
\]
The formula and invariants are in
`spectral_algebra_paper/y14_spectral_algebra.tex:1630-1651` and
`spectral_algebra_paper/y14_finite_geometry_extraction.tex:782-812`.

If
\[
 v^2=H^\dagger H,\qquad w^2=w_{\rm raw}^2
\]
and the symbols are converted to the archived heat-kernel convention term
by term, then
\[
\boxed{
 \kappa_{\rm tr}=\frac{\widehat F_2}{4\pi^2},\qquad
 \lambda_{\rm tr}=\frac{F_0}{8\pi^2}.}
\]
Consequently
\[
 \boxed{
 \mu_H^2=\frac{\kappa_{\rm tr}}{\lambda_{\rm tr}},
 \qquad
 \lambda_H=\frac{b}{4a^2\lambda_{\rm tr}}}
\]
in the standard complex-doublet convention.

Therefore the coefficient \(\lambda_{\rm tr}\) multiplying
\(\operatorname{Tr}D_F^4\) is not automatically the canonically normalized
Higgs quartic \(\lambda_H\).  If the number \(0.0176\) is intended as
\(\lambda_{\rm tr}\), the second boxed conversion must be applied.  If it
is intended as the canonical \(\lambda_H\), it must not also be substituted
for \(\lambda_{\rm tr}\).

This distinction is not resolved by the representation dictionary.  The
spectral-algebra manuscript itself says that making its
\(\kappa,\lambda\) geometric in its normalization is a matching exercise
(`spectral_algebra_paper/y14_spectral_algebra.tex:1654-1671`).
The finite-geometry manuscript later uses the boundary quadratic
\(\kappa=c_FM_{\rm KK}^2\) and a separate \(\lambda_q\) range
(`spectral_algebra_paper/y14_finite_geometry_extraction.tex:868-890`).
Those are matched effective coefficients, not automatically
\(\widehat F_2/(4\pi^2)\) and \(F_0/(8\pi^2)\).

## 7. Optional \(\nu\)--\(\Delta\) composite

The direct metric intertwiner above does not require the fibre-spinor
scalar.  Keep the optional construction separate:
\[
 \Phi_{\nu\Delta}
 =\frac1{v_R}P_1(N_L\otimes\Delta_R^\dagger)
 \in(1,2,2),
\]
where \(P_1\) is the multiplicity-one \(SU(4)\)-singlet projection.

If it is substituted for \(Q\) in the finite operator, then
\[
 D_\mu\Phi_{\nu\Delta}
 =\frac1{v_R}P_1\!\left[
 (D_\mu N_L)\Delta_R^\dagger+
 N_L(D_\mu\Delta_R)^\dagger\right].
\]
Thus:

- the kinetic term contains \(N_L\), \(\Delta_R\), and mixed derivatives;
- the spectral quartic in \(\Phi\) becomes an eighth-order polynomial in
  the two fundamental scalar fields divided by \(v_R^4\);
- the finite Yukawa operator is higher-dimensional before
  \(\Delta_R\) condenses;
- after
  \(\langle\Delta_R\rangle=v_Re_{\nu_R}\), one column reduces to the
  fibre-spinor doublet with an additional Clebsch and wave-function
  coefficient.

No factor in Sections 4--6 can be transferred to this composite without
also specifying the normalization of \(P_1\), \(Z_\nu\), \(Z_\Delta\), and
the heavy-field matching.  The composite is a possible EFT completion, not
part of the direct metric-to-finite-operator theorem.

## 8. What the metric data do and do not fix

The metric construction fixes:

1. the real four-vector \(R_-^4\);
2. its \(Spin(4)\) action and quaternionic real structure;
3. the unique real intertwiner class
   \(\mathcal I_\kappa\);
4. the relative norm
   \(\frac12\operatorname{tr}_2Q^\dagger Q=\|x\|_-^2\);
5. the geometric background \(2\hat v\) and its neutral electroweak
   direction.

It does not fix:

1. the dimensionful conversion \(\kappa\) from a metric component to a
   finite Dirac fluctuation;
2. whether the metric section is integrated over as a scalar field;
3. the right-breaking projector \(P_+\) before a Wilson/\(\Delta_R\)
   direction is selected;
4. the cutoff data \(F_0,\widehat F_2\);
5. the Yukawa invariants \(a,b,c,d,e\);
6. the distinction between the trace-polynomial quartic
   \(\lambda_{\rm tr}\) and the canonical Higgs quartic;
7. the equality of a metric-bundle kinetic term with the spectral
   finite-one-form kinetic term.

The monolith itself records the hierarchy and propagation issue at
`sm_from_lorentzian_metrics_standalone_clean.tex:7695-7713`.
Product equivalence explicitly transfers the standard spectral action but
does not derive the cutoff function or Yukawa matrices at
`PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md:103-123`.

## 9. Theorem and no-go

> **Theorem (explicit real metric--bidoublet intertwiner).**
> At \(\lambda_{\rm DW}=-1/2\), equip \(R_-^4\) with
> \(-G_{-1/2}\).  The map
> \[
>  x_0\hat v+x_jf_{0j}\longmapsto
>  x_0\,1_2+i x_j\sigma_j
> \]
> is a \(Spin(4)\)-equivariant isometry onto the fixed real form of
> \((2_R,\bar2_L)\) when the latter carries the norm
> \(\frac12\operatorname{tr}_2Q^\dagger Q\).  It commutes with
> \(\rho(Q)=\sigma_2\bar Q\sigma_2\) and is unique up to a real scale.
> Composing it with the parent block
> \(K(\phi,\Sigma_C)\), its adjoint, and its CPT image gives an explicit
> self-adjoint, odd, real finite-operator map.

> **No-go (full Pati--Salam identity versus the generic Higgs operator).**
> On the image of the real intertwiner,
> \(\rho(\phi)=\phi\).  Hence the parent operator depends on
> \(Y_\nu+Y_e\) and \(Y_u+Y_d\), with finite invariants \(a_+,b_+\).
> The generic reduced Standard-Model operator instead depends separately on
> \(Y_\nu,Y_e,Y_u,Y_d\), with invariants \(a,b\).  No choice of the overall
> scale \(\kappa\) changes these operator blocks or converts
> \(\lambda_+=\pi^2b_+/(F_0a_+^2)\) into
> \(\lambda_H=2\pi^2b/(F_0a^2)\) generically.  A right-breaking projector,
> an additional real bidoublet, or an equivalent spurion is necessary.

> **Corollary (post-breaking normalization).**
> Once \(P_\pm\) and \(P_\ell\) are selected, the map
> \[
>  Q\mapsto
>  Y_\nu P_+Q+Y_eP_-Q
> \quad\oplus\quad
>  Y_uP_+Q+Y_dP_-Q
> \]
> is Standard-Model equivariant and reproduces the transferred finite
> operator.  In the archived heat-kernel convention its canonical
> normalization is exactly
> \[
> H_{\rm can}
> =\sqrt{\frac{F_0a}{2\pi^2}}\,H,\qquad
> \mu_H^2=\frac{2F_2\Lambda^2}{F_0},\qquad
> \lambda_H=\frac{2\pi^2b}{F_0a^2}.
> \]
> The metric supplies the direction and quaternion norm, but not the
> remaining scale or spectral moments.

## 10. Manuscript-ready recommendation

Use the following precise statement:

> The metric electroweak four-vector has a canonical quaternionic
> realization
> \(Q(x)=x_0 1_2+i x_j\sigma_j\), unique up to real scale and satisfying
> \(\rho(Q)=Q\) and
> \(\frac12\operatorname{tr}Q^\dagger Q=\|x\|^2\).
> This realizes the metric order parameter as a real direction in the
> Pati--Salam bidoublet.  It does not identify the full parent finite
> one-form with the metric: on the real slice the parent Yukawa blocks
> collapse to \(Y_\nu+Y_e\) and \(Y_u+Y_d\).  After the right-breaking
> direction is chosen, the projectors \(P_\pm\) split
> \(Q=\phi_H+\widetilde\phi_H\) and recover the standard four-Yukawa
> operator.  The resulting canonical Higgs field is
> \(H_{\rm can}=\sqrt{F_0a/(2\pi^2)}\,H\), with
> \(\lambda_H=2\pi^2b/(F_0a^2)\).  The metric fixes the orientation and
> relative quaternion trace; the conversion scale, heat-kernel moments,
> and dynamical identification remain matching data.

## 11. Exact source anchors

- Metric four-vector, DeWitt signs, and normalized basis:
  `sm_from_lorentzian_metrics_standalone_clean.tex:770-806`,
  `sm_from_lorentzian_metrics_standalone_clean.tex:1279-1293`.
- Metric background and neutral component:
  `sm_from_lorentzian_metrics_standalone_clean.tex:7477-7512`.
- Metric-versus-propagating-scalar caveat:
  `sm_from_lorentzian_metrics_standalone_clean.tex:7695-7713`.
- Parent finite operator and
  \(\widetilde\phi=\sigma_2\bar\phi\sigma_2\):
  `tmp/arxiv_1304_8050/patisalam2.tex:761-805`.
- Explicit Standard-Model truncation and the two Yukawa-weighted rows:
  `tmp/arxiv_1304_8050/patisalam2.tex:1099-1183`.
- Heat-kernel moments and parent action:
  `tmp/arxiv_1304_8050/patisalam2.tex:840-890`,
  `tmp/arxiv_1304_8050/patisalam2.tex:995-1063`.
- Reduced Higgs kinetic, mass, curvature, portal, and quartic coefficients:
  `tmp/arxiv_1304_8050/patisalam2.tex:1213-1252`.
- Y14 finite block order, real structure, and Yukawa pattern:
  `spectral_algebra_paper/y14_spectral_algebra.tex:862-947`.
- Y14 trace invariants and full finite traces:
  `PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md:74-101`.
- Y14 radial-slice potential and open moment matching:
  `spectral_algebra_paper/y14_spectral_algebra.tex:1630-1671`,
  `spectral_algebra_paper/y14_finite_geometry_extraction.tex:782-890`.
- Compact parent scalar potential:
  `Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:67-104`.
- Canonical matched Pati--Salam kinetic/potential and covariant
  \(\Delta\)-projector lift:
  `M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:107-189`,
  `M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:210-265`.
