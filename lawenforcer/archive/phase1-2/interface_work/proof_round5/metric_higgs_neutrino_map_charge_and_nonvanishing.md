# Metric--Higgs neutrino map: charge theorem and nonvanishing no-go

## Verdict

Two logically different statements must be separated.

1. The metric four-vector has an explicit nonzero Pati--Salam bidoublet
   intertwiner, and the neutrino Clebsch channel is nonzero.
2. The corresponding physical finite-Dirac block contains the independent
   coefficient \(Y_\nu\).  The present geometry does not force
   \(Y_\nu\ne0\), so it does not prove a nonzero generation-space neutrino
   map.

The exact operator at the metric background has the form

\[
\boxed{
D_{\nu,H}(\sigma_g)
=\kappa\,Y_\nu P_+Q(\sigma_g),}
\]

where \(P_+Q(\sigma_g)\ne0\).  Therefore

\[
\boxed{
D_{\nu,H}(\sigma_g)\ne0
\iff
\kappa\ne0\ \text{and}\ Y_\nu\ne0.}
\]

Neither inequality is currently derived.

The charge bookkeeping closes conditionally under the common-support
hypothesis \(H_{\rm int}\), an all-left convention and one common external
coefficient \(K\).  If the bare \(\Delta\) line has nonzero Wilson degree
\(d\), the descended Majorana pairing on \(K\) has charge

\[
s_M=2d.
\]

For a globally neutral/dressed metric Higgs, together with the corresponding
charged coefficient coupling, the Dirac pairing has charge

\[
s_D=d.
\]

Thus \(s_M\ne s_D\).  The explicit joint-closure source has \(d=1\), giving
\((s_M,s_D)=(2,1)\).  A **global** inversion of every Wilson, family and
coefficient-line label gives \(d=2\) and the monolith-oriented
\((1,2)\).

The required inverse-character descent of the metric component has not yet
been constructed.  If the bare metric Wilson eigencomponent is used instead,
then \(s_D=0\), which is still distinct from \(s_M=2d\).

---

## 1. The nonzero kinematic intertwiner

Let \(R_-^4\) be the negative DeWitt four-vector and let
\(\mathbb H^\rho\subset M_2(\mathbb C)\) be the quaternionic real slice.
The explicit map

\[
\mathcal I_0:R_-^4\longrightarrow\mathbb H^\rho,
\qquad
\mathcal I_0(x_0,x_1,x_2,x_3)
=x_0\,1_2+i\sum_{j=1}^3x_j\sigma_j
\]

is \(G_{\rm PS}\)-equivariant, reality preserving and isometric in the
normalization

\[
\frac12\operatorname{tr}_2
\bigl(\mathcal I_0(x)^\dagger\mathcal I_0(x)\bigr)
=\sum_{A=0}^3x_A^2.
\]

In particular it is nonzero.  The metric background is
\(\sigma_g=2\hat v\ne0\), so

\[
Q(\sigma_g):=\mathcal I_0(\sigma_g)\ne0
\]

and its neutrino row after right breaking obeys

\[
P_+Q(\sigma_g)\ne0.
\]

There is also a unique nonzero Pati--Salam representation channel:

\[
(\mathbf4,\mathbf2,\mathbf1)
\otimes
(\bar{\mathbf4},\mathbf1,\mathbf2)
\otimes
(\mathbf1,\mathbf2,\mathbf2)
\longrightarrow\mathbf1.
\]

Indeed

\[
\mathbf4\otimes\bar{\mathbf4}\supset\mathbf1,\qquad
\mathbf2\otimes\mathbf2\supset\mathbf1
\]

with multiplicity one in each weak factor.  Evaluation on the lepton
colour line, the active left-neutrino line, the active \(N^c\) line and the
electrically neutral metric component is nonzero.  This proves the
existence and nonvanishing of the Clebsch/intertwiner channel.

It does not determine the coefficient multiplying that channel.

---

## 2. Operator factorization and exact nonvanishing criterion

After the \(SU(2)_R\) direction is selected, the finite operator is

\[
\phi_H=P_+Q(H),\qquad
\widetilde\phi_H=P_-Q(H).
\]

On the neutrino block, the family-dependent part is the independent
matrix \(Y_\nu\).  Allowing the real conversion scale \(\kappa\), the
operator is

\[
D_{\nu,H}(x)
=\kappa\,Y_\nu P_+Q(x).
\]

At \(x=\sigma_g\), the final factor is a fixed nonzero Clebsch map.  A
tensor product with a nonzero finite-dimensional map is zero exactly when
its other factor is zero, so

\[
D_{\nu,H}(\sigma_g)\ne0
\iff
\kappa Y_\nu\ne0
\iff
\kappa\ne0\text{ and }Y_\nu\ne0.
\]

The kinematic intertwiner fixes its relative quaternion norm but is unique
only up to the real scale \(\kappa\).  Independently, the finite spectral
triple permits arbitrary \(Y_\nu\), including zero.

---

## 3. Exact countermodel

At one generation choose

\[
\kappa=1,\qquad
Y_\nu=0,\qquad
Y_e=Y_u=Y_d=1.
\]

This satisfies the grading, reality, self-adjointness and first-order
conditions of the finite operator.  The standard spectral invariants remain

\[
\begin{aligned}
a&=
|Y_\nu|^2+|Y_e|^2+3|Y_u|^2+3|Y_d|^2=7,\\
b&=
|Y_\nu|^4+|Y_e|^4+3|Y_u|^4+3|Y_d|^4=7.
\end{aligned}
\]

Hence

\[
Z_H=\frac{7F_0}{2\pi^2}>0
\]

when \(F_0>0\), and the Higgs kinetic and quartic terms are nonzero, while

\[
D_{\nu,H}(\sigma_g)=0.
\]

Thus a nonzero metric order parameter and a nontrivial Higgs spectral
action do not force a nonzero neutrino map.

Even imposing the Pati--Salam quark--lepton matching
\(Y_\nu=Y_u\) does not force activation.  The choice

\[
Y_\nu=Y_u=0,\qquad Y_e=Y_d=1
\]

has

\[
a=b=4>0
\]

and therefore retains a nonzero Higgs kinetic/quartic sector while the
neutrino block vanishes.  Pati--Salam matching proves nonvanishing only
after the independent input \(Y_u\ne0\).

The transferred Pati--Salam scalar potential gives a second countermodel:
\(k^\nu=0\) is allowed, and the configuration

\[
\Delta=0,\qquad
\Sigma=0,\qquad
\phi=\frac{\sqrt\mu}{k^u+k^d}I_2
\]

attains the exact global lower bound independently of \(k^\nu\).  Vacuum
selection therefore does not repair the missing neutrino coefficient.

---

## 4. Total characters versus external-family charges

Let \(\Gamma=\mathbb Z_3\), written additively, and let

\[
K=\bigoplus_{a\in\mathbb Z_3}K_a\otimes\chi_a
\]

be the common external family coefficient.  The formulas in this section
assume the common-support relation \(H_{\rm int}\), use all-left fields, and
refer to the actual scalar or conjugate scalar appearing in the vertex.
They are not a proof that the required physical maps have already been
constructed on this same \(K\).

Write the fixed Wilson degrees of the active internal lines as

\[
l=\deg_W(\nu_L),\qquad
r=\deg_W(N^c),\qquad
d=\deg_W(\Delta).
\]

The charge-conjugate common-support identification gives

\[
r=-d,
\]

and the chosen left-neutrino line has

\[
l=0.
\]

The full field in family sector \(a\) has total degree \(l+a\) or \(r+a\).
The target charge of a bilinear on \(K\) must be computed only after the
fixed internal degrees and all scalar dressings have been included.

---

## 5. Dressed Majorana charge

The inverse-character field is

\[
\widehat\Delta\in\ell_{-d}\otimes E_\Delta.
\]

Its total holonomy is zero.  Its quadratic composite

\[
H(\widehat\Delta)
\sim(k^R)^*\widehat\Delta^{\,2}
\]

also has total holonomy zero.

For external family sectors \(a,b\), the full Majorana vertex has degree

\[
(r+a)+(r+b)+0.
\]

Invariance therefore requires

\[
a+b=-2r=2d.
\]

Thus the induced bilinear on \(K\) is

\[
\boxed{
B_M:K\otimes K\longrightarrow\chi_{2d}.}
\]

The scalar's total neutrality does not make this an external charge-zero
form.  The fixed \(N^c\) Wilson shifts remain.

---

## 6. General Dirac charge formula

Let \(t_\Phi\) denote the **total** deck degree of the actual scalar (or
conjugate scalar) used in the all-left Dirac vertex, including both its
internal Wilson eigenvalue and any coefficient-line dressing.  The full
vertex has degree

\[
(l+a)+(r+b)+t_\Phi.
\]

Invariance gives

\[
\boxed{
s_D:=a+b=-(l+r+t_\Phi).}
\]

Using \(l=0\) and \(r=-d\),

\[
\boxed{s_D=d-t_\Phi.}
\]

This single formula distinguishes the physical cases that were previously
mixed.

### 6.1 Descended/global-neutral metric component

If an inverse-character line and its charged coefficient coupling are
supplied so that the physical metric component appearing in the vertex has
total degree

\[
t_\Phi=0,
\]

then

\[
\boxed{s_D=d.}
\]

Together with \(s_M=2d\), and \(d\ne0\),

\[
\boxed{s_M\ne s_D.}
\]

For \(d=2\), this gives

\[
(s_M,s_D)=(1,2),
\]

while the source orientation \(d=1\) gives \((2,1)\).  These are the same
result only under a global inversion of all labels, not by relabelling one
operator in isolation.

### 6.2 Bare metric Wilson eigencomponent

The electrically neutral metric component is not automatically
deck-neutral.  For

\[
W_R=\operatorname{diag}(\omega,\omega^2),
\]

the \(m_R=+\tfrac12\) component has internal degree \(1\), and its conjugate
has degree \(2\).  In the active Pati--Salam invariant the bare scalar
degree \(h\) satisfies

\[
l+r+h=0.
\]

Thus \(t_\Phi=h\) and

\[
\boxed{s_D=0.}
\]

This is still distinct from \(s_M=2d\), but it is not the monolith's
external charge-\(d\) texture.

### 6.3 Untwisted propagating \(\nu\)-Higgs

The monolith separately introduces an untwisted fibre-spinor Higgs with
\(t_\Phi=0\).  It therefore gives \(s_D=d\), but it is not the metric
order parameter.  The two fields lie in inequivalent
\(\operatorname{Spin}(10)\) representations and cannot be identified by a
\(\operatorname{Spin}(10)\)-equivariant map.  Treating them as one field
would be an additional low-energy matching hypothesis.

---

## 7. Status of the metric descent

The existing metric--operator theorem is fibrewise and
\(G_{\rm PS}\)-equivariant.  It does not construct the global inverse-line
lift

\[
\widehat\Phi_g\in\ell_{-h}\otimes E_\Phi
\]

nor solve a finite-action equation for that lift.  Consequently:

- the algebraic bare-component vertex has charge \(s_D=0\);
- the desired charge \(s_D=d\) follows if the inverse-character descent is
  added, shown to preserve the nonzero metric section, and supplied with
  the corresponding charged coefficient coupling;
- the distinctness from \(s_M=2d\) holds in either case;
- the physical nonvanishing still requires \(\kappa Y_\nu\ne0\).

A standalone paper should state which scalar object is used before quoting
a family texture.

The “charge-balanced” convention in the separate spectral drafts can be
reconciled with the external-charge convention only by an affine shift.
If their labels are total fermion degrees

\[
c=r+a,
\]

then a condition such as \(c_i+c_j=0\) becomes

\[
a_i+a_j=-2r=2d
\]

on the external coefficient.  If their displayed \(q\)'s are instead meant
to be the unshifted external characters, their charge-zero texture remains
different.  The labels cannot be transferred between the two conventions
without stating this shift.

---

## 8. Strongest conditional nonvanishing theorem

The following implication is valid:

\[
\boxed{
\kappa\ne0,\qquad
Y_\nu=Y_u,\qquad
Y_u\ne0
\quad\Longrightarrow\quad
D_{\nu,H}(\sigma_g)\ne0.}
\]

The equality \(Y_\nu=Y_u\) requires the pure \(SU(4)\)-singlet
Pati--Salam/\(\operatorname{Spin}(10)\) operator with no brane or
right-breaking correction.  The inequality \(Y_u\ne0\) is either the
empirical top-mass input or a new vertical-Dirac nondegeneracy hypothesis.
Pati--Salam covariance alone still permits

\[
Y_\nu=Y_u=0.
\]

This conditional theorem therefore cannot serve as a first-principles
generation selector without one additional activation input.

---

## 9. Source anchors

- `interface_work/proof_round2/higgs_operator_normalization.md`, Sections
  2--5 and 8--10: explicit nonzero metric/bidoublet intertwiner, finite
  operator and normalization.
- `interface_work/joint_nuR_closure.md`, lines 180--260, 898--914 and
  1012--1037: charge-conjugate support and total neutrality of the dressed
  \(\Delta\) composite.
- `spectral_algebra_paper/y14_spectral_algebra.tex`, lines 965--1003:
  inherited kinematics and arbitrary one-generation mass parameters.
- Same source, lines 1006--1021: arbitrary generation matrices.
- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 7123--7155 and
  7480--7512: Wilson eigenvalues and metric Higgs component.
- Same source, lines 7760--7788 and 20766--20808: the metric order parameter
  and propagating \(\nu\)-Higgs are distinct.
- Same source, lines 22712--22741: the geometric \(T\)-tensor channel is
  coloured; the electroweak channel requires an unmatched mediator.
- `Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md`, lines 149--229:
  exact potential countermodel allowing \(k^\nu=0\).
