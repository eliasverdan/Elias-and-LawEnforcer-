# Higgs/metric-order-parameter dictionary

## Purpose and bottom line

This note fixes the scalar terminology and the precise interface needed to
combine the metric-bundle monolith with the Pati--Salam and Standard-Model
spectral-action results in one standalone paper.

The decisive conclusions are:

1. The full metric vector \(\mathbf{10}\) and the fibre spinor
   \(\mathbf{16}\) are inequivalent.  In particular, the propagating
   fibre-spinor doublet cannot be linearly identified with the metric section
   at the Pati--Salam scale.
2. The electroweak summand of the metric vector and the parent spectral
   bidoublet are the same **complex Pati--Salam representation**:
   \[
      (\mathbf{10})|_{G_{\rm PS}}
      =(\mathbf6,\mathbf1,\mathbf1)\oplus
        (\mathbf1,\mathbf2,\mathbf2),\qquad
      \phi\in(\mathbf1,\mathbf2,\mathbf2).
   \]
   Their intertwiner space is one-dimensional.  This permits a
   unique-up-to-scale kinematic alignment, but it does not prove that the two
   objects are one field.
3. After restriction to the Standard Model, the surviving fibre-spinor
   doublet \(h_\nu\in(\mathbf1,\mathbf2)_{-1/2}\) has the conjugate quantum
   numbers of the conventional spectral Higgs
   \(H_F\in(\mathbf1,\mathbf2)_{+1/2}\).  They are related by the
   \(SU(2)\)-equivariant **antilinear** map
   \(h_\nu\mapsto i\sigma_2h_\nu^*\), not by a complex-linear
   Pati--Salam map.
4. The conservative manuscript dictionary is therefore
   \[
      \boxed{\quad
      \Phi=\Phi_0+h_F^{\rm PS},\qquad
      \Phi_0=\kappa\,I(\sigma_g)
      =v_F\,\frac{I(\sigma_g)}{\|I(\sigma_g)\|}\quad}
   \]
   with \(I\) the unique Pati--Salam intertwiner.  The metric section
   \(\sigma_g\) fixes the direction of the spectral bidoublet background;
   the coefficient \(\kappa\), the physical scale \(v_F\), and the dynamical
   fluctuation \(h_F^{\rm PS}\) are not thereby derived.
5. A stronger single-propagating-doublet statement can be made only as a
   matching condition below the right-breaking scale:
   \[
      H_F=\zeta\,i\sigma_2h_\nu^* .
   \]
   Its wave-function normalization, operator embedding, threshold matching,
   and absence of double counting remain to be proved.

These statements preserve the monolith's two-object result while exposing
the exact, narrower identification that the spectral-action paper permits.

## 1. Source-bound inventory

Throughout this note representations are ordered as
\[
   G_{\rm PS}=SU(4)_C\times SU(2)_L\times SU(2)_R.
\]
The spectral scalar-potential record instead writes weak factors first, so
\((2_R,\bar2_L,1)\) there is \((1,\bar2_L,2_R)\) here.  Since the
\(SU(2)\) fundamental is pseudoreal, \(\bar{\mathbf2}\simeq\mathbf2\)
through the invariant epsilon tensor.

| Symbol | Origin and status | \(G_{\rm PS}\) representation | Standard-Model content relevant here |
|---|---|---|---|
| \(\sigma_g\) | Metric section in \(R_-^4\subset\mathbf{10}\); an algebraic, non-propagating order parameter in the current monolith | Real form of \(M_\mathbb C=(\mathbf1,\mathbf2,\mathbf2)\) | \(H_g\in(\mathbf1,\mathbf2)_{+1/2}\) together with its reality-related conjugate |
| \(\nu\) | Fibre-spinor-valued spacetime scalar; propagating according to the monolith | \(\mathbf{16}\to N_L\oplus N_R^c=(\mathbf4,\mathbf2,\mathbf1)\oplus(\bar{\mathbf4},\mathbf1,\mathbf2)\) | The Wilson-zero-mode sector includes \(h_\nu\in(\mathbf1,\mathbf2)_{-1/2}\) |
| \(\Delta_R\) | Parent spectral Majorana one-form; its pointed neutral line is the right-breaking direction | \((\mathbf4,\mathbf1,\mathbf2)\), up to the manuscript's CPT/conjugation convention | A selected component has \((B-L,T_{3R})=(-1,+1/2)\) |
| \(\phi\) or \(\Phi\) | Parent spectral bidoublet entering the generalized finite fluctuation | \((\mathbf1,\mathbf2,\mathbf2)\) | Restricts to electroweak doublet columns after \(SU(2)_R\) breaking |
| \(H_F\) | Reduced self-adjoint finite one-form | one complex \((\mathbf1,\mathbf2)_{+1/2}\), in the conventional \(H\) convention | Four real scalar directions; no extra Majorana singlet |

Exact source anchors:

- The metric bidoublet and its
  \((\mathbf2)_{+1/2}\oplus(\mathbf2)_{-1/2}\) decomposition are stated in
  `sm_from_lorentzian_metrics_standalone_clean.tex:7425-7468`.
  The metric's pre-reduction stabilizer is \(SU(2)_{\rm diag}\), not the
  Standard-Model subgroup, in
  `sm_from_lorentzian_metrics_standalone_clean.tex:18713-18745`.
- The monolith explicitly distinguishes the vector-\(\mathbf{10}\) metric
  object from the spinor-\(\mathbf{16}\) propagating object in
  `sm_from_lorentzian_metrics_standalone_clean.tex:7760-7788`.
- The chiral branching
  \(\mathbf{16}\to(\mathbf4,\mathbf2,\mathbf1)\oplus
  (\bar{\mathbf4},\mathbf1,\mathbf2)\), together with its CPT copy, is in
  `short_paper/metric_bundle_condensed.tex:258-274`.
- The fibre-spinor section and its structural status are in
  `sm_from_lorentzian_metrics_standalone_clean.tex:20664-20719`; its
  \(h_\nu=(\mathbf1,\mathbf2)_{-1/2}\) zero mode is in
  `sm_from_lorentzian_metrics_standalone_clean.tex:20766-20818`; and its
  covariant kinetic term is in
  `sm_from_lorentzian_metrics_standalone_clean.tex:22889-22909`.
- The parent fields
  \(\phi\in(2_R,\bar2_L,1)\),
  \(\Delta\in(2_R,1_L,4)\), and
  \(\Sigma\in(1,1,1\oplus15)\), including their occurrence in the
  generalized fluctuation, are recorded in
  `Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:5-13` and
  `Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:33-65`.
- The full complex eight-component \(\Delta\) orbit and the fact that the
  pointed neutrino direction is only one decomposable component are in
  `PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md:69-83`.
- The reduced self-adjoint one-form space has four real directions, exactly
  one complex Higgs doublet, in
  `FINITE_ONE_FORM_BREAKING_GATE_v94.md:18-23` and
  `FINITE_ONE_FORM_BREAKING_GATE_v94.md:39-55`.
  Product equivalence transfers the same result in
  `spectral_algebra_paper/y14_spectral_algebra.tex:976-990`.

## 2. Pati--Salam equivariance: theorem and no-go

Let
\[
  M_\mathbb C=(\mathbf1,\mathbf2,\mathbf2),\qquad
  \Phi_{\rm PS}=(\mathbf1,\mathbf2,\mathbf2),
\]
where \(M_\mathbb C\) is the complexification of the metric
\(R_-^4\) summand.  Let
\[
  N_L=(\mathbf4,\mathbf2,\mathbf1),\qquad
  N_R^c=(\bar{\mathbf4},\mathbf1,\mathbf2).
\]

### Proposition 1: unique metric--spectral alignment

There is a one-complex-dimensional intertwiner space
\[
  \operatorname{Hom}_{G_{\rm PS},\mathbb C}
       (M_\mathbb C,\Phi_{\rm PS})\simeq\mathbb C .
\]

This is Schur's lemma: both spaces are the same irreducible complex
\(G_{\rm PS}\)-module.  The only convention in constructing an explicit
map is the \(SU(2)\) epsilon used to turn \(\bar{\mathbf2}_L\) into
\(\mathbf2_L\).  Thus an intertwiner \(I\) is unique up to an overall
nonzero complex number.

This does **not** establish field identity:

- the statement applies to the electroweak
  \((\mathbf1,\mathbf2,\mathbf2)\) summand, not to an isomorphism of the
  full \(SO(10)\) vector with the spectral field;
- \(\sigma_g\) is a real four-component metric order parameter, while the
  parent scalar record treats \(\phi\) as a complex bidoublet and defines
  \(\widetilde\phi=\sigma_2\bar\phi\sigma_2\), without asserting the
  fixed-real-slice condition \(\widetilde\phi=\phi\)
  (`Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:33-46`);
- the monolith calls \(\sigma_g\) non-propagating, whereas a finite
  inner fluctuation obtains kinetic and potential terms from the spectral
  action;
- no cited result constructs a bundle/operator map from a metric
  perturbation to the represented finite one-form in
  \(\operatorname{End}(\mathcal H_F)\).

At present the justified use of \(I\) is therefore alignment:
\[
   \Phi_0=\kappa I(\sigma_g),
\]
not \(\Phi\equiv\sigma_g\).

### Proposition 2: no Pati--Salam linear map from the fibre spinor

There is no nonzero complex-linear Pati--Salam map from either chiral
spinor summand to the bidoublet:
\[
\begin{aligned}
 \operatorname{Hom}_{G_{\rm PS},\mathbb C}(N_L,\Phi_{\rm PS})&=0,\\
 \operatorname{Hom}_{G_{\rm PS},\mathbb C}(N_R^c,\Phi_{\rm PS})&=0.
\end{aligned}
\]

The first source carries a nontrivial \(SU(4)\) fundamental and no
\(SU(2)_R\) doublet; the second carries a nontrivial
\(\bar{\mathbf4}\), no \(SU(2)_L\) doublet.  Neither is isomorphic to
\((\mathbf1,\mathbf2,\mathbf2)\).  Consequently no literal relation of
the form \(\Phi=L\nu\) can be Pati--Salam equivariant.

This is the Pati--Salam version of the stronger \(SO(10)\) obstruction in
`sm_from_lorentzian_metrics_standalone_clean.tex:7760-7788` and
`scripts/131_higgs_identity_metric_vs_nu.py:143-203`.

### Proposition 3: the right-breaking multiplets can match only up to CPT

The spectral \(\Delta_R=(\mathbf4,\mathbf1,\mathbf2)\) is
representation-equivalent to the physical right-spinor multiplet in the
total Majorana/CPT carrier.  In the all-left-handed convention used for
\(\mathbf{16}\), it is the conjugate of \(N_R^c\).  Thus
\[
  \operatorname{Hom}_{G_{\rm PS},\mathbb C}
    (\Delta_R,\overline{N_R^c})\simeq\mathbb C .
\]

This permits a representation-level identification of the two *full*
multiplets after the CPT convention is fixed.  It does not yet identify
their sections, boundary conditions, kinetic normalizations, or potentials.
Nor is the selected \(\nu_R\) line itself Pati--Salam invariant: the parent
calculus restores its full orbit
(`PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md:69-83`), while the bridge
point has the stated charges and only a stabilizer/equalizer
(`spectral_algebra_paper/y14_spectral_algebra.tex:1602-1616`).

### Optional nonlinear completion

Although no linear map \(\nu\to\Phi_{\rm PS}\) exists, there is one
Pati--Salam-equivariant **bilinear** channel if the right-breaking
multiplet is also used:
\[
\begin{aligned}
 N_L\otimes\Delta_R^\dagger
  &=(\mathbf4,\mathbf2,\mathbf1)\otimes
    (\bar{\mathbf4},\mathbf1,\mathbf2)\\
  &=(\mathbf1,\mathbf2,\mathbf2)
    \oplus(\mathbf{15},\mathbf2,\mathbf2).
\end{aligned}
\]
The singlet in
\(\mathbf4\otimes\bar{\mathbf4}=\mathbf1\oplus\mathbf{15}\) occurs once, so
\[
 \dim_\mathbb C\operatorname{Hom}_{G_{\rm PS}}
   (N_L\otimes\Delta_R^\dagger,\Phi_{\rm PS})=1.
\]
Let \(P_1\) denote this unique singlet projection.  Then
\[
   \Phi_{\nu\Delta}:=
     \frac{1}{v_R}\,P_1(N_L\otimes\Delta_R^\dagger)
\]
is a dimension-one bidoublet if both scalar factors have canonical
four-dimensional mass dimension one.

This does not overturn the monolith's two-field no-go.  The tests in
`scripts/131_higgs_identity_metric_vs_nu.py:216-271` exclude the
light--light \(h_\nu h_\nu\) channel and the direct
\(\mathbf{16}\otimes\bar{\mathbf{16}}\) vector channel.  The expression
above instead uses a second, heavy right-breaking field and becomes
effectively linear only after it condenses.  It is therefore a possible
composite/EFT interface, not an identity of the original fields and not a
result already proved in either paper.

## 3. Restriction to the Standard Model

After \(SU(2)_R\to U(1)_{T_{3R}}\) and the right-neutrino selection,
\[
  M_\mathbb C\longrightarrow
  (\mathbf1,\mathbf2)_{+1/2}\oplus
  (\mathbf1,\mathbf2)_{-1/2}.
\]
The real structure on the metric bidoublet relates these two columns; they
are not two independent complex Higgs fields.  The reduced finite one-form
similarly contains four real directions, one complex doublet.

Choose the conventional signs
\[
  H_g,H_F\in(\mathbf1,\mathbf2)_{+1/2},\qquad
  h_\nu\in(\mathbf1,\mathbf2)_{-1/2}.
\]
Then
\[
\begin{aligned}
 \operatorname{Hom}_{G_{\rm SM},\mathbb C}(H_g,H_F)&\simeq\mathbb C,\\
 \operatorname{Hom}_{G_{\rm SM},\mathbb C}(h_\nu,H_F)&=0,\\
 \operatorname{Hom}_{G_{\rm SM},\mathbb C}(\overline{h_\nu},H_F)
   &\simeq\mathbb C.
\end{aligned}
\]
An explicit representative of the last line is
\[
  C_2:h_\nu\longmapsto i\sigma_2h_\nu^* .
\]
It is \(G_{\rm SM}\)-equivariant and complex-antilinear as a map out of
\(h_\nu\).  Equivalently, \(h_\nu\) and \(H_F\) are isomorphic as real
representations after charge conjugation.  This is sufficient for a
low-energy field matching, but it cannot be promoted to a complex-linear
map of the original Pati--Salam spinor.

If the optional bilinear completion is used and
\[
  \langle\Delta_R\rangle=v_R e_{\nu_R},
\]
one \(SU(2)_R\) column of \(\Phi_{\nu\Delta}\) is
\[
  P_{Y=-1/2}\Phi_{\nu\Delta}
      =C_{\rm CG}\,h_\nu+O(\delta\Delta_R/v_R),
\]
where \(C_{\rm CG}\) depends only on the normalization of \(P_1\).  Hence
\[
  H_F=\zeta\,i\sigma_2
       \bigl(P_{Y=-1/2}\Phi_{\nu\Delta}\bigr)^*
\]
provides a Pati--Salam-covariant lift of the low-energy antilinear match.
Before the \(\Delta_R\) VEV this relation makes \(H_F\) composite and the
finite Dirac operator nonlinear in the fundamental scalar fields.

## 4. Recommended interface for one paper

### 4.1 Conservative interface: proved representation theory plus an
explicit matching datum

Use the parent spectral bidoublet as a background plus fluctuation:
\[
  \Phi(x)=\Phi_0+h_F^{\rm PS}(x),\qquad
  \Phi_0=v_F\,\widehat I(\sigma_g),\qquad
  \widehat I(\sigma_g)=
    \frac{I(\sigma_g)}{\|I(\sigma_g)\|}.
\]

This formulation makes the logical roles transparent:

- \(\sigma_g\) determines the electroweak **orientation**;
- \(v_F\), or equivalently
  \(\kappa=v_F/\|I(\sigma_g)\|\), determines the physical amplitude;
- \(h_F^{\rm PS}\) is the independent spectral fluctuation;
- the relation does not turn the metric coordinate into a propagating
  finite one-form.

It also avoids importing the metric scale directly as the electroweak
scale.  The monolith itself says the metric order parameter and the
observed-scale propagating scalar are distinct
(`short_paper/metric_bundle_condensed.tex:438-453`); therefore
\(\kappa\) contains, rather than solves, the hierarchy until derived.

At the Standard-Model threshold one may add
\[
   H_F=\zeta\,C_2h_\nu
\]
as a declared EFT matching condition.  If this condition is not proved,
the manuscript should keep \(H_F\) and \(h_\nu\) distinct and should not
claim that the spectral action supplies the dynamics of the monolith's
fibre-spinor scalar.

### 4.2 Stronger interface: one propagating doublet

To retain only one low-energy Higgs degree of freedom, impose
\[
   h_F^{\rm PS}
     =\zeta\,\Phi_{\nu\Delta}
     =\frac{\zeta}{v_R}
       P_1(N_L\otimes\Delta_R^\dagger)
\]
above the Standard-Model threshold, or impose only its charge-conjugate
column relation below that threshold.

This is a **compositeness/matching condition** beyond the present papers.
It must be accompanied by one of the following:

1. a derivation from the metric-bundle Dirac operator;
2. a constraint or auxiliary-field formulation whose elimination gives the
   relation; or
3. an explicit EFT statement that \(\Delta_R\) and the orthogonal parent
   modes have been integrated out at \(v_R\).

Without one of these, substituting a bilinear scalar into a finite Dirac
operator that was originally linear in \(H_F\) changes the microscopic
theory.

## 5. Kinetic normalization

The monolith writes
\[
  \mathcal L_\nu=|D_\mu\nu|^2
\]
with unit coefficient in its chosen convention
(`sm_from_lorentzian_metrics_standalone_clean.tex:22891-22909`).  Write the
general coefficient as \(Z_\nu\) until the field conventions are compared.

For the conventional spectral action, before canonical Higgs rescaling,
\[
  \mathcal L_{\rm SA}\supset Z_F|D_\mu H_F|^2,\qquad
  Z_F=\frac{F_0}{2\pi^2}\,a
\]
in the normalization of the locally archived Pati--Salam calculation
`tmp/arxiv_1304_8050/patisalam2.tex:1213-1242`.  The flavour trace
\[
 a=\operatorname{Tr}\!\left(
 M_\nu^\dagger M_\nu+M_e^\dagger M_e+
 3M_u^\dagger M_u+3M_d^\dagger M_d\right)
\]
is also recorded in
`PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md:74-101`, which states that the
standard Higgs action transfers in
`PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md:103-108`.

If
\[
  H_F=\zeta C_2h_\nu
\]
and \(C_2\) is normalized as an isometry, equality of the two descriptions
requires
\[
   \boxed{Z_\nu=Z_F|\zeta|^2.}
\]
For the bilinear completion this becomes
\[
   Z_\nu=Z_F|\zeta C_{\rm CG}|^2
\]
after freezing \(\Delta_R\) at its VEV.  Away from the frozen limit,
\[
 D_\mu\Phi_{\nu\Delta}
  =\frac1{v_R}P_1\!\left[
      (D_\mu N_L)\Delta_R^\dagger+
      N_L(D_\mu\Delta_R)^\dagger\right],
\]
so mixed derivative interactions and \(\delta\Delta_R\) kinetic terms are
unavoidable.  They must be retained or shown to decouple.

If \(\Delta_R\) is identified with the physical right component of the
fibre-spinor bundle, its spectral kinetic coefficient must likewise be
matched to the restriction of \(Z_\nu\).  Representation equivalence alone
does not fix this rescaling or the relation between the two definitions of
\(v_R\).

Finally, \(D_\mu\Phi_0=0\) may be used only if the metric background is
treated as fixed/covariantly constant in the reduced phase.  Otherwise the
spectral kinetic term produces background and cross terms that must be
compared with the metric-bundle action.

## 6. Yukawa and finite-operator embedding

In the reduced Standard Model, the finite fluctuation can be written
schematically as
\[
 D_F(H_F)=D_M+
 \begin{pmatrix}
   0&\mathcal M(H_F)^\dagger\\
   \mathcal M(H_F)&0
 \end{pmatrix}
 +J_F(\cdots)J_F^{-1},
\]
with
\[
 \mathcal M(H_F):
 \quad
 Y_u\widetilde H_F,\quad Y_dH_F,\quad
 Y_\nu\widetilde H_F,\quad Y_eH_F,
 \qquad
 \widetilde H_F=i\sigma_2H_F^*.
\]
The four arbitrary flavour matrices and symmetric Majorana matrix are
already inputs of the product triple
(`spectral_algebra_paper/y14_spectral_algebra.tex:949-964`); the product
equivalence does not derive them
(`spectral_algebra_paper/y14_spectral_algebra.tex:976-990`).

Under the low-energy matching \(H_F=\zeta C_2h_\nu\), the same matrices
multiply \(h_\nu\) and its conjugate.  No new Yukawa matrices should be
introduced.  What remains to be shown is that the metric-bundle coupling
to the fibre-spinor scalar induces exactly this represented operator, with
the same relative up/down and lepton/quark blocks.

At the parent level, the finite fluctuation contains the combinations
\[
  k^\nu\phi+k^e\widetilde\phi,\qquad
  k^u\phi+k^d\widetilde\phi
\]
and the composite Majorana block quadratic in \(\Delta\)
(`Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:43-65`).
Therefore a representation-level map \(I(\sigma_g)\) is insufficient.
The missing operator theorem is a commuting comparison
\[
\begin{array}{ccc}
 R_-^4 &\xrightarrow{\ I\ }&(\mathbf1,\mathbf2,\mathbf2)\\
 \downarrow\delta D_{\rm bundle}&&\downarrow\rho_F\\
 \operatorname{End}(\mathcal H_{\rm bundle})
 &\longrightarrow&\operatorname{End}(\mathcal H_F),
\end{array}
\]
including the real structure, grading, Yukawa blocks, and normalization.

If the bilinear \(\Phi_{\nu\Delta}\) is substituted before
\(\Delta_R\) condenses, the Yukawa vertex becomes a higher-dimensional
operator schematically of the form
\[
  \frac{1}{v_R}\,
  \bar\psi_L\,P_1(N_L\Delta_R^\dagger)\,\psi_R.
\]
The ordinary linear Standard-Model Yukawa vertex is recovered only after
\(\langle\Delta_R\rangle\neq0\).  This is why the bilinear construction is
an EFT completion rather than an immediate consequence of product-triple
equivalence.

## 7. Potential matching and field independence

Suppose the canonically unrescaled spectral potential is
\[
   V_F(H_F)=m_F^2H_F^\dagger H_F+
            \lambda_F(H_F^\dagger H_F)^2+\cdots .
\]
Under \(H_F=\zeta C_2h_\nu\),
\[
   m_\nu^2=|\zeta|^2m_F^2,\qquad
   \lambda_\nu=|\zeta|^4\lambda_F
\]
before the final canonical rescaling.  These relations, together with
\(Z_\nu=Z_F|\zeta|^2\), must be used consistently; one cannot simply append
the spectral potential to an already normalized independent \(\nu\) action.

The following no-double-counting rules are mandatory:

1. If \(H_F\) is matched to \(C_2h_\nu\), include **one** Higgs kinetic term
   and **one** Higgs potential, not the monolith and spectral copies added
   together.
2. If \(\Delta_R\) is identified with the physical right component of
   \(\nu\), integrate over one field with one kinetic term and one set of
   boundary conditions, not two representation-equivalent fields.
3. Keep \(\sigma_g\) as a background/order parameter if using
   \(\Phi_0=\kappa I(\sigma_g)\).  Do not also assign it an independent
   spectral Higgs propagator.  If it is promoted to a dynamical field, its
   kinetic mixing with \(h_F\) must be diagonalized explicitly.
4. Do not count \(H\) and \(\widetilde H\) as independent doublets when they
   are related by the real/quaternionic structure.
5. The parent \(\Sigma\in(\mathbf1,\mathbf1,\mathbf1\oplus\mathbf{15})\)
   has no identification in this dictionary.  It remains an independent
   parent spectral scalar unless another argument removes or matches it.

The parent potential is not by itself a completed proof of the required
right-breaking vacuum.  Its exact transfer and constrained stability are
established, but the recorded full-field one-generation test has a
\((\Sigma,\Delta)\) descent direction and a reachable \(\Delta=0\) global
minimum
(`PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md:106-129`;
`Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:15-31`).
Any use of \(\langle\Delta_R\rangle=v_R\) must therefore cite the separate
three-family/boundary activation inputs or state it as a matching
assumption; it does not follow from this representation dictionary.

## 8. Clean theorem/no-go suitable for the manuscript

> **Theorem (metric, finite-one-form, and fibre-spinor Higgs objects).**
> Let \(G_{\rm PS}=SU(4)_C\times SU(2)_L\times SU(2)_R\).  The
> complexification of the metric electroweak summand and the parent finite
> one-form bidoublet are both
> \((\mathbf1,\mathbf2,\mathbf2)\), so their equivariant Hom space is
> one-dimensional.  Hence the metric selects a unique spectral-bidoublet
> direction up to scale.  By contrast, neither irreducible summand of the
> fibre spinor
> \((\mathbf4,\mathbf2,\mathbf1)\oplus
> (\bar{\mathbf4},\mathbf1,\mathbf2)\) admits a nonzero
> \(G_{\rm PS}\)-equivariant complex-linear map to that bidoublet.  After
> restriction to \(G_{\rm SM}\), the surviving
> \(h_\nu\in(\mathbf1,\mathbf2)_{-1/2}\) is mapped to the conventional
> \(H_F\in(\mathbf1,\mathbf2)_{+1/2}\) only by the antilinear charge
> conjugation \(h_\nu\mapsto i\sigma_2h_\nu^*\).  Thus the metric section,
> the parent finite one-form, and the fibre-spinor scalar are not one
> microscopic field.  A single low-energy Higgs description requires an
> additional normalization and threshold-matching theorem.

> **Corollary (minimal nonlinear lift).**  If a right-breaking multiplet
> \(\Delta_R\in(\mathbf4,\mathbf1,\mathbf2)\) is present, the multiplicity-one
> projection
> \(P_1:N_L\otimes\Delta_R^\dagger\to
> (\mathbf1,\mathbf2,\mathbf2)\) gives the unique bilinear
> Pati--Salam-covariant lift of the low-energy match.  Once
> \(\Delta_R\) condenses it reduces to the fibre-spinor doublet up to a
> Clebsch and charge conjugation.  Treating this composite as the finite
> one-form is an additional EFT/compositeness hypothesis, not a consequence
> of representation theory alone.

## 9. Manuscript-ready terminology and recommendation

Use the following names consistently:

- **metric bidoublet/order parameter** \(\sigma_g\): the real
  \(R_-^4\subset\mathbf{10}\) object that fixes a breaking direction;
- **right-breaking spinor** \(\Delta_R\): the full
  \((\mathbf4,\mathbf1,\mathbf2)\) multiplet; call only its chosen neutral
  component the **\(\nu_R\) line**;
- **fibre-spinor Higgs precursor** \(h_\nu\): the propagating
  \((\mathbf1,\mathbf2)_{-1/2}\) zero mode;
- **spectral bidoublet** \(\Phi\): the parent finite-one-form field;
- **spectral Higgs coordinate** \(H_F\): the reduced
  \((\mathbf1,\mathbf2)_{+1/2}\) finite one-form.

Avoid using “the Higgs” for all of these objects in the same argument.

Recommended standalone-paper wording:

> The metric section and the spectral Pati--Salam bidoublet carry the same
> \((\mathbf1,\mathbf2,\mathbf2)\) representation after complexification.
> We therefore use the unique intertwiner to align the spectral background
> with the metric direction,
> \(\Phi_0=\kappa I(\sigma_g)\), without identifying their dynamics.
> The propagating fibre-spinor zero mode belongs instead to the
> \(\mathbf{16}\) and admits no Pati--Salam-equivariant linear map to the
> bidoublet.  Only after right breaking and Standard-Model restriction can
> its charge conjugate be matched to the reduced finite-one-form Higgs,
> \(H_F=\zeta i\sigma_2h_\nu^*\).  The constants \(\kappa\) and \(\zeta\),
> and the equality of the corresponding kinetic and potential terms, are
> matching data whose derivation is stated separately.

## 10. Proof obligations before claiming one microscopic Higgs

The following work remains:

1. Construct the bundle-level intertwiner \(I\), including its real
   structure, and determine whether the relevant parent \(\phi\) is
   restricted to the metric real slice or contains an orthogonal second
   real bidoublet.
2. Prove the operator commuting square in Section 6, including the exact
   Yukawa placement and CPT convention.
3. Compute \(Z_F\), \(Z_\nu\), the \(\Delta_R\) normalization, the Clebsch
   \(C_{\rm CG}\), and the threshold coefficient \(\zeta\) in one common
   convention.
4. Show that expanding the transferred spectral potential around
   \(\Phi_0=\kappa I(\sigma_g)\) gives a stationary and stable vacuum
   compatible with the ordered topological breaking chain.
5. Match the spectral \(\Delta_R\) section to the monolith's
   boundary/orbifold \(\nu_R\) section, including boundary conditions,
   localization, VEV normalization, and the three-family activation input.
6. If the bilinear completion is used, derive its compositeness constraint,
   integrate out the heavy \(\Delta_R\) and orthogonal bidoublet modes, and
   retain the induced derivative and higher-dimensional operators.
7. Perform RG and threshold matching between the Pati--Salam,
   right-breaking, and electroweak scales.
8. Write the combined action once and audit the path integral for duplicated
   \(H_F/h_\nu\), \(\Delta_R/\nu_R\), and metric/spectral kinetic terms.

Until these are completed, the strongest defensible claim is a
representation-theoretically unique **alignment and low-energy matching**,
not the identity of all metric, spinor, and finite-one-form Higgs objects.
