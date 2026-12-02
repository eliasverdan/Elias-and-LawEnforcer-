# Wilson-side cokernel vanishing for the unperturbed relative APS operators

## Question and verdict

For each \(E_6\) sector \(a\), the operator presently used in v94 is written

\[
D^+_{W,a}\colon
H^1_{\mathrm{APS}}\!\left(W,S^+_{\mathfrak s_a}\right)
\longrightarrow
L^2\!\left(W,S^-_{\mathfrak s_a}\right),
\qquad
P_{\ge 0}(B_a)\,\gamma\psi=0 ,
\]

where \(W\) is the complement of the \(E_6\) cap in the **index completion**
\(\overline X_{\mathrm{idx}}=W\cup_M P_{E_6}\), not the physical four-dimensional
base.  The established relative index is

\[
\operatorname{ind}D^+_{W,a}=1.
\]

The requested stronger statement is

\[
\tag{CV}
\operatorname{coker}D^+_{W,a}=0 .
\]

**Verdict.**  Statement (CV) is neither proved nor disproved for a definite
unperturbed geometric operator in the present v94 package, because the package
does not yet select a unique interior metric, determinant-line connection, and
smooth resolution/polarization from which such an operator would be obtained.
For every operator in the currently described class, the index theorem proves
only

\[
\dim\ker D^+_{W,a}=1+\dim\operatorname{coker}D^+_{W,a}\geq 1.
\]

The round-boundary calculation, cap vanishing, and closed-K3 index do not force
the second term to vanish.  In particular, the implication

\[
\left[
\operatorname{ind}D^+_{W,a}=1,\quad
B_a\text{ invertible},\quad
D^+_{P_{E_6},a}\text{ APS-invertible}
\right]
\Longrightarrow
\operatorname{coker}D^+_{W,a}=0
\]

is not a valid APS gluing theorem.

This is an underdetermination/no-go result about the current proof package.  It
is **not** a counterexample to (CV) for a future explicitly selected operator.

---

## 1. Exact source audit

Line numbers below refer to the current v94 checkout.

| Item | Exact source anchor | What is established | What is not established |
|---|---|---|---|
| \(W\) and the index completion | `sm_from_lorentzian_metrics_standalone_clean.tex:3671-3689` | \(\overline X_{\mathrm{idx}}=W\cup_M P_{E_6}\); the index K3 is distinct from the physical base | A unique product-type metric \(g_W\) on the complement |
| Wilson lines and boundary matching | `sm_from_lorentzian_metrics_standalone_clean.tex:3692-3717` | Topological Wilson/index data and boundary characters | A specific interior unitary connection \(A_a\) |
| Closed K3 index | `sm_from_lorentzian_metrics_standalone_clean.tex:3720-3758` | The numerical spin-\(c\) index on the closed index completion | Closed-kernel or closed-cokernel dimensions; a relative APS vanishing theorem |
| Determinant-active moduli | `sm_from_lorentzian_metrics_standalone_clean.tex:3970-4049` | A quotient of family data, including marking, determinant class, period, and boundary symbol | A displayed representative \((g_W,A_a)\) defining one operator |
| Analytic atlas | `sm_from_lorentzian_metrics_standalone_clean.tex:4115-4164` | A uniform APS/Feynman atlas for the BV Hessian family \(D_{\mathrm{BV},x}=c(\nu)(\partial_\nu+B_x+R_x)\) after quotienting zero modes | Surjectivity of the sector spin-\(c\) operators \(D^+_{W,a}\) |
| Stable-saddle selection | `sm_from_lorentzian_metrics_standalone_clean.tex:4722-4751`, `:4955-5007` | Abstract existence/isolation and selection of a cap/Wilson **component** | Uniqueness of every continuous hyper-Kähler or connection parameter; an explicit operator |
| Cap geometry | `sm_from_lorentzian_metrics_standalone_clean.tex:5267-5330` | The cap/bubble is Ricci-flat Kähler, hyper-Kähler, and ALE | The same curvature properties on \(W\) |
| Collapsed period condition | `sm_from_lorentzian_metrics_standalone_clean.tex:5362-5383` | \(\Sigma\perp E_6\) at the zero-size orbifold limit | A smooth FI chamber, polarization, or resolution ray |
| Round boundary data | `sm_from_lorentzian_metrics_standalone_clean.tex:6104-6166`, `:6240-6305` | Product metric near \(M\), flat torsion boundary line, \(h(B_a)=0\), and exact eta values | Interior adjoint-kernel control |
| Cap vanishing | `sm_from_lorentzian_metrics_standalone_clean.tex:6168-6198`, `:6389-6427` | Cap APS index zero and cap \(L^2\) positive-spinor vanishing; hence cap invertibility in the stated cap problem | Wilson-side cokernel vanishing |
| Sector roots and relative indices | `sm_from_lorentzian_metrics_standalone_clean.tex:6562-6620` | \(c_a=2u_a\), \(u_a^2=-2\), and \(\operatorname{ind}D^+_{W,a}=1\) | \(\dim\ker=1\) rather than \(1+r_a\) |
| Period-selected sectors | `sm_from_lorentzian_metrics_standalone_clean.tex:6864-6922` | Harmonic/period and sector action data at the selected locus | A smooth Kähler APS Dolbeault problem on \(W\) |
| Operator and domain | `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md:97-111` | The displayed \(D^+_{W,\chi_a}\) and the convention \(P_{\ge0}(B_{\chi_a})\gamma\psi=0\) | The explicit adjoint projector and an adjoint spectral gap |
| Index-versus-kernel warning | `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md:129-142`, `:161-205` | Index one; possible pairs \((\dim\ker,\dim\operatorname{coker})=(1+n,n)\); cokernel zero is an extra premise | (CV) |
| Current programme status | `PROGRAMME_STOCKTAKE_v94_CURRENT.md:258-268`, `:284-286` | Gate 340 is index-level; next target is a Weitzenböck/Kähler/boundary coercivity proof | Any completed Wilson-side coercivity proof |
| Missing smooth chamber | `Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md:6`, `:31`, `:40-46`, `:98-115`, `:164-168` | The datum selects the singular wall; polarization and resolution direction remain new inputs | The effective/anti-effective orientation needed by the K3 Dolbeault route |
| Executable checks | `scripts/90_localization_and_confinement.py:17-20`, `:64`, `:103-164`; `scripts/340_relative_aps_generation_operator.py:88-96`; `SCRIPT_NUMBER_LEDGER.md:16` | The Weitzenböck computation is performed on the cap; the Wilson result is index arithmetic and explicitly permits \((1+n,n)\) | A Wilson spectrum or adjoint-kernel computation |

There is one wording issue that should be corrected in any consolidated paper.
`sm_from_lorentzian_metrics_standalone_clean.tex:6452-6487`, especially the
claim near line 6479 that the “entire kernel” consists of \(W\)-side modes,
is stronger than the calculation there.  The proved localization is
localization of the **index** after the cap contribution vanishes.  The later
Gate 340 analysis correctly records that a Wilson-side cokernel, accompanied
by an equal number of extra positive modes, is still possible.

---

## 2. The adjoint APS problem

The cokernel question is an adjoint-kernel question.  It must be formulated
before any vanishing argument can be valid.

Let

\[
\mathcal L^+_{\mathrm{APS},a}
=
\ker P_{\ge0}(B_a)
\subset H^{1/2}(M,S^+|_M)
\]

be the allowed boundary traces in the convention used by Gate 340.  Define its
Green-form annihilator by

\[
\mathcal L^-_{\mathrm{APS},a}
=
\left\{
y\in H^{1/2}(M,S^-|_M):
\left\langle c(\nu)x,y\right\rangle_M=0
\ \text{for every }x\in\mathcal L^+_{\mathrm{APS},a}
\right\}.
\]

Then the Hilbert-space adjoint is

\[
\left(D^+_{W,a}\right)^*
=D^-_{W,a,\mathrm{ad}},
\]

with

\[
\operatorname{Dom}D^-_{W,a,\mathrm{ad}}
=
\left\{
\phi\in H^1(W,S^-_{\mathfrak s_a}):
\gamma\phi\in\mathcal L^-_{\mathrm{APS},a}
\right\}.
\]

This Green-annihilator definition is independent of sign conventions for
outward normal and boundary orientation.  Since \(h(B_a)=0\), it can be
rewritten as a complementary strict spectral projector after those conventions
are fixed.  The manuscript should derive that projector once, rather than
guessing its sign.

Standard Fredholm duality now gives

\[
\operatorname{coker}D^+_{W,a}
\cong
\ker D^-_{W,a,\mathrm{ad}}.
\]

Thus (CV) is exactly the assertion that the **negative-chirality adjoint APS
problem has no zero mode**.

---

## 3. Underdetermination theorem

### Theorem 3.1 — What v94 determines

With only the data fixed in the source anchors above:

1. there is a class/family of compatible relative spin-\(c\) APS operators,
   not a uniquely specified “the unperturbed operator”;
2. for every member to which the stated relative index computation applies,
   \[
   \dim\ker D^+_{W,a}-\dim\ker D^-_{W,a,\mathrm{ad}}=1;
   \]
3. the current data do not determine
   \(r_a:=\dim\ker D^-_{W,a,\mathrm{ad}}\);
4. consequently, the strongest unconditional dimension statement is
   \[
   (\dim\ker D^+_{W,a},\dim\operatorname{coker}D^+_{W,a})
   =(1+r_a,r_a),\qquad r_a\in\mathbb Z_{\ge0}.
   \]

#### Proof

The topology fixes the spin-\(c\) determinant class \(c_a=2u_a\) and its flat
boundary character, but a Dirac operator depends on a Riemannian metric and a
unitary determinant connection.  A cohomology class does not by itself select
a connection, and the boundary restriction does not select its extension over
\(W\).  The determinant-active space in
`sm_from_lorentzian_metrics_standalone_clean.tex:3970-4049` is explicitly
family/moduli data, while the stable-saddle result at `:4955-5007` selects a
component and expressly does not prove uniqueness of all continuous
hyper-Kähler resolution data.  No explicit \((g_W,A_a)\) and no smooth
resolution/polarization are supplied.

For any fixed compatible member, Fredholm duality and the established index
give

\[
1=\operatorname{ind}D^+_{W,a}
=\dim\ker D^+_{W,a}-\dim\ker D^-_{W,a,\mathrm{ad}},
\]

which proves item 4 but contains no equation forcing \(r_a=0\).

This logical independence is already visible in elementary Fredholm models:
for a Hilbert space \(H\),

\[
T_r\colon H\oplus\mathbb C^{r+1}\longrightarrow H\oplus\mathbb C^r,
\qquad
T_r(h,z)=(h,0),
\]

has index one and dimension pair \((1+r,r)\) for every \(r\ge0\).  This model
is used only to show that the numerical index cannot determine the cokernel; it
is not offered as a geometric perturbation or as a replacement for the
unperturbed Dirac operator.  The geometric routes that might determine \(r_a\)
are audited below, and each lacks a necessary input. \(\square\)

### Consequence

It is legitimate to say that each sector has **at least one**
positive-chirality Wilson-side mode.  It is not yet legitimate to say that it
has **exactly one**, or that no vectorlike pair accompanies it.

---

## 4. Weitzenböck route: why the cap proof does not transfer

For a fixed smooth pair \((g_W,A_a)\), the relevant negative-chirality
Weitzenböck formula has the schematic convention-dependent normalization

\[
D^+_{W,a}D^-_{W,a}
=
\nabla_{A_a}^*\nabla_{A_a}
+\frac{s_{g_W}}4
+\frac12\rho(F^-_{A_a})
\quad\text{on }S^-_{\mathfrak s_a}.
\]

After integration by parts with the adjoint APS domain,

\[
\|D^-_{W,a}\phi\|_{L^2}^2
=
\|\nabla_{A_a}\phi\|_{L^2}^2
+
\int_W
\left\langle
\left(\frac{s_{g_W}}4+\frac12\rho(F^-_{A_a})\right)\phi,\phi
\right\rangle
+
\mathfrak b_{\mathrm{APS}}(\gamma\phi).
\]

A Wilson-side vanishing theorem would follow from a strictly positive lower
bound for this quadratic form.  No such bound is presently supplied:

* the hyper-Kähler, scalar-flat geometry at
  `sm_from_lorentzian_metrics_standalone_clean.tex:5267-5330` is the **cap**
  geometry, not a stated geometry of \(W\);
* the cap argument uses the positive-chirality formula with \(s=0\) and
  \(F^+=0\), and then excludes parallel spinors by non-\(L^2\) behavior on the
  ALE end;
* the Wilson cokernel uses the opposite composition on negative chirality and
  contains \(F^-_{A_a}\);
* \(W\) is compact with boundary, so “a parallel spinor is not \(L^2\)” is
  unavailable;
* \(h(B_a)=0\) makes the APS problem Fredholm and removes boundary zero modes,
  but it does not control a compactly supported interior adjoint harmonic
  spinor.

Moreover, an anti-self-dual root curvature is precisely invisible in the
\(F^+\) term but remains active in the \(F^-\) term.  Clifford action by a
nonzero two-form is not automatically a positive scalar potential.  Therefore
the existing cap Weitzenböck identity cannot be re-labelled as a proof of
(CV).

### Sufficient Weitzenböck hypothesis

For a selected \((g_W,A_a)\), it would suffice to prove that for some
\(\varepsilon_a>0\),

\[
\|\nabla_{A_a}\phi\|_{L^2}^2
+
\int_W
\left\langle
\left(\frac{s_{g_W}}4+\frac12\rho(F^-_{A_a})\right)\phi,\phi
\right\rangle
+
\mathfrak b_{\mathrm{APS}}(\gamma\phi)
\ge
\varepsilon_a\|\phi\|_{L^2}^2
\]

for every \(\phi\in\operatorname{Dom}D^-_{W,a,\mathrm{ad}}\).  This is a
checkable sufficient condition, but it is a new analytic hypothesis/theorem,
not a consequence of the current index ledger.

---

## 5. Closed-K3 Dolbeault route

This is the most promising geometric route, but it presently stops at two
separate gaps: the smooth K3 geometry is not selected, and closed surjectivity
does not automatically imply relative APS surjectivity.

### 5.1 What the root calculation would prove on a smooth polarized K3

Assume, in addition to the present data, that:

1. \(X\) is a smooth Kähler K3 surface;
2. \(E_a\to X\) is a holomorphic line bundle with
   \(c_1(E_a)=u_a\), \(u_a^2=-2\);
3. the spin-\(c\) determinant line is \(E_a^2\), so
   \(c_1(\det\mathfrak s_a)=2u_a=c_a\);
4. the Dirac connection is the corresponding Chern connection.

Because \(K_X\cong\mathcal O_X\),

\[
S^+\otimes E_a
\cong
\Omega^{0,0}(E_a)\oplus\Omega^{0,2}(E_a),
\qquad
S^-\otimes E_a
\cong
\Omega^{0,1}(E_a),
\]

and

\[
D^+_{X,a}=\sqrt2(\bar\partial_{E_a}+\bar\partial_{E_a}^*).
\]

Consequently,

\[
\dim\operatorname{coker}D^+_{X,a}
=h^{0,1}(X,E_a).
\]

K3 Riemann–Roch gives

\[
\chi(X,E_a)
=2+\frac12u_a^2
=1,
\]

while Serre duality gives
\(h^2(E_a)=h^0(E_a^{-1})\).  Hence

\[
\tag{5.1}
h^1(E_a)=h^0(E_a)+h^0(E_a^{-1})-1.
\]

If \(u_a\) or \(-u_a\) is represented by a rigid effective ADE root divisor,
the effective line has a unique section and the opposite line has none.  Under
that additional rigidity statement, (5.1) gives

\[
h^1(E_a)=0,
\]

and therefore the **closed** K3 operator is surjective.

This is a real candidate lemma for the consolidated paper.  It is not yet a
lemma of v94, for three reasons:

* the current condition \(\Sigma\perp E_6\) is the collapsed orbifold wall,
  not a smooth Kähler chamber;
* `Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md:40-46`,
  `:98-115`, and `:164-168` explicitly leave the polarization/effectivity
  orientation and resolution ray open;
* the current topological determinant class does not display the holomorphic
  line bundle, Hermitian metric, and Chern connection defining the operator.

At the zero-area wall, a smooth Kähler metric cannot contain an effective
curve of zero Kähler area.  Thus one must either move to and specify a smooth
resolution chamber, or formulate and prove a singular/orbifold Fredholm
theorem.  The smooth Dolbeault calculation cannot simply be evaluated at the
collapsed wall.

### 5.2 Why even closed \(h^1(E_a)=0\) does not yet prove the relative claim

Let \(\mathcal H_M\) be the boundary trace Hilbert space, with the
orientation-reversing Clifford identification understood, and let

\[
\Lambda^-_{W,a},\qquad \Lambda^-_{P,a}
\subset\mathcal H_M
\]

be the negative-chirality Calderón/Cauchy-data spaces of \(W\) and the cap.
Let \(L^-_{\mathrm{APS},W,a}\) be the adjoint APS spectral subspace defined in
Section 2.  Then

\[
\ker D^-_{W,a,\mathrm{ad}}
\cong
\Lambda^-_{W,a}\cap L^-_{\mathrm{APS},W,a}.
\]

By contrast, the negative-chirality kernel on the glued closed K3 is governed
by matching Cauchy data:

\[
\ker D^-_{X,a}
\cong
\Lambda^-_{W,a}\cap J\Lambda^-_{P,a},
\]

where \(J\) includes the boundary-orientation identification.

Cap APS invertibility says that the cap Cauchy-data space is transverse to the
appropriate cap APS spectral subspace.  It does **not** say

\[
J\Lambda^-_{P,a}=L^-_{\mathrm{APS},W,a}.
\]

Indeed, the Calderón projector and the APS spectral projector have the same
principal symbol but generally differ by lower-order/smoothing data; exact
zero-mode intersections are sensitive to that difference.  Therefore

\[
\Lambda^-_{W,a}\cap J\Lambda^-_{P,a}=0
\]

does not imply

\[
\Lambda^-_{W,a}\cap L^-_{\mathrm{APS},W,a}=0.
\]

The failure is already visible in boundary linear algebra: one may have
\(\Lambda_W=L_{\mathrm{APS}}=\operatorname{span}(e_1)\) and
\(J\Lambda_P=\operatorname{span}(e_2)\).  The closed matching intersection is
zero while the relative APS intersection is one-dimensional.  This is only a
model of the missing transversality statement, not a geometric counterexample.

APS index gluing is unaffected because it tracks a Fredholm index, not the two
kernel dimensions separately.  A long-neck or scattering analysis can compare
the two boundary conditions, but it must prove that the resulting matching
operator is invertible and that no eigenvalue crosses zero.  Neither result is
present in v94.

### Sufficient K3/gluing hypothesis

The Dolbeault route would close if the paper proved all of the following:

1. a smooth polarized/resolved K3 realization and a definite Chern connection;
2. \(H^{0,1}(X,E_a)=0\), for example by the rigid effective/anti-effective root
   calculation above;
3. invertibility of the cap-to-APS matching/scattering operator, equivalently
   \[
   \Lambda^-_{W,a}\cap L^-_{\mathrm{APS},W,a}=0.
   \]

Item 3 cannot be replaced by index additivity alone.

---

## 6. Exact minimal analytic closure

First select a definite unperturbed problem:

* a smooth \(W\) and product collar;
* a product-type metric \(g_W\);
* the determinant line and a specific unitary connection \(A_a\) extending
  the prescribed flat boundary character;
* the normal/orientation convention and both APS projectors;
* a smooth resolution/polarization, or instead a specified singular
  self-adjoint/Fredholm extension.

For that fixed problem, the following are equivalent.

### Proposition 6.1 — Equivalent forms of cokernel vanishing

Assume \(B_a\) is invertible and \(D^+_{W,a}\) is the resulting Fredholm APS
operator.  Then the following statements are equivalent:

1. \(\operatorname{coker}D^+_{W,a}=0\);
2. \(\ker D^-_{W,a,\mathrm{ad}}=0\);
3. the induced nonnegative second-order APS realization
   \[
   L^-_a=D^+_{W,a}D^-_{W,a,\mathrm{ad}}
   \]
   has strictly positive first eigenvalue;
4. there is a constant \(\varepsilon_a>0\) such that
   \[
   \|D^-_{W,a,\mathrm{ad}}\phi\|_{L^2}^2
   \ge
   \varepsilon_a\|\phi\|_{L^2}^2
   \quad
   \text{for all }\phi\in\operatorname{Dom}D^-_{W,a,\mathrm{ad}};
   \]
5. the negative Calderón space is transverse to the adjoint APS space:
   \[
   \Lambda^-_{W,a}\cap L^-_{\mathrm{APS},W,a}=\{0\}.
   \]

#### Proof

\(1\Leftrightarrow2\) is Hilbert-space adjoint duality.
\(2\Leftrightarrow3\) follows because the compact APS realization of \(L^-_a\)
has discrete nonnegative spectrum and
\(\ker L^-_a=\ker D^-_{W,a,\mathrm{ad}}\).
\(3\Leftrightarrow4\) is the Rayleigh-quotient characterization of the first
eigenvalue.  The Poisson trace map identifies adjoint harmonic spinors with
the intersection in item 5, giving \(2\Leftrightarrow5\). \(\square\)

Thus the **minimal additional analytic hypothesis** is one positive adjoint
spectral-gap/coercivity statement per sector.  It is not necessary to alter
the operator.  For finitely many sectors, individual estimates imply a uniform
one by taking

\[
\varepsilon=\min_a\varepsilon_a>0.
\]

Once this is proved, the existing index immediately yields

\[
\dim\ker D^+_{W,a}=1.
\]

No finite-rank smoothing or stabilization is used in this conclusion.  Such a
modification would define a different boundary-value problem and therefore
cannot establish (CV) for the requested unperturbed operator.

---

## 7. Proof-obligation ledger

| ID | Proof obligation | Present status | Exact closure criterion |
|---|---|---|---|
| WCV-01 | Identify one unperturbed \(D^+_{W,a}\) | **OPEN — foundational** | Display \(W,g_W,A_a\), collar, resolution/polarization, and gauge-equivalence class |
| WCV-02 | Fix the adjoint APS domain | **OPEN — small but necessary** | Derive the complementary projector from the Green formula with the manuscript’s normal/orientation convention |
| WCV-03 | Prove \(B_a\) has no zero mode | **CLOSED** | \(h(B_a)=0\) at `sm_from_lorentzian_metrics_standalone_clean.tex:6104-6166`, `:6240-6305` |
| WCV-04 | Prove \(\operatorname{ind}D^+_{W,a}=1\) | **CLOSED** | `sm_from_lorentzian_metrics_standalone_clean.tex:6562-6620`; `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md:129-142` |
| WCV-05 | Prove cap APS invertibility in the stated cap problem | **CLOSED for the cap only** | `sm_from_lorentzian_metrics_standalone_clean.tex:6168-6198`, `:6389-6427` |
| WCV-06 | Transfer cap vanishing to \(W\) | **NO VALID TRANSFER THEOREM** | Replace this proposed step by WCV-09 or WCV-10 |
| WCV-07 | Select a smooth K3 chamber and root orientation | **OPEN** | Supply a polarization/FI-resolution ray and show \(u_a\) or \(-u_a\) is the required rigid effective root |
| WCV-08 | Prove closed K3 Dolbeault surjectivity | **CONDITIONAL** | Establish \(h^0(E_a)+h^0(E_a^{-1})=1\), hence \(h^1(E_a)=0\) by (5.1) |
| WCV-09 | Prove closed-to-relative boundary transversality | **OPEN — decisive for gluing route** | Prove the cap scattering/matching operator is invertible, or directly prove \(\Lambda^-_{W,a}\cap L^-_{\mathrm{APS},W,a}=0\) |
| WCV-10 | Prove Wilson adjoint coercivity | **OPEN — decisive for direct route** | Establish \(\|D^-_{W,a,\mathrm{ad}}\phi\|^2\ge\varepsilon_a\|\phi\|^2\) |
| WCV-11 | Prove \(\operatorname{coker}D^+_{W,a}=0\) | **OPEN** | Follows exactly from either WCV-09 or WCV-10 for the selected operator |
| WCV-12 | Upgrade “at least one” to “exactly one” mode | **OPEN, dependent on WCV-11** | Combine WCV-11 with the already closed index-one result |
| WCV-13 | Uniformity over a surviving family | **OPEN if a family, unnecessary if a point is selected** | Prove a uniform \(\inf_x\lambda_1(L^-_{a,x})>0\) after quotienting genuine gauge zero modes |

---

## 8. Recommended theorem wording for a standalone paper

The current unconditional statement should read:

> For each selected \(E_6\) root sector, the relative APS operator on \(W\)
> has index one.  Therefore it possesses at least one positive-chirality
> zero mode.  Exact one-dimensionality, and the exclusion of additional
> vectorlike pairs, is equivalent to vanishing of the adjoint APS kernel and
> requires the coercivity/transversality theorem stated separately below.

After WCV-01/02 and either WCV-09 or WCV-10 are discharged, it may be upgraded
to:

> For the specified unperturbed metric and determinant connection,
> \(D^-_{W,a,\mathrm{ad}}\) has a positive APS spectral gap.  Hence
> \(\operatorname{coker}D^+_{W,a}=0\); since
> \(\operatorname{ind}D^+_{W,a}=1\), its positive-chirality kernel is exactly
> one-dimensional.

That is the precise missing bridge between the present topological/index
ledger and an exact “one chiral mode per sector” theorem.
