# Four family-bridge obligations: final proof audit

## Executive verdict

The four requested statements do not all follow from the present framework.
The exact result is:

| Obligation | Status | Sharp result |
|---|---|---|
| Dressed-\(\Delta\) Majorana map is generation-space perfect | **Disproved as an unconditional claim** | \(\beta_\Delta=w^2\beta_{k^R}\); dressing preserves the seed rank. |
| Metric--Higgs neutrino map is nonzero with a distinct charge | **Conditional charge-bookkeeping theorem; physical nonvanishing not proved** | Under \(H_{\rm int}\), common \(K\), all-left typing and a specified scalar dressing, the charges are distinct.  The physical block is \(\kappa Y_\nu P_+Q(\sigma_g)\), so \(Y_\nu=0\) is an exact countermodel. |
| One common \(K_L\simeq K_R\) across the full \(V_{16}\) | **Proved under the complete Clifford-module hypothesis** | Morita evaluation gives \(E_{\rm P}=V_{16}\otimes K\), hence \(K_L=K_R=K\). |
| Rank three or one-orbit primitivity | **Disproved as an unconditional consequence; exact fibrewise equivalence proved** | Bundle data admit \(K=K_{\rm reg}\otimes F\) for arbitrary \(F\).  Fibrewise rank three is equivalent to a simple crossed-product fibre; primitive \(K_0(M_3)\) is equivalent only at a point or after a specified pushforward. |

Thus the common-coefficient **algebraic theorem** closes; applying it to the
physical carrier still requires the actual full-module realization.  The
other three requested conclusions require explicit additional inputs; two
of them admit direct countermodels within the present axioms.

---

## 1. Common coefficient theorem

Let

\[
A_+=e_+\operatorname{Cl}^{0}_{10,\mathbb C}
\cong M_{16}(\mathbb C)
\cong\operatorname{End}(V_{16}).
\]

If the physical particle bundle \(E_{\rm P}\) preserves this complete
positive-chiral vertical Clifford action, define

\[
K=\operatorname{Hom}_{A_+}(V_{16},E_{\rm P}).
\]

Matrix-algebra Morita equivalence makes evaluation an isomorphism:

\[
V_{16}\otimes K\stackrel{\sim}{\longrightarrow}E_{\rm P}.
\]

Since

\[
V_{16}\!\downarrow_{G_{\rm PS}}
=(\mathbf4,\mathbf2,\mathbf1)
\oplus(\bar{\mathbf4},\mathbf1,\mathbf2),
\]

one obtains

\[
E_{\rm P}\!\downarrow_{G_{\rm PS}}
=
(\mathbf4,\mathbf2,\mathbf1)\otimes K
\oplus
(\bar{\mathbf4},\mathbf1,\mathbf2)\otimes K.
\]

Therefore

\[
\boxed{K_L\simeq K_R\simeq K}
\]

on the entire atom.  Compatible deck holonomy factors as

\[
\rho_E(g)=w_g\otimes\rho_K(g)
\]

after the fixed gauge Wilson action \(w_g\) is identified.  The same
external family representation consequently occurs on every quark and
lepton component.

This theorem is not a consequence of Pati--Salam covariance alone.  It
requires an actual global splitting
\(\mathcal A_+=\operatorname{End}(\mathcal V_{16})\), an actual physical
module, and a coherent honest deck lift.  It does not follow from an
unsplit Azumaya/stable class or merely the Pati--Salam branching.  For a
projective Wilson lift the residual family factor carries the compensating
cocycle, so an ordinary character decomposition requires an additional
trivialization.

---

## 2. Dressed-\(\Delta\) rank theorem

For a charge-\(s_M\) symmetric Majorana seed

\[
\beta_{k^R}:K\longrightarrow K^\vee\otimes\chi_{s_M},
\]

the selected nonzero finite-action dressed branch gives

\[
\boxed{\beta_\Delta=w^2\beta_{k^R}.}
\]

Consequently

\[
\ker\beta_\Delta=\ker\beta_{k^R},\qquad
\det\beta_\Delta=w^{2\operatorname{rk}K}\det\beta_{k^R}.
\]

The construction proves perfection exactly when perfection is already
assumed for \(k^R\).

For example, on

\[
K_{\rm reg}=\chi_0\oplus\chi_1\oplus\chi_2
\]

the allowed nonzero matrix, written in the order
\((p,q,f)\) where \(p+q=s_M\) and \(2f=s_M\),

\[
\begin{pmatrix}
0&1&0\\
1&0&0\\
0&0&0
\end{pmatrix}
\]

remains singular after multiplication by \(w^2\).  Selection rules fix
support, not determinants.

The minimal closing input is therefore

\[
k^R\in
\Gamma(\operatorname{Sym}^2K^\vee\otimes\chi_{s_M})
\quad\text{nowhere nondegenerate}.
\]

---

## 3. Conditional convention-clean charge theorem

Assume the common-support relation \(H_{\rm int}\), one common external
coefficient \(K\), all-left fermions, and the actual scalar or conjugate
scalar specified in each vertex.  Let \(d\ne0\) be the Wilson degree of the
bare \(\Delta\) line.  The active all-left charge-conjugate right neutrino
has fixed degree

\[
r=-d,
\]

while the left-neutrino line has \(l=0\).

Because the inverse-character dressed Majorana composite is total-neutral,
the two external family labels must obey

\[
(r+a)+(r+b)=0.
\]

Hence

\[
\boxed{s_M=a+b=2d.}
\]

For a Dirac scalar of total degree \(t_\Phi\),

\[
(l+a)+(r+b)+t_\Phi=0
\]

gives

\[
\boxed{s_D=a+b=d-t_\Phi.}
\]

There are two relevant metric cases:

\[
\begin{array}{c|c|c}
\text{metric scalar} & t_\Phi & s_D\\ \hline
\text{bare Wilson eigencomponent} & d & 0\\
\text{inverse-dressed/global-neutral component} & 0 & d
\end{array}
\]

Both are distinct from \(s_M=2d\).  The explicit joint-closure source has
\(d=1\) and gives \((s_M,s_D)=(2,1)\) in the second case.  A global
inversion of every Wilson, family and coefficient-line label gives
\(d=2\) and

\[
(s_M,s_D)=(1,2).
\]

The existing metric intertwiner is fibrewise; it has not yet constructed
the inverse-character metric lift or its corresponding charged coefficient
coupling.  Therefore the monolith's nonzero external Dirac charge is
conditional on both.  The algebraic bare-component vertex instead has a
distinct charge-zero family form.  None of this constructs both physical
maps on the same \(K\).

This calculation also explains why “the dressed scalar is neutral” cannot
be used to label the induced external family form as charge zero.  Fixed
Wilson degrees on the fermion atom must first be stripped.

---

## 4. Nonzero channel versus nonzero physical operator

The metric/bidoublet map

\[
Q(x)=x_0\,1_2+i x_j\sigma_j
\]

is explicit, equivariant and nonzero.  At the metric background,

\[
P_+Q(2\hat v)\ne0.
\]

The Pati--Salam neutrino Clebsch channel is also nonzero and
multiplicity-one.  These are kinematic facts.

The physical block is nevertheless

\[
D_{\nu,H}(2\hat v)
=\kappa\,Y_\nu P_+Q(2\hat v).
\]

The finite geometry allows the exact choice

\[
\kappa=1,\qquad Y_\nu=0,\qquad
Y_e=Y_u=Y_d=1.
\]

It retains a nonzero Higgs kinetic term and potential but makes the
neutrino map zero.  Therefore

\[
\boxed{
D_{\nu,H}(2\hat v)\ne0
\iff \kappa\ne0\text{ and }Y_\nu\ne0,}
\]

and neither factor is forced by the present metric construction.

Even the Pati--Salam-matched choice
\[
Y_\nu=Y_u=0,\qquad Y_e=Y_d=1
\]
has nonzero Higgs invariants \(a=b=4\).  The relation \(Y_\nu=Y_u\) does
not imply nonvanishing without \(Y_u\ne0\).

A sufficient conditional replacement is

\[
\kappa\ne0,\qquad
Y_\nu=Y_u,\qquad
Y_u\ne0.
\]

The last inequality remains empirical or must be promoted to a
vertical-Dirac nondegeneracy axiom.

---

## 5. Multiplicity no-go and fibrewise primitivity theorem

For every \(m\ge1\), let

\[
K_m=\mathbb C^m\otimes
(\chi_0\oplus\chi_1\oplus\chi_2).
\]

For any nondegenerate symmetric form \(q\) on \(\mathbb C^m\), the formula

\[
B_s(u\otimes e_a,v\otimes e_b)
=q(u,v)\delta_{a+b,s}
\]

defines a perfect charge-\(s\) form.  Thus \(V_{16}\otimes K_m\) has a full
Clifford action, common \(K\), CPT completion and any two desired perfect
charged forms for every \(m\).  Direct sum therefore disproves an
unconditional rank-three theorem.

If a coherent translation \(U\) satisfies

\[
Ue_aU^{-1}=e_{a+1},\qquad U^3=1,
\]

then

\[
\mathbb C^3\rtimes\mathbb Z_3\cong M_3(\mathbb C).
\]

At a point, every family module is

\[
K\cong\mathbb C^3\otimes\mathbb C^m
\]

and its family commutant is \(M_m(\mathbb C)\).  Here "one orbit" means
one copy of the simple transitive covariant module, not merely transitivity
on the three sector labels.

\[
\boxed{
\begin{aligned}
\dim K=3
&\iff m=1\\
&\iff K\text{ is one simple orbit}\\
&\iff K\text{ is a simple crossed-product module}\\
&\iff\operatorname{End}_{\rm fam}(K)=\mathbb C\\
&\iff[K]\text{ is primitive positive in }K_0(M_3(\mathbb C)).
\end{aligned}}
\]

For a bundle over \(X\), Morita equivalence instead gives

\[
\boxed{K\cong K_{\rm reg}\otimes F}
\]

where \(K_{\rm reg}=\ell_0\oplus\ell_1\oplus\ell_2\) is the actual flat-line
bundle.  The global family algebra is the generally nonconstant split
bundle

\[
\mathcal B=\underline{\operatorname{End}}(K_{\rm reg}),
\]

not \(X\times M_3\) unless a global projective/trivializing frame is
chosen.  Its commutant on \(K\) is
\(\underline{\operatorname{End}}(F)\).  Fibrewise rank three is equivalent
to \(\operatorname{rk}F=1\), but \(F\) may be a nontrivial line bundle.  For
compact \(X\),

\[
K_0(C(X,\mathcal B))\cong K^0(X),
\]

so global primitive \(K\)-theory is not equivalent to rank three without
a pushforward, triviality or normalization theorem.  This fibrewise
one-orbit premise is not produced by irreducibility of \(V_{16}\), whose
family commutant remains \(\underline{\operatorname{End}}(K)\).
For noncompact spacetime the corresponding statement uses
\(C_0(X,\mathcal B)\) and compact-support \(K\)-theory.

---

## 6. Two valid closure routes

### Route A: rank-three plus one nonzero Dirac map

Assume:

1. the full Clifford-module realization, hence common \(K\);
2. a perfect Majorana form \(B_{s_M}\);
3. a nonzero Dirac form \(B_{s_D}\) with \(s_D\ne s_M\);
4. \(\dim K=3\) for a point-valued coefficient, or
   \(\operatorname{rk}K=3\) for a coefficient bundle.

A perfect charge-\(s_M\) form makes the two sectors exchanged by the
reflection \(a\mapsto s_M-a\) have equal multiplicity.  At total rank three,
the only nonregular alternative is three copies of the fixed sector of
that reflection.  Every charge-\(s_D\) form with \(s_D\ne s_M\) vanishes on
that alternative.  The nonzero Dirac form excludes it.  Therefore

\[
\boxed{
K=K_{\rm reg}\quad\text{at a point},\qquad
K=K_{\rm reg}\otimes F,\ \operatorname{rk}F=1
\quad\text{over }X.}
\]

The bundle conclusion becomes literal \(K=K_{\rm reg}\) only after
trivializing or otherwise normalizing the residual line \(F\).

### Route B: two perfect forms plus primitivity

Assume instead that both distinct charged forms are perfect.  Their
composition constructs a nontrivial character translation, so

\[
K=mK_{\rm reg}\quad\text{at a point},\qquad
K=K_{\rm reg}\otimes F\quad\text{over }X.
\]

Fibrewise simplicity gives \(\operatorname{rk}F=1\).  A primitive
point/pushforward class or multiplicity-free index-exhaustion gives one
copy after its normalization has been specified.  Triviality of a residual
line bundle remains a separate global question.

These routes are logically sound but presently conditional.

---

## 7. Minimal remaining inputs

The exact missing data can now be stated without ambiguity:

1. **Operator-level physical realization.**  The stable physical carrier
   must actually preserve the complete \(A_+\)-action.
2. **Majorana nondegeneracy.**  The local seed
   \(k^R\) must be proved nowhere degenerate.
3. **Metric descent and activation.**  If the charge-\(d\) Dirac texture is
   desired, construct the inverse-character metric lift; in either metric
   convention prove \(\kappa Y_\nu\ne0\).
4. **Multiplicity selection.**  Prove rank three/a rank-one multiplicity
   bundle, fibrewise family simplicity, a primitive positive
   point/pushforward class with specified normalization, or the
   multiplicity-free APS exhaustion inequality
   \[
   0<K_{\rm phys}\le K_{\rm reg}.
   \]

No existing spectral-action potential, APS index, Pati--Salam covariance or
Clifford irreducibility supplies items 2--4.

---

## 8. Paper-level consequence

A standalone paper can now present:

- an exact common-\(K\) theorem under the explicit complete-module
  hypothesis;
- an exact charge dictionary for the bare and inverse-descended metric
  cases;
- exact factorization/nonvanishing criteria for the two neutrino maps;
- counterexamples showing why perfection, activation and multiplicity
  cannot be claimed yet;
- a single conditional family-closure theorem using either Route A or
  Route B.

That is a rigorous and compact chain.  It should not state that three
physical families have already been derived.

---

## Detailed proofs

- `interface_work/proof_round5/common_clifford_family_coefficient.md`
- `interface_work/proof_round5/dressed_delta_majorana_perfection_no_go.md`
- `interface_work/proof_round5/metric_higgs_neutrino_map_charge_and_nonvanishing.md`
- `interface_work/proof_round5/family_rank_three_primitivity.md`
