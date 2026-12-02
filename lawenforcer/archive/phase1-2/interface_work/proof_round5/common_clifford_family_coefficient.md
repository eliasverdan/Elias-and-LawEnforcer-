# Common family coefficient from the full vertical Clifford module

## Verdict

This obligation can be proved.

If the physical particle bundle is retained as a module for the complete
positive-chiral vertical Clifford algebra, then it has the unique form

\[
\boxed{\mathcal E_{\rm P}\cong\mathcal V_{16}\otimes K.}
\]

After restriction to Pati--Salam,

\[
\mathcal E_{\rm P}
\cong
\bigl((\mathbf4,\mathbf2,\mathbf1)\otimes K\bigr)
\oplus
\bigl((\bar{\mathbf4},\mathbf1,\mathbf2)\otimes K\bigr).
\]

Consequently the left and right Pati--Salam particle blocks carry the same
family coefficient:

\[
\boxed{K_L\cong K_R\cong K.}
\]

Moreover, after the fixed gauge Wilson holonomy is stripped off, every
deck action compatible with the full vertical Clifford action is
\(1_{V_{16}}\otimes\rho_K\).  Thus the same character multiplicities occur
throughout the complete \(V_{16}\), rather than being chosen separately
on quarks, leptons, left and right blocks.

This conclusion does not follow from Pati--Salam covariance alone.  It
depends essentially on retaining the parent vertical Clifford module.

---

## 1. The positive chiral Clifford algebra

Complexification of the even Clifford algebra in ten vertical dimensions
gives

\[
\operatorname{Cl}^{0}_{10,\mathbb C}
\cong
M_{16}(\mathbb C)\oplus M_{16}(\mathbb C).
\]

Let \(e_+\) be the positive vertical chirality idempotent.  The algebra
acting on the positive half-spinor is

\[
A_+
:=
e_+\operatorname{Cl}^{0}_{10,\mathbb C}
\cong
M_{16}(\mathbb C)
\cong
\operatorname{End}_{\mathbb C}(V_{16}).
\]

The \(V_{16}\) is the unique simple left \(A_+\)-module.

The \(14\)-dimensional Majorana--Weyl decomposition in the monolith is

\[
\Delta_{14}^{+}
\cong
(S_4^+\otimes V_{16})
\oplus
(S_4^-\otimes\overline V_{16}).
\]

The first summand is the particle half and the second is its CPT image.
The result below concerns the internal particle coefficient before the
CPT completion.

---

## 2. Morita evaluation theorem

### Theorem

Let \(E\) be any finite-dimensional left \(A_+\)-module.  Define its
multiplicity space by

\[
K
:=
\operatorname{Hom}_{A_+}(V_{16},E).
\]

Then evaluation is an \(A_+\)-module isomorphism

\[
\boxed{
\operatorname{ev}:
V_{16}\otimes K
\stackrel{\sim}{\longrightarrow}E,
\qquad
v\otimes T\longmapsto T(v).}
\]

The multiplicity space \(K\) is unique up to canonical isomorphism.

### Proof

The algebra \(A_+\cong M_{16}(\mathbb C)\) is simple Artinian.  Every
finite module is semisimple, and its only simple constituent is the
defining module \(V_{16}\).  Hence

\[
E\cong V_{16}^{\oplus m}
\]

for a unique \(m\ge0\).  The space
\(\operatorname{Hom}_{A_+}(V_{16},E)\) is \(\mathbb C^m\), and evaluation
identifies

\[
V_{16}\otimes\mathbb C^m
\cong
V_{16}^{\oplus m}
\cong E.
\]

This is precisely the Morita equivalence between
\(M_{16}(\mathbb C)\)-modules and complex vector spaces. \(\square\)

The same proof works fibrewise for a bundle of full matrix algebras.  If
\(\mathcal A_+\cong\operatorname{End}(\mathcal V_{16})\), set

\[
K=\underline{\operatorname{Hom}}_{\mathcal A_+}
(\mathcal V_{16},\mathcal E_{\rm P}).
\]

Then the bundle evaluation map gives

\[
\mathcal V_{16}\otimes K
\stackrel{\sim}{\longrightarrow}
\mathcal E_{\rm P}.
\]

This uses an **actual global splitting**
\(\mathcal A_+=\operatorname{End}(\mathcal V_{16})\), not merely a
fibrewise matrix-algebra description, an unsplit Azumaya class, or equality
in a stable \(K\)-group.  For a nonsplit Azumaya bundle the multiplicity
object can itself be twisted, and the displayed ordinary vector bundle
\(K\) need not exist.

---

## 3. Pati--Salam restriction

The positive half-spinor restricts as

\[
V_{16}\!\downarrow_{G_{\rm PS}}
=
V_L\oplus V_R,
\]

where

\[
V_L=(\mathbf4,\mathbf2,\mathbf1),
\qquad
V_R=(\bar{\mathbf4},\mathbf1,\mathbf2).
\]

Applying the restriction functor to the Morita factorization gives

\[
E\!\downarrow_{G_{\rm PS}}
=
(V_L\otimes K)
\oplus
(V_R\otimes K).
\]

Thus no independent spaces \(K_L\) and \(K_R\) occur:

\[
\boxed{K_L=K_R=K}
\]

up to the canonical Morita isomorphism.

This is stronger than an equality of dimensions.  Every family
endomorphism commuting with \(A_+\) is, by the double-centralizer theorem,

\[
\operatorname{End}_{A_+}(E)
\cong
1_{V_{16}}\otimes\operatorname{End}(K).
\]

It therefore acts identically on all Pati--Salam components of one
complete vertical atom.

---

## 4. Factorization of the Wilson/deck action

The physical deck lift contains a fixed gauge Wilson component.  Let
\(g\in\mathbb Z _3\), let \(w_g\) be its fixed coherent action on
\(V_{16}\), and
suppose the total lift \(\rho_E(g)\) is covariant for the parent Clifford
action:

\[
\rho_E(g)\,a\,\rho_E(g)^{-1}
=
\alpha_g(a),
\qquad
\alpha_g(a)=w_ga w_g^{-1},
\qquad a\in A_+.
\]

Under \(E\cong V_{16}\otimes K\), define

\[
T_g
=
(w_g^{-1}\otimes1)\rho_E(g).
\]

Then

\[
T_gaT_g^{-1}=a
\]

for every \(a\in A_+\).  Hence \(T_g\) lies in the commutant:

\[
T_g=1_{V_{16}}\otimes\rho_K(g).
\]

Therefore

\[
\boxed{
\rho_E(g)
=
w_g\otimes\rho_K(g).}
\]

For this to be a factorization into honest deck representations, the
\(w_g\) must satisfy the group law coherently.  If the chosen spin/Wilson
lift is only projective, with cocycle \(c(g,h)\), then the residual
\(\rho_K\) is projective with the compensating cocycle.  The Morita
factorization still identifies one common multiplicity object, but an
ordinary character decomposition of \(K\) requires cancellation or
trivialization of that cocycle.

The fixed gauge phases may vary across the states inside \(V_{16}\), but
the residual family representation \(\rho_K\) is one common factor.
Equivalently, after the gauge Wilson line is stripped, the deck-character
decomposition is uniform across the complete atom.

This is the exact condition needed to extend a family translation:

\[
U_K:K\longrightarrow K\otimes\chi
\]

acts on the full physical particle carrier as

\[
1_{V_{16}}\otimes U_K.
\]

---

## 5. CPT completion

The \(14\)-dimensional Majorana condition supplies the conjugate half

\[
\mathcal E_{\rm A}
\cong
\overline{\mathcal V}_{16}\otimes\overline K.
\]

Thus the real completed coefficient is

\[
\mathcal E_{\rm P}\oplus\mathcal E_{\rm A}
\cong
(\mathcal V_{16}\otimes K)
\oplus
(\overline{\mathcal V}_{16}\otimes\overline K).
\]

CPT does not give a particle self-duality
\(K\cong K^*\).  It only places \(\overline K\) on the separate
antiparticle half.  The common-\(K\) result comes from the full matrix
Clifford algebra, not from CPT.

---

## 6. Sharp scope and countermodel without the parent algebra

If only the reduced Pati--Salam algebra is retained, \(V_L\) and \(V_R\)
are inequivalent irreducible modules.  Then

\[
(V_L\otimes K_L)\oplus(V_R\otimes K_R)
\]

is Pati--Salam covariant for arbitrary, unrelated \(K_L,K_R\).
KO reality supplies conjugate antiparticle blocks but still does not
identify the two particle coefficients.

Therefore:

\[
\boxed{
\text{Pati--Salam covariance and reality alone do not prove common \(K\).}}
\]

The proof closes only if the standalone paper retains the parent
\(A_+=e_+\operatorname{Cl}^{0}_{10,\mathbb C}\) action, or explicitly
requires the Wilson-reduced theory to descend from that complete module.

This condition is already the natural reading of the monolith's
\(14\)-dimensional Clifford factorization.  It should be made explicit at
the interface where the extra family coefficient is introduced.

There is also an actual-versus-stable caveat.  The round-four realization
currently constructs a class in the vertical-module \(K\)-group.  The
Morita theorem above applies to an actual bundle
\(\mathcal E_{\rm P}\) with an actual \(\mathcal A_+\)-action and compatible
deck lift.  Equality of stable classes alone does not construct that bundle
or its operator.  Thus the algebraic common-\(K\) theorem is closed, while
its use in the physical family map remains conditional on the
full-module-preserving realization bridge.

---

## 7. What this theorem does not select

The Morita theorem determines the factorized form, not the dimension or
deck representation of \(K\).  Every

\[
V_{16}\otimes K
\]

is a valid complete vertical Clifford module.  In particular,

\[
K=\chi_0,\qquad
K=3\chi_1,\qquad
K=m(\chi_0\oplus\chi_1\oplus\chi_2)
\]

are all compatible with the result.

The monolith states this scope explicitly: the continuous \(14\)-dimensional
Dirac geometry supplies one \(V_{16}\) atom, not the chosen multiplicity
space.  Thus common \(K\) is proved, while rank three remains a separate
selection problem.

---

## 8. Source anchors

- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 22562--22622:
  real \(14\)-dimensional Clifford algebra, graded factorization and the
  \(V_{16}\oplus\overline V_{16}\) Majorana--Weyl decomposition.
- Same source, lines 22624--22661: the physical Dirac/gauge action on the
  complete vertical spinor.
- Same source, lines 19577--19602: the one-atom theorem and the explicit
  statement that coefficient multiplicity remains conditional.
- `interface_work/proof_round3/family_selection_endpoint.md`, Sections
  2.2--2.4: complete physical \(V_{16}\), CPT half and family coefficient.
- `interface_work/proof_round2/real_graded_family_product.md`, Sections
  2--4: complex \(V_{16}\) product and minimal CPT completion.
- `THREE_GENERATION_FINITE_TRIPLE_GATE_v94.md`, Sections 1--3: the adopted
  factorized three-generation representation and explicit statement that
  multiplicity three is admitted rather than predicted.
