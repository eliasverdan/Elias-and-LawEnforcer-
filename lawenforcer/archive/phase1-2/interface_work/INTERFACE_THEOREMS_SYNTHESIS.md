# Interface theorems for the standalone metric-bundle paper

**Date:** 2026-07-23
**Purpose:** integrate the common \(\nu_R\) closure, the Higgs/metric
dictionary, and the physical family boundary-to-bulk map.

This is a synthesis of the three detailed notes in this directory.  It is
intended to be the dependency contract for the proposed standalone paper,
not a replacement for the full proofs.

## Executive result

The three missing interfaces do not have the same status.

| Interface | Strongest result now available | Irreducible remainder |
|---|---|---|
| Common \(\nu_R\) closure | Exact group/algebra theorem: the Wilson centralizer is the projective \(\Delta\)-stabilizer; the nonzero vector and its quadratic Majorana block remove the same phase and give the same global SM quotient | Nonzero activation and a stable vacuum; a global Wilson-compatible field needs the inverse boundary-character dressing |
| Higgs/metric dictionary | Exact representation theorem and no-go: the metric electroweak summand and spectral bidoublet have a unique-up-to-scale alignment, while the fibre spinor has no PS-linear map to the bidoublet | Bundle/operator map, real-slice choice, kinetic and potential matching, and a decision whether the spinor scalar is independent or composite |
| Family boundary-to-bulk map | Exact relative Calderón/Poisson construction; every selected index-one sector already has an actual positive-chiral zero mode | Selection of all three sectors as physical, product with \(V_{16}\), and cokernel vanishing if exactly three modes with no vectorlike pairs are claimed |

Thus one major gap has closed locally: the group and finite-algebra reductions
can be performed by the **same** rank-one \(\Delta_R/\nu_R\) field.  The
remaining obstruction is no longer ambiguity about the symmetry pattern; it
is the existence and dynamics of the required global field configuration.

The Higgs question also has a sharp answer: the metric can select the
spectral Higgs **direction**, but it does not currently supply the propagating
finite one-form or its normalization.

The family problem now has an actual boundary-to-bulk operator, but it is
necessarily a relative three-block construction.  A single bulk-cover
pushforward is topologically impossible in the present Wilson complement.

## 1. Common notation

Use the effective Pati--Salam group

\[
 G_{\rm PS}^{\rm f}
 =
 \frac{SU(4)\times SU(2)_L\times SU(2)_R}
 {\langle(-1_4,-1_2,-1_2)\rangle}.
\]

Its product cover is denoted

\[
 \widetilde G_{\rm PS}
 =SU(4)\times SU(2)_L\times SU(2)_R .
\]

Let

\[
 \omega=e^{2\pi i/3},
\qquad
 W=
 \left(
  \operatorname{diag}(\omega,\omega,\omega,1),
  1_2,
  \operatorname{diag}(\omega,\omega^2)
 \right).
\]

The right-breaking parent spectral field is

\[
 \Delta_R\in(\mathbf4,\mathbf1,\mathbf2),
\qquad
 \Delta_0=w\,e_\ell\otimes e_{R,+},
\qquad w\ne0.
\]

The all-left-handed finite matter convention instead contains
\((\bar{\mathbf4},\mathbf1,\mathbf2)\).  Their relation is charge conjugation:
it is complex-linear only after replacing one bundle by its conjugate.  This
convention must be stated whenever the bosonic \(\Delta_R\) and fermionic
\(\nu_R\) supports are compared.

For the boundary geometry, write

\[
 M=S^3/T^*,
\qquad
 H_1(M;\mathbb Z)\cong\mathbb Z_3,
\]

and let \(\ell_a\), \(a=0,1,2\), be the three flat character lines with
\(\chi_a(g)=\omega^a\).

## 2. The common \(\nu_R/\Delta_R\) joint-closure theorem

### Theorem A: common group and algebra closure

Assume:

1. \(\Delta_0\) is the same decomposable bosonic support used in the
   topological/Wilson and spectral parent descriptions, after the explicit
   charge-conjugation convention;
2. the Wilson eigenspaces are aligned with the two partial supports of
   \(\Delta_0\);
3. the parent finite Dirac datum has \(k^R\ne0\).

Then:

\[
 C_{\widetilde G_{\rm PS}}(W)
 =
 \operatorname{Stab}_{\widetilde G_{\rm PS}}([\Delta_0]).
\]

This is the rank-five projective stabilizer.  Fixing the nonzero vector
correlates its two residual phases:

\[
 C(W)\cap\operatorname{Stab}(\Delta_0)
 =
 \operatorname{Stab}(\Delta_0).
\]

Its Lie algebra is

\[
 \mathfrak{su}(3)_C\oplus\mathfrak{su}(2)_L
 \oplus\mathfrak u(1)_Y,
\qquad
 Y=T_{3R}+\frac{B-L}{2}.
\]

At global-group level,

\[
 \operatorname{Stab}_{\widetilde G_{\rm PS}}(\Delta_0)
 \cong
 \frac{SU(3)_C\times SU(2)_L\times U(1)_Y}{\mathbb Z_3},
\]

while in the faithful Pati--Salam quotient,

\[
 \boxed{
 \operatorname{Stab}_{G_{\rm PS}^{\rm f}}(\Delta_0)
 \cong
 \frac{SU(3)_C\times SU(2)_L\times U(1)_Y}{\mathbb Z_6}.}
\]

The same partial supports give

\[
 \mathcal A_N
 =
 M_3(\mathbb C)\oplus\mathbb C_\ell
 \oplus\mathbb H_L\oplus\mathbb C_R.
\]

The generalized second-order fluctuation contains

\[
 H_{\dot aI\dot bJ}
 =(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI}.
\]

At \(\Delta_0\), its only active right-neutrino entry is

\[
 M_R=H_{+\ell,+\ell}=(k^R)^*w^2\ne0.
\]

The finite first-order condition on this same support has the unique largest
equalizer

\[
 \boxed{
 \mathcal A_{\rm SM}
 =
 M_3(\mathbb C)\oplus\mathbb H_L\oplus\mathbb C.}
\]

Its faithful unimodular unitary action has the same global
\(\mathbb Z_6\) kernel.  Hence the group-stabilizer and finite-algebra lanes
close to the same global Standard Model group, not merely isomorphic Lie
algebras.

### Proof in adapted coordinates

An element of the projective stabilizer has the form

\[
 u_4=\operatorname{diag}(A,z),
\qquad
 A\in U(3),\quad \det(A)z=1,
\]

\[
 u_R=\operatorname{diag}(r,r^{-1}),
\qquad r\in U(1),
\]

with arbitrary \(u_L\in SU(2)_L\).  This is exactly the centralizer of the
displayed \(W\).  It acts on \(\Delta_0\) by the scalar \(rz\).  Fixing the
line imposes no relation between \(r\) and \(z\); fixing the vector imposes

\[
 rz=1.
\]

This removes one \(U(1)\) and leaves \(Y\).  Parameterizing the remaining
subgroup by

\[
 (g_3,g_2,t)\longmapsto
 \left(
  \operatorname{diag}(tg_3,t^{-3}),
  g_2,
  \operatorname{diag}(t^3,t^{-3})
 \right)
\]

gives a \(\mathbb Z_3\) kernel in the product cover.  Quotienting the
Pati--Salam diagonal \(\mathbb Z_2\) enlarges it to the standard
\(\mathbb Z_6\) kernel.

On the active finite subspace

\[
 N_R=\operatorname{span}\{\nu_R,J\nu_R\},
\]

the two residual complex factors act through \(z_R\) and \(z_\ell\).
For \(M_R\ne0\), the double commutator factorizes through

\[
 (z_\ell(a)-z_R(a))(z_R(b)-z_\ell(b)).
\]

Requiring it to vanish for every pair forces \(z_\ell=z_R\), which is the
associative version of removing the same residual line phase.

### Corollary A.1: Wilson-compatible global dressing

The displayed Wilson element preserves the line but not the vector:

\[
 W\Delta_0=\omega\Delta_0.
\]

Therefore an untwisted covariantly constant \(\Delta_0\) is projected out.
On the common boundary, however, the inverse flat line exists.  In an
equivariant frame on the boundary cover, define the invariant tensor

\[
 \widehat\Delta_0
 =
 s_{\chi_2}\otimes\Delta_0
 \in\ell_2\otimes E_\Delta,
\qquad
 \chi_2=\chi_1^{-1}.
\]

Then

\[
 (\chi_2\chi_1)(g)=1,
\]

so \(\widehat\Delta_0\) has trivial combined boundary holonomy.  Its quadratic
Majorana composite is also invariant:

\[
 (\chi_2\chi_1)^2=1.
\]

This supplies the correct candidate bundle for a global common field.  It
does not yet prove that the line extends with the required connection over
the Wilson complement, that the section solves its field equation, or that
its vacuum is stable.

### Exact scope

Theorem A closes the common-support and common-global-group problem.  It does
not prove:

- \(k^R\ne0\) from the bare metric bundle;
- \(w\ne0\) dynamically;
- global extension and normalizability of \(\widehat\Delta_0\);
- stability under the unmodified transferred spectral potential;
- equality of the transferred spectral action and the matched positive EFT.

The current unmodified one-generation parent potential still has a reachable
global minimum at \(\Delta=0\).  The positive rank-one matched EFT supplies
an admissible vacuum only with additional coefficients and scale \(w\).

## 3. Higgs and metric-order-parameter dictionary

There are three distinct objects:

1. the metric electroweak order parameter
   \(\sigma_g\subset\mathbf{10}\);
2. the parent finite-one-form bidoublet
   \(\Phi\in(\mathbf1,\mathbf2,\mathbf2)\);
3. the fibre-spinor scalar
   \[
   N_L\oplus N_R^c
   =
   (\mathbf4,\mathbf2,\mathbf1)
   \oplus(\bar{\mathbf4},\mathbf1,\mathbf2).
   \]

### Theorem B: unique alignment and linear-identity no-go

The metric vector restricts as

\[
 \mathbf{10}
 \downarrow G_{\rm PS}
 =
 (\mathbf6,\mathbf1,\mathbf1)
 \oplus(\mathbf1,\mathbf2,\mathbf2).
\]

After complexifying the metric electroweak summand,

\[
 \operatorname{Hom}_{G_{\rm PS},\mathbb C}
 \left(
  (\mathbf1,\mathbf2,\mathbf2),
  \Phi
 \right)
 \cong\mathbb C.
\]

Thus the metric and spectral bidoublet have one equivariant alignment map
\(I\), unique up to scale and the conventional \(SU(2)\) epsilon.

By contrast,

\[
 \operatorname{Hom}_{G_{\rm PS},\mathbb C}(N_L,\Phi)=0,
\qquad
 \operatorname{Hom}_{G_{\rm PS},\mathbb C}(N_R^c,\Phi)=0.
\]

The fibre spinor therefore cannot be linearly identified with the spectral
bidoublet before Pati--Salam breaking.

After restriction to the Standard Model,

\[
 h_\nu\in(\mathbf1,\mathbf2)_{-1/2},
\qquad
 H_F\in(\mathbf1,\mathbf2)_{+1/2},
\]

and the only representation match is the antilinear charge conjugation

\[
 C_2h_\nu=i\sigma_2h_\nu^*.
\]

It follows that the metric section, spectral finite one-form, and spinor
scalar are not one microscopic field.

### Recommended conservative dictionary

Use

\[
 \boxed{
 \Phi(x)=\Phi_0+h_F^{\rm PS}(x),
\qquad
 \Phi_0
 =v_F\frac{I(\sigma_g)}{\|I(\sigma_g)\|}.}
\]

The roles are then unambiguous:

- \(\sigma_g\) fixes the bidoublet orientation;
- \(v_F\) fixes the physical amplitude and is not supplied by the normalized
  metric direction;
- \(h_F^{\rm PS}\) is the propagating spectral fluctuation;
- no metric kinetic term is counted as a second spectral Higgs kinetic term.

If the monolith's spinor scalar is retained as the sole low-energy Higgs,
one must separately impose and derive

\[
 H_F=\zeta\,i\sigma_2h_\nu^*.
\]

Until its operator, wave-function and potential matching are proved, this is
an EFT matching condition, not a field identity.

### Optional Pati--Salam-covariant composite lift

There is a unique bilinear channel

\[
 N_L\otimes\Delta_R^\dagger
 =
 (\mathbf1,\mathbf2,\mathbf2)
 \oplus(\mathbf{15},\mathbf2,\mathbf2).
\]

The singlet projection \(P_1\) gives

\[
 \Phi_{\nu\Delta}
 =
 \frac1{v_R}P_1(N_L\otimes\Delta_R^\dagger).
\]

After \(\Delta_R\) condenses, one column reduces to the spinor doublet up to a
Clebsch coefficient and charge conjugation.  Treating
\(\Phi_{\nu\Delta}\) as the finite one-form is a new compositeness
hypothesis and changes the microscopic field dependence of the finite Dirac
operator.

### Matching conditions required for a one-Higgs claim

A true microscopic identification must prove all of:

1. a bundle-level real intertwiner \(I\);
2. the correct real slice and degree-of-freedom count of the parent
   bidoublet;
3. equality of the operator-valued Yukawa embedding;
4. canonical kinetic normalization, schematically
   \[
   |\zeta|^2 Z_F=Z_\nu;
   \]
5. equality of the pulled-back potentials and a stable common vacuum;
6. decoupling of every orthogonal scalar mode;
7. absence of duplicate integration over \(\sigma_g\), \(H_F\), and
   \(h_\nu\).

For the standalone paper, the conservative background-alignment dictionary
is presently the clean option.

## 4. Physical family boundary-to-bulk map

For each character \(a=0,1,2\), let

\[
 D^+_{W,a}:
 H^1_{\rm APS}(W,S^+_{\mathfrak s_a})
 \longrightarrow
 L^2(W,S^-_{\mathfrak s_a})
\]

be the selected relative Dirac operator.  The audited boundary operators are
invertible and

\[
 \operatorname{ind}D^+_{W,a}=1.
\]

### The literal boundary-to-bulk map

Let \(\mathfrak C_a\) be the Calderón projector and define the
APS-compatible Cauchy space

\[
 \Lambda_a^{\rm APS}
 =
 \operatorname{ran}\mathfrak C_a
 \cap\ker P_{\ge0}(B_a),
\]

with the sign adjusted if the opposite APS convention is used.

Boundary trace and the Poisson solution operator are inverses:

\[
 \tau_a:
 \ker D^+_{W,a}\stackrel{\cong}{\longrightarrow}
 \Lambda_a^{\rm APS},
\qquad
 \mathcal P_a:
 \Lambda_a^{\rm APS}\stackrel{\cong}{\longrightarrow}
 \ker D^+_{W,a}.
\]

Therefore

\[
 \boxed{\mathcal P_a\text{ is the actual boundary-to-bulk map}.}
\]

Its source is the Calderón/APS-compatible subspace, not the entire boundary
character section space.

### Theorem C: relative family operator

Choose the three sector extensions and form

\[
 \mathcal D^+_{\rm rel,16}
 =
 \bigoplus_{a=0}^2
 \left(D^+_{W,a}\widehat\otimes1_{V_{16}}\right).
\]

Then its virtual equivariant index is

\[
 \operatorname{Ind}\mathcal D^+_{\rm rel,16}
 =
 [V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
\]

More strongly, index one already implies

\[
 \dim\ker D^+_{W,a}
 =
 1+\dim\operatorname{coker}D^+_{W,a}
 \ge1.
\]

Thus every selected block contains at least one actual positive-chiral bulk
solution.  Cokernel vanishing is not needed for existence; it is needed for
the exact minimal statement

\[
 \dim\ker D^+_{W,a}=1
\]

and the absence of extra vectorlike pairs.

If:

1. all three blocks are selected as one physical external direct sum;
2. the external product with the intrinsic \(V_{16}\) is the physical
   fermion operator;
3. APS chirality is matched to the required four-dimensional chirality; and
4. every block has vanishing cokernel,

then

\[
 \boxed{
 \ker\mathcal D^+_{\rm rel,16}
 \cong
 V_{16}\otimes
 (\chi_0\oplus\chi_1\oplus\chi_2).}
\]

This is exactly three orthogonal positive-chiral Pati--Salam \(16\)'s before
CPT completion.

### No-cover theorem

The canonical boundary cover

\[
 S^3/Q_8\longrightarrow S^3/T^*
\]

does not extend over \(W\).  Its obstruction class in

\[
 H^2(W,M;\mathbb Z_3)
\]

is nonzero.  Consequently the three-block operator cannot be reinterpreted
as the pushforward of one untwisted Dirac operator on a bulk threefold cover.

The correct family construction is therefore relative and external.  This
is a structural endpoint of the current geometry, not a missing
computational trick.

### Finite-rank analytic completion

For any fixed index-one block, finite-dimensional Fredholm reduction gives
an interior-supported finite-rank smoothing perturbation \(Q_a\) such that

\[
 D^+_{W,a}+Q_a
\]

has the same principal symbol and APS boundary operator, is surjective, and
has a one-dimensional kernel.  Hence there is no abstract Fredholm
obstruction to exact one-mode representatives.

This does not prove cokernel vanishing for the unperturbed geometric
operator.  The \(Q_a\) are new analytic data and must separately be shown to
respect locality, gauge covariance, reality, grading, and a common
\(Y^{14}\) origin.

## 5. Combined theorem chain

The proposed standalone chain should now be written as

\[
\begin{array}{c}
\text{DeWitt }(6,4)
\longrightarrow
(\mathcal A_{\rm PS},V_{16})
\\[2mm]
\downarrow
\\[-1mm]
\text{rank-one supports }[\Delta_0]
\longrightarrow
\left\{
\begin{array}{l}
C(W)=\operatorname{Stab}[\Delta_0],\\
\mathcal A_N
\end{array}
\right.
\\[3mm]
\downarrow\quad
\widehat\Delta_0\ne0,\;k^R\ne0
\\[-1mm]
\left\{
\begin{array}{l}
\operatorname{Stab}(\Delta_0)=G_{\rm SM},\\
\operatorname{Eq}(D_M)=\mathcal A_{\rm SM}
\end{array}
\right.
\\[3mm]
\downarrow
\\[-1mm]
\text{four-dimensional product spectral action}.
\end{array}
\]

The electroweak field dictionary runs beside this chain:

\[
 \sigma_g
 \xrightarrow[\text{direction only}]{\,I\,}
 \Phi_0,
\qquad
 \Phi=\Phi_0+h_F^{\rm PS}.
\]

The family coefficient runs as a relative external product:

\[
 \ell_0\oplus\ell_1\oplus\ell_2
 \xrightarrow{\;\oplus\mathcal P_a\;}
 \bigoplus_a\ker D^+_{W,a}
 \xrightarrow{\;\widehat\otimes V_{16}\;}
 \mathcal H_{\rm family}.
\]

These three arrows use the same boundary character system, but they do not
turn the boundary cover into a bulk deck symmetry.

## 6. Assumption ledger for the paper

| Label | Assumption | Needed for | Current status |
|---|---|---|---|
| \(J_{\rm supp}\) | Bosonic \(\Delta_R\) and fermionic Majorana line are related by the fixed charge-conjugation/common-support convention | Joint group/algebra closure | Explicit interface datum |
| \(B_\Delta\) | \(\Delta_R\) is dressed by the inverse boundary character and extended over the relevant physical region | Global Wilson-compatible condensate | Boundary candidate derived; bulk realization open |
| \(A_\Delta\) | \(k^R\ne0\) and \(w\ne0\) | Actual SM reduction | Not forced by bare geometry |
| \(D_\Delta\) | The chosen \(\Delta\) background is stable in the action being used | Dynamical breaking | False for the unmodified audited global branch; possible in matched EFT |
| \(H_I\) | Bundle/real intertwiner aligns metric bidoublet and finite one-form | Higgs direction dictionary | Representation map unique; bundle map open |
| \(H_Z\) | Kinetic, Yukawa and potential matching give one normalized Higgs | One microscopic Higgs | Open |
| \(F_{\rm sel}\) | All three relative character sectors form one physical Hilbert space | Three families | Physical selection premise |
| \(F_{\rm prod}\) | The relative APS kernels are externally tensored with \(V_{16}\) in the physical operator | Pati--Salam families | Canonical construction once adopted; not selected by topology |
| \(F_{\rm chir}\) | APS and observed four-dimensional chiralities are identified | Physical chirality | Open interface |
| \(F_{\rm cok}\) | \(\operatorname{coker}D^+_{W,a}=0\) for every block | Exactly three, no vectorlike zero modes | Open for the unperturbed operator |

## 7. Immediate proof programme

The next work should be done in this order.

### 1. Global \(\Delta_R\) bundle

Construct the extension of

\[
 \ell_2\otimes E_\Delta
\]

over the physical Wilson region, write its covariant derivative, and determine
whether a finite-action section with boundary value
\(s_{\chi_2}\otimes\Delta_0\) exists.  This is the remaining global part of
Theorem A.  It must include the gradient energy and must not assume that a
projectively preserved line is a constant zero mode.

### 2. Unperturbed Wilson-complement cokernel

For each \(a\), prove or disprove an adjoint coercive estimate for
\[
 (D^+_{W,a})^*.
\]

The required inputs are the curvature term in the relevant Weitzenböck
formula, the APS boundary sign and spectral gap, and the selected
spin\(^{c}\) connection.  A positive estimate closes
\(F_{\rm cok}\).  A counterexample would show that the model contains
additional vectorlike zero modes and that the finite-rank stabilization is a
genuine new EFT input.

### 3. Bundle/operator Higgs intertwiner

Construct

\[
 I:R_-^4\otimes\mathbb C
 \longrightarrow\Omega^1_{D_F,\rm bidoublet}
\]

as a bundle map, impose the real structures on both sides, and compute the
two kinetic normalizations.  Then decide between:

1. independent spectral Higgs plus metric alignment;
2. a post-breaking locking \(H_F=\zeta C_2h_\nu\); or
3. the composite lift \(\Phi_{\nu\Delta}\).

Only after this decision should the scalar potential be rewritten.

### 4. Real graded family product

Write the relative direct-sum operator together with its grading, real
structure, \(V_{16}\) action and four-dimensional product.  This will decide
whether \(F_{\rm prod}\) and \(F_{\rm chir}\) are merely declared or can be
promoted to an explicit unbounded-product theorem.

### 5. Dynamics last

After the field and family maps are fixed, compare:

- the transferred parent spectral scalar polynomial;
- the matched positive Pati--Salam EFT;
- the reduced Standard Model product spectral action.

Do not equate their fields or Hessians before a matching calculation.

## 8. Recommended standalone-paper claim

The following is now defensible:

> The Wilson reduction and the finite first-order equalizer are two shadows of
> the same decomposable \(\Delta_R/\nu_R\) support.  The Wilson element fixes
> its projective line, while a nonzero inverse-character-dressed vector removes
> the residual abelian phase; the quadratic Majorana block generated by that
> same field imposes the identical finite-algebra equalizer.  The resulting
> effective global group and finite algebra are the Standard Model
> \(\mathbb Z_6\) quotient and
> \(\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)\).  The metric section fixes
> a unique spectral-bidoublet direction but not its dynamics.  The three
> boundary characters define a relative three-block family operator whose
> selected sectors each contain an actual positive-chiral mode; exact
> three-family minimality additionally requires cokernel vanishing and the
> physical external-product identification.

The paper must immediately state that nonzero activation, stable vacuum
selection, Higgs normalization, physical family selection, and the
unperturbed cokernel theorem remain separate obligations.

## 9. Detailed companion notes

- `joint_nuR_closure.md`: complete group, global quotient, algebra equalizer,
  quadratic Majorana and boundary-character proof.
- `higgs_metric_dictionary.md`: representation decompositions, alignment
  theorem, no-go, optional composite lift, normalization and no-double-counting
  ledger.
- `family_boundary_bulk_map.md`: extension categories, Calderón/Poisson map,
  relative functor, no-cover theorem, actual-kernel conditions and next
  analytic lemmas.
- `verify_interface_claims.py`: finite convention audit for Wilson phases,
  charges, stabilizer dimensions, the \(\mathbb Z_6\) kernel and index-one
  implications.
