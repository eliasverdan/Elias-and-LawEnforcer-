# Conditional stable auxiliary-to-physical realization

## Verdict

There is a unique natural **candidate** at the level at which an index is
designed to operate: the stable chiral matter class.  It does not require
cokernel vanishing and it does not identify the auxiliary operator on \(W\)
with the Lorentzian operator on \(X\).

However, this candidate becomes a physical realization only after imposing
the explicit index-to-matter normalization

\[
\boxed{
1\in K^0({\rm pt})
\quad\longmapsto\quad
[\mathcal V_{16}^X].}
\]

The \(14\)-dimensional Clifford theorem determines **which complete
vertical module** appears on the right.  Neither that theorem nor the APS
index proves that one auxiliary index unit must be realized as one physical
matter atom.  The uniqueness result below classifies the bridge once this
correspondence axiom is adopted; it does not derive the axiom.

There is no canonical realization at the stronger kernel level.  An
index-one Fredholm operator need not have a one-dimensional kernel, and no
functorial rule can select a preferred line inside all of its possible
kernels.

The only currently rigorous candidate therefore has two independent
components:

1. push the auxiliary APS class to a point and use its index as a stable
   multiplicity;
2. construct the physical kinetic symbol directly on \(X\), using the
   common spatial link \(M\) only when the homogeneous
   \(X\simeq\mathbb R\times M\) branch is selected.

Conditional on the correspondence axiom, this also resolves the apparent
conflict with the Pati--Salam-twisted APS index.  The physical \(V_{16}\)
is attached **after** the auxiliary index pushforward.  Coupling the
nontrivial cocharacter bundle to the auxiliary Dirac problem defines a
different theory and gives the indices computed in
`twisted_ps_aps_index.md`.

---

## 1. The two geometries

Let

\[
 M=S^3/T^*,\qquad
 W=\overline X_{\rm idx}\setminus\operatorname{int}P_{E_6}.
\]

The compact K3 completion \(\overline X_{\rm idx}\) and its Wilson complement
\(W\) are auxiliary index geometries.  They are not the Lorentzian base
\(X\) of the metric bundle.

On a globally hyperbolic branch the physical base has

\[
 X\simeq\mathbb R_t\times\Sigma_{\rm spatial}.
\]

The monolith identifies the GUT-scale spatial topology with \(M\).  A global
identification

\[
 X\simeq\mathbb R_t\times M
\]

is the homogeneous branch used by the spectral-action calculations, but the
manuscript also permits a small-scale \(M\)-microstructure inside a different
large-scale spatial manifold.  The global flat-line construction below is
therefore unconditional only in the homogeneous branch.  Otherwise its
\(\mathbb Z_3\) labels remain external boundary labels until a classifying
map \(X\to B\mathbb Z_3\) is supplied.

The physical vertical Clifford decomposition independently supplies a
bundle

\[
 \mathcal V_{16}^X\longrightarrow X
\]

whose fibre is the complete chiral \(\operatorname{Spin}(10)\) module
\(V_{16}\).  Its Pati--Salam restriction is

\[
 V_{16}\!\downarrow_{G_{\rm PS}}
 =
 (\mathbf4,\mathbf2,\mathbf1)
 \oplus
 (\bar{\mathbf4},\mathbf1,\mathbf2).
\]

This physical bundle is not obtained by coupling the auxiliary Dirac
operator to the cocharacter bundle on \(W\).

To retain the complete module, let
\(\operatorname{Vect}_{\rm vert}(X)\) be the category of finite-rank
physical bundles with their specified vertical Clifford/gauge-module
action, and let

\[
 K^0_{\rm vert}(X)
 =
 K_0\bigl(\operatorname{Vect}_{\rm vert}(X)\bigr).
\]

There is a forgetful homomorphism

\[
 \operatorname{For}:K^0_{\rm vert}(X)\longrightarrow K^0(X).
\]

The realization is constructed in \(K^0_{\rm vert}(X)\), not merely in
ordinary \(K\)-theory; applying \(\operatorname{For}\) afterwards forgets
the very structure the bridge is meant to preserve.  Throughout,
\(K^0(X)\) denotes the ordinary Grothendieck group of vector bundles on the
possibly noncompact \(X\), not compactly supported \(K\)-theory.

---

## 2. The auxiliary index object

For \(a\in\mathbb Z_3\), write

\[
 K_a=\ker D^+_{W,a,\rm APS},\qquad
 C_a=\operatorname{coker}D^+_{W,a,\rm APS}.
\]

The established relative theorem is

\[
 \dim K_a-\dim C_a=1.
\]

Thus, for some \(r_a\ge0\),

\[
 (\dim K_a,\dim C_a)=(1+r_a,r_a).
\]

Let

\[
 F=\sum_{a=0}^2n_a\chi_a\in R(\mathbb Z _3)
\]

be an external coefficient ledger.  Decorating the three independent
problems by their transported boundary characters gives

\[
 \mathfrak I_W(F)
 =
 \sum_{a=0}^2 n_a\bigl([K_a]-[C_a]\bigr)\chi_a
 =
 \sum_{a=0}^2n_a\chi_a
 \quad\text{in }R(\mathbb Z_3).
\]

This is an externally decorated sum of separate APS problems, not the
index of one equivariant bulk bundle on \(W\); no bulk
\(\mathbb Z _3\)-cover has been constructed.  It is also an index class,
not an assertion that \(K_a\) is a line.

---

## 3. Stable push--pull realization

Assume first the homogeneous branch

\[
 X\simeq\mathbb R\times M.
\]

Each boundary line extends canonically in time:

\[
 \ell_a^X=\operatorname{pr}_M^*\ell_a.
\]

It defines an associated-bundle homomorphism

\[
 \alpha_X:R(\mathbb Z_3)\longrightarrow K^0(X),
\qquad
 \alpha_X(\chi_a)=[\ell_a^X].
\]

Define

\[
 \boxed{
 \Phi_{\rm st}:R(\mathbb Z_3)\longrightarrow K^0_{\rm vert}(X),
 \qquad
 \Phi_{\rm st}(r)
 =
 [\mathcal V_{16}^X]\otimes\alpha_X(r).}
\]

Equivalently, if \(q:W\to{\rm pt}\) and \(p:X\to{\rm pt}\), the construction
is:

\[
 [D^+_{W,a}]
 \xrightarrow{\ q_!\ }
 \operatorname{Ind}_{\rm APS}D^+_{W,a}=1
 \xrightarrow{\ p^*\ }
 [\underline{\mathbb C}_X]
 \xrightarrow{\ -\otimes\mathcal V_{16}^X\otimes\ell_a^X\ }
 [\mathcal V_{16}^X\otimes\ell_a^X].
\]

Consequently,

\[
 \boxed{
 \Phi_{\rm st}\!\left(\mathfrak I_W(F)\right)
 =
 \sum_{a=0}^2n_a
 [\mathcal V_{16}^X\otimes\ell_a^X].}
\]

If no global \(X\to B\mathbb Z_3\) has been selected, define only the
bookkeeping map

\[
 \Phi_{\rm ext}(\chi_a)
 =
 [\mathcal V_{16}^X]\otimes\chi_a
 \quad\text{in}\quad
 K^0_{\rm vert}(X)\otimes R(\mathbb Z _3).
\]

This is not an actual character line bundle on \(X\), nor equivariant
\(K\)-theory unless an action has separately been specified.

### Conditional uniqueness

Fix \(\alpha_X\).  Suppose

\[
 \Psi:R(\mathbb Z_3)\longrightarrow K^0_{\rm vert}(X)
\]

is additive, is a homomorphism of \(R(\mathbb Z_3)\)-modules through
\(\alpha_X\), and is normalized by the explicit index-to-matter
correspondence:

\[
 \Psi(1)=[\mathcal V_{16}^X].
\]

Then, for every \(r\in R(\mathbb Z_3)\),

\[
 \Psi(r)
 =
 \alpha_X(r)\Psi(1)
 =
 [\mathcal V_{16}^X]\otimes\alpha_X(r).
\]

Hence

\[
 \boxed{\Psi=\Phi_{\rm st}.}
\]

The stable formula is therefore the unique additive, character-linear
candidate normalized by the index-to-matter axiom.  This conditional
uniqueness does not prove that the auxiliary index has a physical
realization.

There is also a sharp normalization no-go.  Before fixing \(\Psi(1)\),
every additive character-linear map is determined by the freely chosen
class

\[
 A=\Psi(1)\in K^0_{\rm vert}(X),
 \qquad
 \Psi_A(r)=\alpha_X(r)A.
\]

Even after requiring the complete irreducible atom type, all maps

\[
 \Psi_m(r)
 =
 m[\mathcal V_{16}^X]\otimes\alpha_X(r),
 \qquad m=0,1,2,\ldots,
\]

preserve additivity, character linearity and the full vertical module.
The existing axioms do not distinguish \(m=1\) from \(m=0\) or \(m=2\).
Thus the one-atom normalization is an irreducible correspondence input
unless further physical functoriality or a primitive-object theorem is
proved.

---

## 4. Positive-cone reconstruction

Finite-dimensional complex representations of
\(\operatorname{Spin}(10)\times\mathbb Z_3\) form a semisimple category.
Their Grothendieck group has a positive cone in which irreducible
multiplicities are unique.

For one selected sector,

\[
 \Phi_{\rm st}\bigl(\operatorname{Ind}D^+_{W,a}\,\chi_a\bigr)
 =
 [\mathcal V_{16}^X\otimes\ell_a^X]
\]

already lies in that positive cone.  Its **internal representation fibre**
therefore has a unique honest positive representative up to equivariant
isomorphism:

\[
 \mathcal V_{16}^X\otimes\ell_a^X.
\]

With the associated-bundle functor \(\alpha_X\) and
\(\mathcal V_{16}^X\) fixed, this is the displayed physical associated
bundle.  This is not a claim that an arbitrary positive class in \(K^0(X)\)
has a unique vector-bundle representative.  The conclusion is independent
of \(r_a=\dim C_a\).  At the graded level the unreduced representative is

\[
 \left(
 \mathcal V_{16}^X\otimes K_a\otimes\ell_a^X,\,
 \mathcal V_{16}^X\otimes C_a\otimes\ell_a^X
 \right),
\]

whose stable difference is one copy of
\(\mathcal V_{16}^X\otimes\ell_a^X\).

Thus:

\[
 \boxed{
 \text{cokernel vanishing is unnecessary for the net stable chiral
carrier}.}
\]

It remains necessary if the paper claims that the unperturbed APS kernel
itself is exactly one-dimensional.

Physically, passing from the graded representative to its positive stable
representative means that all \(r_a\) index-zero, vectorlike pairs are
regarded as massive or stably removable.  An actual low-energy decoupling
theorem therefore requires either:

1. \(C_a=0\); or
2. an equivariant maximal-rank mass map
   \[
   m_a:C_a\longrightarrow K_a
   \]
   that gaps \(r_a\) pairs and leaves the one-dimensional quotient
   \(K_a/m_a(C_a)\).

The second option is weaker than cokernel vanishing but is additional
dynamics.

---

## 5. No natural kernel-line theorem

There is no natural rule assigning a line

\[
 L(D)\subset\ker D
\]

to every index-one Fredholm operator.

Consider the finite-dimensional Fredholm model

\[
 D_r:\mathbb C^{r+1}\longrightarrow\mathbb C^r,
\qquad
 D_r=0.
\]

It has

\[
 \operatorname{ind}D_r=(r+1)-r=1.
\]

Every element of

\[
 U(r+1)\times U(r)
\]

is an automorphism of this Fredholm object.  For \(r>0\), the standard
\(U(r+1)\)-representation on \(\ker D_r=\mathbb C^{r+1}\) has no invariant
line.  Naturality would require \(L(D_r)\) to be invariant under all these
automorphisms, which is impossible.

Therefore:

\[
 \boxed{
 \text{the index cannot functorially select an actual kernel line}.}
\]

The determinant line

\[
 \det D
 =
 \Lambda^{\rm top}\ker D
 \otimes
 \bigl(\Lambda^{\rm top}\operatorname{coker}D\bigr)^*
\]

does not evade this result.  It is canonically one-dimensional, but it is an
anomaly/measure line, not a species space.  In particular,

\[
 \det(D\oplus D')
 \cong
 \det D\otimes\det D',
\]

whereas physical species combine by direct sum.  A nonzero vector in
\(\det D\) also requires a trivialization or a mass pairing; it is not a
canonical fermion wavefunction.

---

## 6. Common-boundary symbol map

There is a second, independent bridge at operator-symbol level.  The
relative Dirac class satisfies

\[
 [D_{W,a}]\in K_0(W,M),
\qquad
 \partial[D_{W,a}]
 =
 \pm[B_a]\in K_1(M),
\]

where \(B_a\) is the tangential Dirac operator twisted by \(\ell_a\).

On the homogeneous physical branch, Bott/time suspension gives

\[
 [D_{\mathbb R}]
 \widehat\otimes
 [B_a]
 \in
 KK\!\left(C_0(\mathbb R\times M),\mathbb C\right).
\]

After tensoring with \(\mathcal V_{16}^X\), this is the Euclideanized
principal-symbol class of the physical kinetic operator on
\(\mathbb R\times M\).

This statement requires:

1. the global identification \(X\simeq\mathbb R\times M\), or a specified
   collar/diffeomorphism replacing it;
2. compatible spin and flat-line data;
3. the manuscript's Wick/Feynman-to-APS continuation;
4. product or homotopy-product control of the physical principal symbol.

It does not imply equality of the full operators or their zero-order terms.

Most importantly, the boundary map cannot transport the APS integer.
Replacing \(W\) by \(W\#K3\) leaves \(M\) and \([B_a]\) unchanged but changes
the filling index by the closed K3 Dirac index.  Therefore:

\[
 \boxed{
 \text{boundary-local symbol data do not determine the filling
multiplicity}.}
\]

The multiplicity and symbol bridges must remain separate.

---

## 7. Order-of-operations theorem

There are two inequivalent, differently typed constructions.  On the
homogeneous branch the first is

\[
 \text{(A)}\qquad
 A_a
 =
 \operatorname{Ind}_{\rm APS}(D^+_{W,a})\,
 [\mathcal V_{16}^X\otimes\ell_a^X]
 \in K^0_{\rm vert}(X),
\]

whereas the second is the integer

\[
 \text{(B)}\qquad
 b_a
 =
 \operatorname{Ind}_{\rm APS}
 \bigl(D^+_{W,a}\otimes E_{16}^W\bigr)
 \in\mathbb Z.
\]

If a common codomain is wanted, one may forget the vertical action in
\(A_a\) and compare it with
\(p^*(b_a)=b_a[\underline{\mathbb C}_X]\in K^0(X)\).  Their ordinary
virtual ranks are then \(16\) and \(b_a\), respectively.  This comparison
does not manufacture a \(V_{16}\)-module structure on \(p^*(b_a)\).

Construction (A) pushes the scalar auxiliary problem to a point and then
attaches the physical Clifford atom on \(X\), using the explicit
index-to-matter normalization.  It gives one conditional stable
\(V_{16}\) per selected sector.

Construction (B) first couples the auxiliary operator to the nontrivial
cocharacter bundle

\[
 \operatorname{ch}(E_{16}^W)=16+88x^2.
\]

It is not a projection-formula rewrite of (A), because \(E_{16}^W\) is not
the pullback of a representation from a point.  On the selected root lift it
gives

\[
 (-50,-42,-36)
\]

for the three relative APS indices.

The selected homogeneous Wilson background on
\(X\simeq\mathbb R\times M\) supplies flat spatial torsion lines.  In fact
\(H^2(M;\mathbb Z)\cong\mathbb Z_3\), while
\(H^4(\mathbb R\times M;\mathbb Z)=0\), so that static background has no
ordinary degree-four number analogous to \(88Q_W(x,x)\).  This does not
exclude compactly supported time-dependent gauge charge on physical
spacetime.  The decisive point is that no map identifies the selected
physical flat line with the relative class \(x\) on \(W\).  The two bundles
can agree on boundary holonomy without being one bundle on one base.

Hence:

\[
 \boxed{
 \text{(A) is the stable two-geometry realization; (B) is a different
twisted-filling theory}.}
\]

---

## 8. Theorem

### Theorem (conditional stable carrier and kernel-level obstruction)

Assume:

1. the three relative APS sector indices are
   \(\operatorname{ind}D^+_{W,a}=1\);
2. the \(14\)-dimensional Clifford decomposition supplies the complete
   physical vertical bundle \(\mathcal V_{16}^X\);
3. the index-to-matter correspondence sends one auxiliary index unit to
   one complete physical \(\mathcal V_{16}^X\) atom;
4. either \(X\simeq\mathbb R\times M\), so that
   \(\ell_a^X=\operatorname{pr}_M^*\ell_a\), or the characters are retained
   as external labels.

Then, on the homogeneous branch, the unique additive, character-linear
stable candidate normalized by assumption 3 is

\[
 \Phi_{\rm st}(\chi_a)
 =
 [\mathcal V_{16}^X\otimes\ell_a^X].
\]

In the external-label branch the conclusion is instead

\[
 \Phi_{\rm ext}(\chi_a)
 =
 [\mathcal V_{16}^X]\otimes\chi_a
 \in K^0_{\rm vert}(X)\otimes R(\mathbb Z _3),
\]

which is bookkeeping rather than an actual line bundle on \(X\).  Either
formula gives one conditional stable chiral \(V_{16}\) class per selected
sector and does not require
\(\operatorname{coker}D^+_{W,a}=0\).

No natural construction from the index data alone selects a line in the
actual APS kernel or intertwines the full auxiliary and physical Dirac
operators.  Exact one-mode realization still requires cokernel vanishing or
an equivariant maximal-rank mass pairing, while full operator realization
requires the homogeneous boundary/time-suspension hypotheses above.
The APS and Clifford theorems alone also do not prove assumption 3.

\(\square\)

---

## 9. Source anchors

- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 843--865 and
  897--960: physical foliation, GUT-scale link and the global-topology
  alternatives.
- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 3375--3410:
  the selected static flat-Wilson ansatz.  The topological distinction used
  here is \(H^2(M;\mathbb Z)\cong\mathbb Z_3\) torsion and
  \(H^4(\mathbb R\times M;\mathbb Z)=0\), not the manuscript's nearby
  \(H^2=0\) statement.
- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 22578--22661:
  vertical Clifford decomposition, complete \(V_{16}\) atom and physical
  horizontal kinetic term.
- `interface_work/family_boundary_bulk_map.md`, Sections 3 and 6--8:
  actual Poisson map, virtual index functor, no bulk cover and the
  auxiliary/physical distinction.
- `interface_work/proof_round2/wilson_cokernel_vanishing.md`, Sections 3 and
  6: the dimension pair \((1+r_a,r_a)\) and exact cokernel criteria.
- `interface_work/proof_round3/family_selection_endpoint.md`, Section 2:
  distinction between the physical Clifford symbol and the auxiliary
  operator.
