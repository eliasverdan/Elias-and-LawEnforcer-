# Physical Haar-state pushforward correspondence gate (v94)

## Executive verdict

There is a canonical positive finite-cover state and pushforward associated
with the already committed threefold boundary cover

\[
 p:\widetilde\Sigma=S^3/Q_8\longrightarrow
 \Sigma=S^3/T^*,
 \qquad \operatorname{Deck}(p)=G\cong\mathbb Z_3.
\]

It is stronger than the previously used statement that the regular local
system is merely available.  Let

\[
 A=C(\Sigma),\qquad \widetilde A=C(\widetilde\Sigma).
\]

The unique normalized, positive, deck-invariant conditional expectation is

\[
 \boxed{
 E_p(f)(x)=\frac13\sum_{y\in p^{-1}(x)}f(y).}
\]

Completing \(\widetilde A\) with the local inner product

\[
 \langle f_1,f_2\rangle_A=E_p(f_1^*f_2)
\]

gives a canonical rank-three Hilbert \(A\)-module \(\mathcal E_p\).  Its
fibre is the Haar--GNS space \(L^2(G,h)\), its deck representation is the
regular representation, and its finite-index expectation has index three.
In the character basis it contains exactly

\[
 \chi_0\oplus\chi_1\oplus\chi_2.
\]

If \(V_{16}\to\Sigma\) is the already derived Pati--Salam Cartan-spinor
bundle, the finite-cover projection formula supplies the unitary bundle
isomorphism

\[
 \boxed{
 p_*(p^*V_{16})
 \cong V_{16}\otimes p_*\mathbf1.}
\]

Consequently the physical boundary correspondence

\[
 \mathcal E_{16,p}
 =\Gamma(V_{16})\widehat\otimes_A\mathcal E_p
\]

has fibre

\[
 V_{16}\otimes(\chi_0\oplus\chi_1\oplus\chi_2).
\]

This is the first construction in the current programme that supplies, in
one operation, all of the following:

1. a positive normalized state on the finite cover;
2. the regular rank-three coefficient carrier;
3. a canonical tensoring of that carrier with the existing
   Pati--Salam \(\mathbf{16}\);
4. a local inner product and normalized fibre trace;
5. zero additional continuous gauge cost when the correspondence remains an
   external boundary coefficient and is not placed in the locally fluctuated
   observable algebra.

The precise qualification is essential.  Bare \(Y^{14}\) geometry supplies
the cover and therefore this canonical correspondence, but it still does not
prove that the physical fermion functor must be this pushforward rather than
an evaluation in one character sector.  The needed physical input can now be
compressed to one sharply stated principle:

> **Finite-cover physical pushforward principle \(P_{\rm cov}\).**  Boundary
> matter is induced along the canonical finite cover using its normalized
> deck-invariant conditional expectation.

Under \(P_{\rm cov}\), the regular coefficient choice and the boundary
version of the index-to-matter tensoring are derived by the Haar--GNS
construction and the projection formula.  Thus \(P_{\rm cov}\) replaces the
separate \(A_{\rm reg}\) and boundary \(G_{\rm ind}\) choices.

It does **not** close the full bulk APS theorem.  The no-interior-cover theorem
proves that the cover does not extend over the index-carrying complement, so there is no single
untwisted bulk Dirac operator whose pushforward is the three twisted APS
operators.  The integer APS indices still do not prove cokernel vanishing or
identify actual kernels.

It also does **not** derive flavour.  Exact deck-equivariant endomorphisms of
the regular carrier are circulant,

\[
 Y=a1+bU+cU^2,
\]

and hence commute.  The Haar state canonically normalizes an existing
Yukawa vertex but cannot create species-dependent vertices.  Likewise it
leaves the Gate-332 affine-\(E_6\) tensor-map rank equal to one.  Arbitrary
noncommuting flavour matrices require deck-breaking/locking spurions or a
mediator correspondence carrying both physical and ALE/quiver labels.

The exact audit is
`scripts/333_physical_haar_pushforward_correspondence.py`.

## 1. The local state is a conditional expectation, not a global trace

The selected physical branch is a local relative-vacuum Lorentzian EFT.  It
would therefore be inappropriate to repair its noncompact global trace by
postulating another absolute trace.  The finite cover has a different and
fully local construction.

For \(f\in\widetilde A\), define

\[
 E_p(f)=\frac1{|G|}\sum_{g\in G}g\cdot f.
\]

It obeys

\[
 E_p(1)=1,
 \qquad E_p(f^*f)\ge0,
 \qquad E_p(afb)=aE_p(f)b,
 \qquad E_p(g\cdot f)=E_p(f)
\]

for \(a,b\in A=\widetilde A^G\).  It is faithful because a nonnegative
function with zero average on every finite fibre vanishes.

### Theorem 1.1 (unique local deck state)

Among unital positive \(A\)-bimodule maps
\(E:\widetilde A\to A\) invariant under the deck action, \(E_p\) is unique.

#### Proof

Work fibrewise.  A state on the three-point fibre is determined by weights
\((w_0,w_1,w_2)\), with \(w_a\ge0\) and \(\sum_aw_a=1\).  The deck action is
transitive, so invariance gives

\[
 w_0=w_1=w_2=\frac13.
\]

Local trivializations of the cover give this result on every patch, and
deck equivariance makes the local expectations agree on overlaps.  Hence
the global expectation is uniquely \(E_p\). \(\square\)

This theorem improves the earlier character-weight statement.  Reality
alone gives only

\[
 (w_0,w_1,w_2)=\left(t,\frac{1-t}{2},\frac{1-t}{2}\right),
 \qquad 0\le t\le1.
\]

The equal weights follow from the transitive deck action on the **cover
fibre**, which is an actual pointed geometric symmetry, rather than from
declaring character translation to be an automorphism of the pointed fusion
category.

The construction is finite and local.  It does not address, and is not
obstructed by, the noncompact \((7,7)\) absolute-trace problem.

## 2. Haar--GNS regularity

At one fibre, identify \(C(G)\) with functions on \(\mathbb Z_3\).  The
expectation is the Haar state

\[
 h(f)=\frac13\sum_{g\in G}f(g).
\]

Its GNS inner product is

\[
 \langle f_1,f_2\rangle_h=h(f_1^*f_2).
\]

Left deck translation is unitary on \(L^2(G,h)\).  If \(U\) denotes the
generator, its character is

\[
 \operatorname{Tr}(U^k)=
 \begin{cases}
 3,&k=0,\\
 0,&k=1,2.
 \end{cases}
\]

This is the regular character.  Fourier transformation gives

\[
 L^2(G,h)\cong\chi_0\oplus\chi_1\oplus\chi_2
\]

with each character appearing exactly once.

Equivalently, for the finite group Hopf algebra with generator \(u^3=1\),

\[
 \Delta(u)=u\otimes u,
 \qquad h(u^k)=\delta_{k0}.
\]

Writing

\[
 e_a=\frac13\sum_{k=0}^2\omega^{-ak}u^k,
 \qquad \omega=e^{2\pi i/3},
\]

one obtains \(h(e_a)=1/3\).  Thus the cover-state and Hopf-Haar descriptions
are the same finite object in the two Fourier pictures.

The antiunitary real structure

\[
 J_K\chi_a=\chi_{-a}
\]

is isometric for this state and obeys \(J_K^2=1\).

## 3. Finite-index Hilbert-module pushforward

The completion of \(\widetilde A\) in the \(A\)-valued inner product is a
finite projective Hilbert \(A\)-module \(\mathcal E_p\).  Locally choose the
three sheet idempotents \(\delta_g\).  Then

\[
 q_g=\sqrt3\,\delta_g
\]

is a quasi-basis:

\[
 \sum_{g\in G}q_gE_p(q_g^*f)=f.
\]

Its finite index is

\[
 \operatorname{Ind}(E_p)
 =\sum_gq_gq_g^*=3\,1.
\]

This integer is the cover degree.  It is not inferred from a numerical APS
index and does not rely on choosing three disconnected determinant lines.

The module is naturally isomorphic to the section module of the direct-image
bundle:

\[
 \mathcal E_p\cong\Gamma(p_*\mathbf1).
\]

The normalized endomorphism trace is therefore

\[
 \operatorname{tr}_p(T)=\frac13\operatorname{Tr}_{p^{-1}(x)}T(x).
\]

It fixes the relative normalization of generation-space traces.  It does not
fix a Yukawa matrix or an overall Wilson coefficient.

## 4. Projection formula and the Pati--Salam atom

Let \(V_{16}\to\Sigma\) carry the intrinsic chiral Pati--Salam action

\[
 V_{16}\cong(4,2,1)\oplus(\bar4,1,2).
\]

For a section \(v\) of \(V_{16}\) and \(f\in\widetilde A\), define

\[
 \Phi(v\otimes f)(y)=f(y)v(p(y)).
\]

This gives the projection-formula isomorphism

\[
 \Phi:
 \Gamma(V_{16})\otimes_A\mathcal E_p
 \stackrel{\cong}{\longrightarrow}
 \Gamma\!\left(p_*(p^*V_{16})\right).
\]

It intertwines the Pati--Salam action, the deck action, reality and chirality.
With the normalized fibre metric it is unitary.  Hence

\[
 \operatorname{rank}_{\mathbb C}\mathcal E_{16,p}=3\cdot16=48
\]

on the chiral matter carrier.

This avoids the impossible map

\[
 \mathbf1\longrightarrow V_{16}.
\]

No scalar index line is being claimed to transform itself into a
\(\mathbf{16}\).  The already derived \(V_{16}\) bundle is pulled back and
then pushed forward.  In this sense the projection formula supplies the
correct boundary version of \(G_{\rm ind}\).

### Theorem 4.1 (conditional physical-generation pushforward)

Assume \(P_{\rm cov}\): physical boundary matter is the normalized
finite-cover pushforward of the pullback of the intrinsic Pati--Salam matter
bundle.  Then:

1. the generation metric is positive and canonically normalized;
2. the deck action is faithful and regular;
3. the character multiplicities are exactly \((1,1,1)\);
4. the physical boundary module contains exactly three chiral
   \(V_{16}\) atoms;
5. no additional continuous gauge field or scalar inner fluctuation appears
   if \(\mathcal E_p\) remains an external coefficient correspondence;
6. KO reality, grading and ordinary Pati--Salam first order are inherited
   from the one-family module.

The conclusion is canonical within the finite-cover pushforward functor.
The premise that this functor defines physical matter is not forced by an APS
index or by the quotient algebra alone. \(\square\)

## 5. Exact remaining bulk obstruction

The construction above is an actual boundary bundle and Hilbert-module
correspondence.  It is not yet an unbounded bulk APS product.

The existing cover does not extend over the index-carrying complement.  Thus
the programme has not constructed

\[
 \widetilde D_{\rm bulk}
 \quad\text{with}\quad
 p_*\widetilde D_{\rm bulk}
 \simeq D_{\chi_0}\oplus D_{\chi_1}\oplus D_{\chi_2}.
\]

One may form the external direct sum of the three already supplied twisted
operators and tensor it with \(V_{16}\), but declaring that direct sum to be
the physical kinetic operator is precisely the operator-level part of
\(P_{\rm cov}\).  Moreover

\[
 \operatorname{Ind}D_{\chi_a}=1
\]

is a virtual statement.  Actual three chiral zero-mode spaces require the
appropriate cokernel-vanishing or spectral-section theorem.

The correct status is therefore:

\[
 \boxed{
 \begin{gathered}
 \text{canonical positive boundary pushforward: derived},\\
 \text{three boundary }V_{16}\text{ carriers: conditional on }P_{\rm cov},\\
 \text{single bulk pushed-forward APS operator: not derived}.
 \end{gathered}}
\]

## 6. Gauge cost and the state--mixing trilemma

There are three inequivalent uses of the finite algebraic structure.

### 6.1 External correspondence

Use \(\mathcal E_p\) only as the coefficient Hilbert module and let the local
observable algebra act as

\[
 \pi(a)=\pi_{16}(a)\otimes1_{\mathcal E_p}.
\]

Then the local gauge algebra, BV ghost complex and scalar one-form calculus
are exactly those of one family.  This is the zero-gauge-cost branch selected
by \(P_{\rm cov}\).

### 6.2 Local central sector algebra

If the character algebra \(\mathbb C^3\) is placed in the locally fluctuated
observable algebra, its central idempotents become exact superselection
labels.  The earlier Gate-303 calculation then applies: the untwisted real
branch adds a relative \(U(1)_X\), and ordinary first order removes
off-diagonal neutral Yukawas.

### 6.3 Transformation-groupoid algebra

On one free orbit,

\[
 C(G)\rtimes G\cong M_3(\mathbb C).
\]

This algebra contains all inter-sheet matrix units, but it is Morita
equivalent to the quotient and has only scalar centre.  If made local it
introduces a continuous family matrix gauge sector.  If kept external it is
a useful description of all coefficient endomorphisms, but selecting its
noncentral operators as physical Yukawa vertices is new Wilson data.

Therefore no algebraic reinterpretation simultaneously makes generation
rank, arbitrary flavour vertices and zero gauge cost automatic.

## 7. Exact-deck flavour no-go

Let \(U\) be the cyclic shift on the three-dimensional regular carrier.  An
endomorphism is exactly deck equivariant iff

\[
 [Y,U]=0.
\]

The commutant is

\[
 \operatorname{End}_G(L^2(G,h))
 =\operatorname{span}_{\mathbb C}\{1,U,U^2\}
 \cong\mathbb C[\mathbb Z_3].
\]

Because \(G\) is abelian, this algebra is commutative.  Thus for any two
exactly deck-equivariant species matrices \(Y_X,Y_Z\),

\[
 [Y_XY_X^\dagger,Y_ZY_Z^\dagger]=0.
\]

They are simultaneously diagonal in the character Fourier basis and cannot
produce physical CKM or PMNS mixing.

### Theorem 7.1 (Haar-pushforward flavour obstruction)

The canonical Haar-state pushforward forces the regular carrier and its
metric, but exact preservation of its deck action forces all species
endomorphisms into one commuting circulant algebra.  Noncommuting flavour
requires at least one of:

1. a deck-breaking boundary state or condensate;
2. species-dependent charged intertwiners;
3. a nontrivial mediator correspondence that locks deck/ALE labels to
   Pati--Salam species labels.

A Haar state alone supplies none of these. \(\square\)

This theorem explains why equal-weight orbit sums and common affine-\(E_6\)
kernels repeatedly produced degeneracies.  The state problem and the flavour
vertex problem are related but not identical: the former fixes an inner
product; the latter requires multilinear intertwiners.

## 8. BV and relative-EFT compatibility

On the external branch the finite correspondence is a positive spectator
factor.  The BV differential acts as

\[
 Q_{\rm BV}=Q_{\rm PS}\otimes1,
\]

so nilpotence and the classical master equation are unchanged.  The finite
Haar metric introduces no negative-norm mode, no new local ghost and no
global noncompact trace.  Fermion determinants and thresholds must still be
matched in the selected relative-EFT scheme.

The normalized fibre trace can remove a convention ambiguity such as whether
a generation trace is \(\operatorname{Tr}\) or \(\operatorname{Tr}/3\).  It
cannot fix finite counterterms, heavy/light Hessians or overall vertex
couplings.  Consequently this gate does not close predictive Gate 6.

## 9. Affine-\(E_6\) tensor-rank test

The conditional expectation acts only on the deck coefficient.  The
Gate-332 quiver normal space is still a Pati--Salam singlet and the physical
scalar bilinears are still quiver singlets.  Applying the product state gives
the same selector-free tensor in each species channel:

\[
 T_R=\lambda_R1_{318}.
\]

The two tensors remain proportional, and

\[
 C_R=159\lambda_R
\]

remains a matched coefficient rather than a prediction.  A state conditioned
on the species label would amount to a positive map

\[
 \mathbb C^{\{S,6\}}\longrightarrow
 \operatorname{End}(N_{318})^{G_Q\times SO(3)_{\rm HK}},
\]

whose two images are new Wilson tensors unless a cross-symmetry mediator
selects them.  The Haar state does not raise the canonical tensor-map rank.

## 10. Dependency and decision table

| Conclusion | Bare cover | Haar expectation | \(P_{\rm cov}\) | Bulk extension / spectral section | New mediator or spurion |
|---|:---:|:---:|:---:|:---:|:---:|
| Unique positive deck-invariant fibre state | yes | derived from it | no | no | no |
| Regular rank-three Hilbert module | no | yes | no | no | no |
| Three boundary \(V_{16}\) carriers | no | available | yes | no | no |
| One pushed-forward bulk APS operator | no | no | no | yes | no |
| Zero extra continuous gauge cost | no | no | yes, if external | no | no |
| Canonical generation trace normalization | no | yes | yes | no | no |
| Noncommuting species Yukawas | no | no | no | no | yes |
| Two nonproportional affine-\(E_6\) tensors | no | no | no | no | yes |

## 11. Strongest honest theorem

### Theorem 11.1 (physical finite-cover pushforward theorem)

For the canonical free threefold boundary cover in the \(Y^{14}\) programme:

1. the cover uniquely determines a faithful positive normalized
   deck-invariant conditional expectation;
2. its Hilbert-module/GNS correspondence has finite index three and regular
   deck representation;
3. the projection formula canonically couples that correspondence to the
   already derived Pati--Salam \(V_{16}\) bundle;
4. if physical boundary matter is defined by this finite-cover pushforward,
   the boundary matter module is exactly
   \(V_{16}\otimes(\chi_0\oplus\chi_1\oplus\chi_2)\), with positive metric,
   correct reality and zero additional local gauge cost;
5. the current data do not force the physical-pushforward premise, do not
   extend it to one bulk APS operator, and do not derive noncommuting or
   species-dependent vertices;
6. exact deck covariance confines generation endomorphisms to a commuting
   circulant algebra, while the canonical product state leaves the
   affine-\(E_6\) tensor-map rank one.

Thus the physical-state programme makes real progress: the two arbitrary
maps \(A_{\rm reg}\) and boundary \(G_{\rm ind}\) can be replaced by one
geometrically canonical finite-cover pushforward principle.  The remaining
irreducible problem is no longer generation multiplicity.  It is the
construction of a boundary-to-bulk, species-sensitive mediator
correspondence that supplies physical vertices without introducing an
unwanted family gauge sector. \(\square\)

## 12. Recommended next gate

Keep \(\mathcal E_p\) as the positive external generation correspondence and
classify the smallest boundary mediator \(\mathcal M\) satisfying

\[
 \mathcal M\ne0,
 \qquad
 \mathcal M\ \text{carries a Pati--Salam matter/bilinear label and an
 ALE/quiver or deck label},
\]

with:

1. ordinary Lorentzian reality and BV closure;
2. no new massless continuous family gauge boson;
3. a nonzero boundary source for the ALE propagator;
4. at least two nonproportional species vertex maps;
5. a controlled relative-EFT matching limit.

If no such mediator exists within the current parent carrier inventory, the
programme will have a definitive ontology theorem: generation number can be
selected by the canonical finite-cover state, but flavour dynamics requires
one genuinely new boundary field sector.

## Primary mathematical reference

The uniqueness and regularity of Haar states for compact quantum groups is
the general theorem behind the finite calculation; see S. L. Woronowicz,
“Compact matrix pseudogroups,” *Communications in Mathematical Physics* 111
(1987), 613--665.  Every claim used here for \(\mathbb Z_3\) is also proved
directly by the three-point calculation above.

---

## Postscript (2026-08-04, gate 438: the local physical-index principle)

Gate 438 records the LOCAL alternative to the pushforward correspondence: the local ADE physical-index principle P_ADE^mat (the physical fermion functor = real graded analytic index of the canonical E6 completed-wall family, evaluated on the full normalized regular object, externally tensored with the Cartan-spin V16 atom).  Two irreducible structural clauses (regular-object selection; physical-index identification); with normalized Haar/isometric matching, ZERO new continuous kinematic inputs (without it, one metric ratio g0/g1 survives).  The normalized positive deck-invariant conditional expectation E_p(f) = (1/3) sum_{p(y)=x} f(y) is unique and fixes equal norms on K_0, K_1, K_2 -- the same Haar structure this gate derived on the global branch, now available branch-independently.
