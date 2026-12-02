# Relative boundary-to-finite correspondence gate

## Executive result

The relative \(KK\)-theory reformulation does not manufacture a physical
matter correspondence from the APS index family, but it yields a sharper
minimal-input theorem than the separate \(A_{\rm reg}/G_{\rm ind}\)
formulation.

Let

\[
 A=C^*(\mathbb Z_3)=\mathbb Ce_0\oplus\mathbb Ce_1\oplus\mathbb Ce_2
\]

and let \(B_F\) denote the finite Pati--Salam bimodule algebra, for example
the represented form of
\(\mathcal A_{\rm PS}\otimes\mathcal A_{\rm PS}^{\rm op}\).  A finite
boundary-to-matter correspondence is a class

\[
 \Xi\in KK_0(A\otimes B_F,\mathbb C).
\]

Because \(A\) is the direct sum of three central ideals, every such class
decomposes uniquely as

\[
 \Xi=(x_0,x_1,x_2),
 \qquad x_a\in KK_0(B_F,\mathbb C).
\]

The APS family class

\[
 \iota_{\rm APS}=[e_0]+[e_1]+[e_2]\in K_0(A)
\]

has Kasparov product

\[
 \iota_{\rm APS}\widehat\otimes_A\Xi=x_0+x_1+x_2.
\]

This product computes the output of a supplied correspondence; it does not
select \(\Xi\).  Pointed reality gives only

\[
 x_0=Jx_0,\qquad x_2=Jx_1.
\]

In particular, if \(v=[V_{16}]\) is the real Pati--Salam matter atom, both

\[
 (3v,0,0)
 \quad\hbox{and}\quad
 (v,v,v)
\]

are honest pointed-real correspondences with total product \(3v\).  Thus a
total index of three alone still does not identify the regular character
module.

There is nevertheless a positive compression theorem:

> **Total-index faithfulness theorem.** Assume that the physical
> correspondence contains only copies of the intrinsic \(V_{16}\) atom, is
> pointed-real, has total matter product \(3[V_{16}]\), and the physical
> \(\mathbb Z_3\) action is faithful.  Then
>
> \[
> \Xi=(v,v,v),
> \]
>
> so the generation coefficient is the regular representation.

Indeed, writing \(\Xi=(av,bv,bv)\), total-index saturation gives
\(a+2b=3\), while faithfulness gives \(b\ge1\).  Hence \(a=b=1\).

Consequently \(A_{\rm reg}\) can be replaced by the weaker combination

\[
 \boxed{\text{atom purity + pointed reality + faithful deck action}}
\]

once a total index-to-matter rule is known.  The irreducible remaining bridge
is therefore a weakened \(G_{\rm ind}^{\rm tot}\): construct a physical
relative product whose total class is \(3[V_{16}]\).  Bare finite \(KK\)-theory
classifies that bridge but does not provide it.

The exact audit is
`scripts/318_relative_kk_generation_correspondence.py`.

## 1. Why the algebra is \(A\otimes B_F\), not merely \(A\to\mathcal A_{\rm PS}\)

The chiral Pati--Salam atom is a finite bimodule: the algebra and its opposite
act on different particle indices.  It is therefore most accurately encoded
as a finite even K-homology class for \(B_F\), rather than as a projective
right module over only one copy of \(\mathcal A_{\rm PS}\).  The generation
algebra \(A\) commutes with this action when it is an external coefficient.

The relevant finite Hilbert space has the decomposition

\[
 \mathcal E=\bigoplus_{a=0}^2 e_a\mathcal E.
\]

Each summand is independently a \(B_F\)-module.  Passing to \(KK\)-classes
gives the triple \((x_0,x_1,x_2)\).  No analytic subtlety or choice of
unbounded representative can correlate these three central summands: the
independence is already present in the semisimple algebra.

## 2. Classification theorem

### Theorem 2.1

For every separable \(C^*\)-algebra \(B\), additivity in the first variable
gives

\[
 KK_0((\mathbb C^3\otimes B),\mathbb C)
 \cong KK_0(B,\mathbb C)^3.
\]

Under this isomorphism:

1. evaluation by \([e_a]\in K_0(A)\) returns \(x_a\);
2. the APS sum class returns \(x_0+x_1+x_2\);
3. inversion exchanges \(x_1,x_2\) and fixes \(x_0\);
4. tensor translation cyclically permutes all three entries but is not a
   pointed automorphism;
5. the map

   \[
    \Sigma:(x_0,x_1,x_2)\longmapsto x_0+x_1+x_2
   \]

   is not injective.

#### Proof

The central projections \(e_a\otimes1\) split every cycle into three
orthogonal cycles, and conversely the direct sum of three \(B\)-cycles is an
\(A\otimes B\)-cycle.  Kasparov product with \([e_a]\) selects the
corresponding central summand.  Additivity gives the sum formula.  The kernel
of \(\Sigma\) contains, for example, \((y,-y,0)\), so the product cannot
recover the correspondence.  The permutation statements follow from the
character action. \(\square\)

### Corollary 2.2: equality of total products is insufficient

Even in the positive semigroup of honest finite \(V_{16}\)-modules, the
equation

\[
 x_0+x_1+x_2=3v
\]

has ten multiplicity solutions before reality and two after pointed reality:

\[
 (3v,0,0),\qquad(v,v,v).
\]

The first is three inert neutral copies; the second is the regular module.
They have the same total K-homology product and cannot be distinguished after
forgetting the \(A\)-action.

## 3. Positive total-index faithfulness theorem

### Theorem 3.1

Assume:

1. **atom purity:** \(x_a=n_av\), \(n_a\in\mathbb N_0\), with no other
   finite bimodule class;
2. **pointed reality:** \(n_1=n_2\);
3. **total-index saturation:**

   \[
   \iota_{\rm APS}\widehat\otimes_A\Xi=3v;
   \]
4. **faithful physical deck action:** at least one nontrivial character acts
   nontrivially.

Then

\[
 (n_0,n_1,n_2)=(1,1,1).
\]

#### Proof

Reality gives \((n_0,n_1,n_2)=(a,b,b)\).  Atom purity and total saturation
give \(a+2b=3\).  Faithfulness is \(b\ge1\).  Nonnegativity then implies
\(b=1\) and \(a=1\). \(\square\)

### Scope

This theorem is genuinely weaker than per-\(16\) faithful
\(C^*(\mathbb Z_3)\)-module structure or full character-twist invariance.
It does not assume that all three central idempotents act.  The neutral sector
is forced arithmetically from:

- the total index three;
- the conjugate charged pair;
- faithfulness.

But total-index saturation is already a physical index-to-matter statement.
The theorem therefore compresses \(A_{\rm reg}\) into a weaker deck-detection
axiom; it does not derive \(G_{\rm ind}^{\rm tot}\).

## 4. Why the product does not construct \(G_{\rm ind}^{\rm tot}\)

The Kasparov product is bilinear composition.  To form

\[
 \iota_{\rm APS}\widehat\otimes_A\Xi
\]

one must already possess \(\Xi\).  The APS family provides the left input, but
not:

- the \(B_F\)-action on the APS kernel/cokernel spaces;
- an unbounded product operator coupling the ALE cycle to \(V_{16}\);
- a proof that the virtual product is represented by physical chiral kernels;
- a rule excluding other finite bimodule atoms;
- a physical reason that the deck action is faithfully detected.

The canonical candidate

\[
 \Xi_{\rm reg}=v\oplus v\oplus v
\]

is perfectly well-defined.  Writing it down is exactly the desired external
regular coefficient plus product coupling.  \(KK\)-theory proves its
functorial stability and product, not its selection from the metric bundle.

## 5. Gauge cost and spectral-triple compatibility

The left \(A\)-action is gauge-safe only if \(A\) remains a coefficient algebra
and is not included in the fluctuated local observable algebra.  Then

\[
 \pi_{\rm obs}(a)=\pi_F(a)\otimes1_{\rm gen}
\]

and the Standard Model/Pati--Salam gauge algebra and one-form calculus are
unchanged.  Arbitrary generation matrices remain available.

Promoting \(A=\mathbb C^3\) to the local algebra reproduces the Gate 303
dichotomy: the untwisted real action gives a relative \(U(1)_X\), while the
real-central twisted action removes that gauge field but ordinary first order
still diagonalizes neutral Yukawas.  The relative \(KK\)-formulation does not
erase this gauge-cost distinction.

## 6. Decision and next dependency

Gate 318 closes as follows:

\[
 \boxed{
 \begin{gathered}
 \text{finite relative correspondence lattice: completely classified},\\
 \text{Kasparov product: additive but non-selecting},\\
 A_{\rm reg}\text{ compressed to total index + reality + deck faithfulness},\\
 G_{\rm ind}^{\rm tot}\text{ remains the irreducible physical bridge}.
 \end{gathered}}
\]

The next constructive target is no longer a general natural transformation.
It is an actual relative unbounded cycle whose kernel/cokernel carries the
finite Pati--Salam bimodule action and whose product with the three-point APS
class equals \(3[V_{16}]\).

## 7. Primary reference

The bivariant product and additivity framework is due to G. G. Kasparov,
“The operator \(K\)-functor and extensions of \(C^*\)-algebras,”
*Math. USSR-Izvestiya* 16 (1981), 513--572,
<https://www.mathnet.ru/eng/im1739>.
