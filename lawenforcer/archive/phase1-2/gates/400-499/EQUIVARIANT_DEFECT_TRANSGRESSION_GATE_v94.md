# Equivariant defect-transgression and indecomposability gate (SC499)

## Verdict

The registered exit is **NO-GO for the present framework**, and it is
stronger than the obstruction recorded in SC498.

Grant the strongest topology-free internal datum presently available: a
faithful determinant-one action of

\[
 C_3=\langle\omega\rangle
 \quad\hbox{on}\quad
 V=\mathbb C_1\oplus\mathbb C_2,
 \qquad
 \omega\cdot(z_1,z_2)=(\omega z_1,\omega^2z_2).
 \tag{499.1}
\]

Its universal equivariant Euler class is indeed nonzero:

\[
 e_{C_3}(V)=c_2(V)=(u)(2u)=2u^2,
 \qquad
 H^*(BC_3;\mathbb Z)=\mathbb Z[u]/(3u),\quad |u|=2.
 \tag{499.2}
\]

However, (499.2) cannot provide the spacetime defect requested in SC498.

1. The representation supplies a map
   \(B\rho:BC_3\to BSU(2)\), not a classifying map
   \(X\to BC_3\).  The latter is a principal \(C_3\) bundle and remains
   additional spacetime data.
2. More decisively, \(2u^2\) is order-three torsion.  On every admitted
   smooth oriented four-dimensional base, its ordinary degree-four
   pullback vanishes **even if a nontrivial flat \(C_3\) bundle is
   supplied**.
3. A punctured smooth four-ball has link \(S^3\), and
   \([S^3,BC_3]=0\).  A discrete \(C_3\) torsor therefore cannot carry a
   codimension-four point charge.  A nontrivial character on the lens link
   \(L(3,1)\) exists only after the ALE/orbifold link has appeared.
4. Finite-group torsion is invisible to local de Rham, Chern--Weil,
   O'Neill and heat-kernel densities.  Its secondary refinement is a
   conditional three-dimensional phase, not a positive gravitational
   curvature density.
5. The coefficient \(2\in\mathbb Z_3\) is not the integer ALE rank two:
   \(2=1+1\pmod3\), and there is no nonzero additive lift
   \(\mathbb Z_3\to\mathbb Z\).

Thus the literal SC498 target

\[
 a:X\setminus Z\longrightarrow BC_3,
 \qquad a^*(2u^2)\ne0
 \tag{499.3}
\]

is impossible on the admitted smooth four-dimensional bases.  It must be
replaced by a genuinely **relative integer Thom degree**, a nontrivial
character on an already produced ALE link, or an effective \(C_3\) action
on the base with an isolated fixed point.  None is derived by the committed
\(Y^{14}\) fields.

Two sharp conditional results survive and materially improve the selector.
For a finite tree \(\mathcal T=\{P_i\}\) of connected, simply-connected,
nonflat hyper-Kähler ALE four-manifolds, let

\[
 R(\mathcal T)=\sum_i b_2(P_i).
 \tag{499.4}
\]

If some actual vertex link carries

\[
 0\ne\alpha_i\in
 H^1(S^3/\Gamma_i;\mathbb Z_3)
 =\operatorname{Hom}(\Gamma_i,C_3),
 \tag{499.5}
\]

then

\[
 \boxed{
 R(\mathcal T)=2
 \quad\Longrightarrow\quad
 \mathcal T=\{A_2\}.}
 \tag{499.6}
\]

This is a scheme-independent no-splitting theorem.  It excludes
\(A_1+A_1\) because an \(A_1\) link has group \(C_2\), with no nonzero
map to \(C_3\).

There is also a sharp character-localized energy theorem:

\[
 \boxed{
 \mathcal T=\{A_2\}
 \quad\Longleftrightarrow\quad
 \bigl[\text{(499.5) holds for some vertex}\bigr]
 \quad\text{and}\quad
 E_{\mathcal T}<\frac{100\pi^2}{3}.}
 \tag{499.7}
\]

The upper endpoint is realized by \(A_2+A_1\).  This is a theorem about
the bare additive ALE curvature energy, not a scheme-independent comparison
of renormalized actions; SC495's caveat remains intact.

No topology and no prediction are promoted by this gate.

---

## 1. Direction of the classifying construction

Let

\[
 \rho:C_3\hookrightarrow SU(2),
 \qquad
 \rho(\omega)=\operatorname{diag}(\omega,\omega^2).
 \tag{499.8}
\]

The representation functor produces

\[
 B\rho:BC_3\longrightarrow BSU(2).
 \tag{499.9}
\]

It converts a **given** principal \(C_3\) bundle into an associated complex
rank-two bundle.  It does not reverse direction and construct
\(f:X\to BC_3\) from a bare manifold or from the knowledge that the internal
symmetry contains \(C_3\).

Principal \(C_3\) bundles are classified by

\[
 [X,BC_3]\cong H^1(X;\mathbb Z_3).
 \tag{499.10}
\]

A pullback-natural assignment \(X\mapsto P_X\) depending on no field or
additional datum must be trivial: naturality for the unique map
\(X\to\mathrm{pt}\) makes \(P_X\) the pullback of the unique \(C_3\)
bundle over a point.

### 1.1 The rank-one stabilizer does not produce a torsor

SC492 derives, conditionally on nonzero rank-one support, a connected
\(U(3)\) stabilizer with derived factor \(SU(3)\) and central inclusion

\[
 C_3=Z(SU(3))\hookrightarrow SU(3).
 \tag{499.11}
\]

This again has the wrong direction.  Since \(SU(3)\) is connected, every
continuous homomorphism \(SU(3)\to C_3\) is trivial.  An adapted
\(SU(3)\)-frame bundle therefore cannot be pushed forward to a principal
\(C_3\) bundle.  Reducing its structure group to the centre would be new
reduction data.

The global central transformation \(\omega\mathbf1\) is an internal gauge
automorphism, not holonomy around a loop in spacetime.  Moreover, the local
orbit quotient uses the full stabilizer, not a selected central subgroup.
Replacing the full isotropy by \(C_3\) is exactly the additional full-isotropy
premise isolated in SC494.

### 1.2 Ordinary and orbit-valued fields

Away from the origin, the action (499.1) is free and

\[
 V^\times/C_3\simeq(0,\infty)\times L(3,1).
 \tag{499.12}
\]

An orbit-valued field \(n:X\to V^\times/C_3\) pulls back the cover
\(V^\times\to V^\times/C_3\) and can therefore define a \(C_3\) torsor.
But an ordinary \(V^\times\)-valued field is already a global lift of
\(n\), so the pulled-back torsor is trivial.  A nonliftable orbit-stack field
requires local \(C_3\) transition functions; that is precisely new discrete
gauge/orbifold field content.

### 1.3 Borel equivariance does not create a base action

With \(C_3\) acting only internally and trivially on \(X\), the Borel space
is

\[
 X_{C_3}=X\times BC_3.
 \tag{499.13}
\]

The class \(2u^2\) lies in the \(BC_3\) factor.  The ordinary physical
background inclusion \(X\hookrightarrow X\times BC_3\) through the trivial
bundle kills \(u\).

Nor does demanding a strictly invariant section help.  Since
\(V^{C_3}=0\), a \(C_3\)-invariant section of the trivial bundle
\(X\times V\) is identically zero; its zero set is all of \(X\), of
codimension zero.  Forgetting equivariance gives a trivial rank-four bundle
with no forced zero.

Atiyah--Bott/Borel fixed-point localization becomes useful only after a
nontrivial \(C_3\) action on the **base** is supplied.  The current action is
vertical over \(\mathrm{id}_X\).  A vertical bundle endomorphism obtained
from the SC496 soldering is still not the derivative of a nontrivial
diffeomorphism covering the identity.

---

## 2. The universal class and its four-dimensional pullback

For a principal bundle \(P\to X\), let

\[
 a\in H^1(X;\mathbb Z_3),
 \qquad
 x=\beta(a)\in H^2(X;\mathbb Z),
 \tag{499.14}
\]

where \(\beta\) is the integral Bockstein.  The associated lines satisfy

\[
 c_1(L_1)=x,
 \qquad
 c_1(L_2)=2x=-x,
 \qquad
 3x=0.
 \tag{499.15}
\]

For \(E=L_1\oplus L_2\),

\[
 c_1(E)=3x=0,
 \qquad
 e(E_{\mathbb R})=c_2(E)=2x^2.
 \tag{499.16}
\]

The underlying real representation also gives

\[
 p_1(E_{\mathbb R})=x^2+(2x)^2=5x^2=2x^2,
 \tag{499.17}
\]

so the closest universal characteristic identity is

\[
 \rho^*e_{SO(4)}=\rho^*p_1=2u^2.
 \tag{499.18}
\]

This is a restriction identity on \(BC_3\), not a transgression to the
spacetime tangent bundle.  To read (499.18) gravitationally one must already
have a factorization

\[
 X\longrightarrow BC_3\overset{B\rho}{\longrightarrow}BSO(4)
 \tag{499.19}
\]

classifying \(TX\) or an ALE normal bundle.  Such a \(C_3\) reduction or
soldering is the missing geometric premise.

### 2.1 Transfer proof of torsion

Let \(q:P\to X\) be the threefold cover.  Pullback trivializes the
associated bundle:

\[
 q^*E\cong P\times V,
 \qquad q^*e(E)=0.
 \tag{499.20}
\]

The cohomological transfer obeys

\[
 \operatorname{tr}\circ q^*=3\,\mathrm{id},
 \tag{499.21}
\]

so \(3e(E)=0\).  This reproduces the order-three nature of (499.2) without
assuming a particular presentation of the cohomology ring.

### 2.2 Vanishing on every admitted four-base

There are three relevant cases.

1. If \(X\) is connected, closed and oriented,
   \(H^4(X;\mathbb Z)\cong\mathbb Z\), hence has no 3-torsion.
2. If \(X\) is compact, connected and has nonempty boundary, its absolute
   top cohomology vanishes.
3. For the mainline globally hyperbolic base
   \(X=\mathbb R\times\Sigma^3\), one has
   \(X\simeq\Sigma^3\) and \(H^4(X;\mathbb Z)=0\).

Therefore

\[
 \boxed{f^*(2u^2)=0}
 \tag{499.22}
\]

for **every** principal \(C_3\) bundle on every admitted smooth oriented
four-base, not only for the trivial bundle.

If a finite nonempty set \(Z\) of candidate point defects is removed, then
\(X\setminus Z\) is noncompact (or is represented by a compact manifold
with new boundary spheres), and its ordinary top-degree group again
vanishes in the admitted finite-type cases.  Thus (499.3) cannot be rescued
by puncturing the base.

On a four-dimensional CW complex, the Euler class is the sole obstruction
to a nowhere-zero section of an oriented rank-four bundle: the fibre
\(S^3\) is 2-connected, so there are no lower obstructions.  Equation
(499.22) therefore guarantees a zero-free section.  Equivalently, over the
admitted four-complexes the associated \(SU(2)\) bundle has
\(c_1=c_2=0\) and is topologically trivial, even though a chosen flat
connection can retain nontrivial holonomy.

### 2.3 Explicit nontrivial-holonomy countermodel

Take \(X=S^1\times S^3\) and give the \(S^1\) generator holonomy
\(\operatorname{diag}(\omega,\omega^2)\).  The principal \(C_3\) bundle is
nontrivial, but the classifying map factors through \(S^1\), so its
degree-four Euler pullback is zero.  A nonvanishing section is exhibited on
the covering interval by

\[
 s(t)=(e^{2\pi i t/3},0),
 \qquad s(1)=\rho(\omega)s(0).
 \tag{499.23}
\]

This proves constructively that nontrivial Wilson holonomy does not imply an
Euler defect.

---

## 3. The codimension-four mismatch

The classifying space of a discrete cyclic group is a one-type:

\[
 BC_3=K(C_3,1),
 \qquad
 \pi_k(BC_3)=0\quad(k\ge2).
 \tag{499.24}
\]

The local complement of a smooth point in four dimensions is

\[
 B^4\setminus\{0\}\simeq S^3.
 \tag{499.25}
\]

Hence

\[
 [B^4\setminus\{0\},BC_3]
 =[S^3,BC_3]
 =H^1(S^3;\mathbb Z_3)
 =0.
 \tag{499.26}
\]

Removing finitely many codimension-four points does not create new
fundamental-group generators.  Every \(C_3\) torsor on \(X\setminus Z\)
extends across \(Z\).  It cannot fail to extend in a way that defines a
point-supported relative charge.

This gives an exact dichotomy:

\[
 H^1(S^3;\mathbb Z_3)=0,
 \qquad
 H^1(L(3,1);\mathbb Z_3)=\mathbb Z_3.
 \tag{499.27}
\]

The second group is precisely why a supplied \(A_2\) end supports the
primitive Wilson character.  Using it to create the end reverses the logical
order: the lens topology is already present.

A discrete 0-form gauge field naturally has codimension-two monodromy,
because the link is \(S^1\) and
\(H^1(S^1;\mathbb Z_3)=\mathbb Z_3\).  Spontaneously breaking a global
\(C_3\) instead gives codimension-one domain walls.  Neither standard role
produces a codimension-four ALE point.  The \(A_2\) point requires \(C_3\)
to act as actual tangent/deck isotropy on \(\mathbb C^2\).

### 3.1 The relative Euler loophole

For a compact four-manifold with boundary, an ordinary relative Euler class

\[
 e(E,s_{\partial})\in H^4(X,\partial X;\mathbb Z)
 \tag{499.28}
\]

requires a specified nowhere-zero boundary section \(s_{\partial}\).  For
the trivial rank-four bundle over \(B^4\), its evaluation is

\[
 \left\langle e(E,s_{\partial}),[B^4,S^3]\right\rangle
 =\deg(s_{\partial}/|s_{\partial}|),
 \tag{499.29}
\]

which can be any integer.  The torsion class \(2u^2\) does not select this
framing or its degree.

Every map \(n:S^3\to L(3,1)\) lifts to
\(\widetilde n:S^3\to S^3\).  If
\(p:S^3\to L(3,1)\) is the degree-three cover, then

\[
 \deg n=\deg(p\circ\widetilde n)=3\deg\widetilde n.
 \tag{499.30}
\]

Such an orbit-space texture can carry an integer multiple-of-three degree,
but its pulled-back \(C_3\) torsor is trivial because the map lifts.  A
degree-one identity map on the lens space exists only when the domain link
is already \(L(3,1)\).

---

## 4. Why no local mixed transgression exists

### 4.1 Torsion is invisible to local curvature forms

For every finite group \(G\), positive-degree group cohomology is killed by
\(|G|\).  With real or rational coefficients, averaging makes the invariant
functor exact, so

\[
 H^{>0}(BC_3;\mathbb R)=0.
 \tag{499.31}
\]

Consequently the de Rham image of \(2u^2\) is zero.  A discrete
\(C_3\) connection is flat and has no Lie-algebra-valued local curvature.
Chern--Weil forms, Mathai--Quillen representatives and local heat-kernel
coefficients therefore cannot represent this class.

### 4.2 O'Neill reduction

The actual mainline decomposition is

\[
 R(Y)=R(X)+R(F)-|A|^2-|T|^2+(\nabla T)\text{-terms}.
 \tag{499.32}
\]

Its reduced terms are Einstein--Hilbert, Yang--Mills, the coset sigma model,
gauge--scalar kinetic coupling, a tree-level nonminimal coupling with
\(\xi_{\rm tree}=0\), the constant fibre curvature, and a scalar potential
with \(V_{\rm tree}=0\).  None is a torsion-sensitive transgression.  In
particular, the O'Neill functional supplies no local density whose integral
is (499.2), no body/neck conservation law for it, and no positive inequality
tying it to \(\int|\mathrm{Rm}|^2\).

### 4.3 The metric-only characteristic identity is not physical locking

In the restricted metric-only stance the manuscript has

\[
 \operatorname{Tr}_{\mathfrak k}(F\wedge F)
 =6\operatorname{Tr}(R\wedge R).
 \tag{499.33}
\]

But that stance reaches only the three-dimensional rotation subalgebra, not
the physical 21-dimensional independent \(K\)-connection, and the admitted
bases have \(p_1(X)=0\).  It also involves a continuous gauge curvature,
not the flat discrete class (499.2).

For the physical independent gauge and Lorentz bundles, there is no
canonical mixed degree-two invariant polynomial.  A term pairing their
curvatures requires an intertwiner or diagonal bundle identification.  Such
an identification is precisely new soldering/standard-embedding data.

### 4.4 Secondary torsion phases

The coefficient sequence
\(0\to\mathbb Z\to\mathbb R\to\mathbb R/\mathbb Z\to0\) identifies the
order-three class with a secondary class

\[
 \widehat e\in H^3(BC_3;\mathbb R/\mathbb Z)\cong\mathbb Z_3.
 \tag{499.34}
\]

This is the natural home of a three-dimensional finite-gauge
Dijkgraaf--Witten/Chern--Simons phase.  It requires a supplied flat cocycle,
is metric-independent, has zero local stress tensor, and leaves the trivial
sector with phase one.  It can weight or obstruct a supplied decorated
boundary; it cannot force that boundary or produce positive Riemann
curvature energy.

This matches the existing decorated-bordism invariant

\[
 \nu(M,a)
 =\langle a\smile\overline{\beta(a)},[M]\rangle
 \in\mathbb Z_3.
 \tag{499.35}
\]

SC437 proves that a supplied primitive class on \(S^3/T^*\) cannot simply
disappear under a smooth decorated bordism.  That is a persistence theorem,
not an activation theorem: it begins with \((M,a)\), three copies cancel the
necessary invariant, and no gravitational coercivity follows from its
phase.

---

## 5. The mod-three class is not an indecomposable rank

The numeral in (499.2) is the product of representation weights modulo
three.  It is not a positive integer multiplicity.  Indeed,

\[
 2=1+1\pmod3,
 \qquad
 1=2+2\pmod3.
 \tag{499.36}
\]

Both primitive nonzero residues split into two primitive residues.  There is
also no nonzero group homomorphism

\[
 s:\mathbb Z_3\longrightarrow\mathbb Z,
 \tag{499.37}
\]

because \(3s(1)=s(0)=0\) and \(\mathbb Z\) is torsion-free.  Thus no
additive rule turns \(2u^2\) into \(b_2=2\).

More generally, consider an additive linear ALE charge per connected vertex

\[
 q_i=a\chi(P_i)+b\sigma(P_i)+c.
 \tag{499.38}
\]

For a simply-connected hyper-Kähler ALE vertex of rank \(r_i\),
\(\chi=r_i+1\) and \(\sigma=-r_i\).  Topology-neutral normalization on
flat \(\mathbb R^4\), with \(r=0\) and \(\chi=1\), forces \(c=-a\), so

\[
 Q(\mathcal T)=(a-b)\sum_i r_i.
 \tag{499.39}
\]

It assigns the same value to \(A_2\) and \(A_1+A_1\).  Keeping the raw
\(+1\) per connected component would distinguish them only by inserting
the desired component count, and would assign nonzero charge to flat
\(\mathbb R^4\).

---

## 6. Exact conditional boundary selectors

### 6.1 Complete finite-\(SU(2)\) character census

A nonzero homomorphism \(\Gamma\to C_3\) is automatically surjective.  For
finite \(\Gamma\subset SU(2)\), such a map exists exactly in the following
cases:

\[
 \begin{array}{c|c|c|c}
 \Gamma&\Gamma^{\rm ab}&\ker(\Gamma\twoheadrightarrow C_3)
       &\text{ALE type/rank}\\ \hline
 C_{3m}&C_{3m}&C_m&A_{3m-1},\ 3m-1\\
 T^*=2T&C_3&Q_8&E_6,\ 6.
 \end{array}
 \tag{499.40}
\]

The binary-dihedral abelianizations have only 2-primary torsion,
\((2O)^{\rm ab}=C_2\), and \((2I)^{\rm ab}=0\).  Hence they contribute no
other cases.  Every \(C_3\)-carrying ALE vertex has rank at least two, and
rank two is attained uniquely by \(C_3/A_2\).

### 6.2 Rank-two boundary-transgression theorem

Assume the finite ALE tree stated in the verdict, total rank
\(R(\mathcal T)=2\), and a nonzero actual end restriction (499.5).  The
census gives \(r_i\ge2\) for the charged vertex.  Total rank forces
\(r_i=2\) and leaves no rank for any other nonflat vertex.  Equality in the
census is unique, so \(\Gamma_i=C_3\) and

\[
 \mathcal T=\{A_2\}.
 \tag{499.41}
\]

No faithfulness premise, action comparison, one-bubble assumption, or
scheme-dependent finite normalization is needed once the two load-bearing
hypotheses are proved.

The rank-two intersection forms show the same discriminator:

\[
 Q_{A_2}=\begin{pmatrix}-2&1\\1&-2\end{pmatrix},
 \quad
 \det Q_{A_2}=3,
 \quad
 \operatorname{SNF}(Q_{A_2})=(1,3),
 \tag{499.42}
\]

whereas

\[
 Q_{A_1+A_1}=\begin{pmatrix}-2&0\\0&-2\end{pmatrix},
 \quad
 \det Q_{A_1+A_1}=4,
 \quad
 \operatorname{SNF}(Q_{A_1+A_1})=(2,2).
 \tag{499.43}
\]

Thus rank two plus boundary 3-torsion forces the nonzero off-diagonal
intersection and \(A_2\).  Rank two alone does not.

### 6.3 Sharp full-tree energy theorem

Call a tree \(C_3\)-local if (499.5) holds for at least one vertex.  The
lightest such vertex is

\[
 E_{A_2}=\frac{64\pi^2}{3}.
 \tag{499.44}
\]

Any additional nonflat vertex costs at least
\(E_{A_1}=12\pi^2\), producing the sharp first competitor

\[
 E_{A_2+A_1}=\frac{100\pi^2}{3}.
 \tag{499.45}
\]

If the charged vertex is not \(A_2\), the next cyclic possibility is

\[
 E_{A_5}=\frac{140\pi^2}{3},
 \tag{499.46}
\]

followed in the exceptional branch by

\[
 E_{E_6}=\frac{167\pi^2}{3}.
 \tag{499.47}
\]

No competitor lies below (499.45), proving (499.7).  The theorem is sharp
at equality.  If every vertex were separately required to carry a nonzero
\(C_3\) character, the first competitor would instead be \(A_2+A_2\) at
\(128\pi^2/3\), but current localization supplies no such stronger premise.

---

## 7. Candidate matrix

| Candidate | Classifying map | Codim-4 point charge | Local gravitational density | No splitting | Verdict |
|---|---:|---:|---:|---:|---|
| Internal weight-\((1,2)\) representation | No | No | No | No | Universal torsion class only |
| Ordinary \(V\)-valued field | Trivial lift | Integer texture zeros may be chosen, not forced | No | No | Zero field/zero-free section allowed |
| Orbit-valued \(V/C_3\) field | Only if nonliftable transition data are supplied | \(S^3\to L(3,1)\) lifts; no torsor charge | Texture energy only | No | Adds orbifold/discrete field content |
| Supplied principal \(C_3\) bundle | Yes | No: \([S^3,BC_3]=0\) | Flat; Chern--Weil zero | No | Wilson holonomy without Euler defect |
| Secondary \(BZ_3\)/DW class | Yes, supplied | Boundary phase only | Metric-independent | Mod-three charge splits | Persistence, not activation |
| Effective base \(C_3\) action with isolated weight-\((1,2)\) fixed point | Yes, geometrically | Yes: quotient germ \(\mathbb C^2/C_3\) | Still needs curvature/energy theorem | Local germ is \(A_2\) | Complete local geometry, but premise absent |
| Localized ALE end character plus \(R=2\) | Yes, on actual link | Already in bubble tree | Not an activation theorem | **Yes** | Conditionally forces \(A_2\) by (499.6) |

---

## 8. Exact status and the next target

### Proved

- The universal internal class is nonzero and has order three.
- Its ordinary pullback vanishes for every \(C_3\) bundle on every admitted
  smooth oriented four-base.
- A smooth codimension-four point cannot carry local \(C_3\) torsor
  monodromy.
- The current local geometric/spectral action cannot see the torsion class
  or turn it into positive base curvature energy.
- Mod-three primitivity is decomposable and has no additive integer lift.
- Total ALE rank two plus a nonzero character on one actual vertex link
  forces exactly \(A_2\).
- A \(C_3\)-local tree with bare energy below \(100\pi^2/3\) is exactly
  \(A_2\), sharply.

### Still absent

- an effective \(C_3\) action on spacetime rather than a vertical internal
  automorphism;
- a dynamically derived nonliftable \(C_3\) cocycle or relative boundary
  framing;
- a theorem creating a lens/ALE link from a smooth topology-neutral base;
- body- and neck-vanishing restriction of a nonzero character to an actual
  bubble vertex;
- a separately derived integer total ALE rank \(R=2\);
- a locking/BPS equation transferring the relative integer defect degree to
  base Riemann-curvature concentration.

The next useful target is therefore not another ordinary characteristic
class.  It is the following minimal-extension question:

> **Base-action / relative-link activation target.**  Determine whether any
> existing \(Y^{14}\) field can produce a nonliftable orbit-stack section or
> a genuine effective \(C_3\) action on the base whose field equations force
> an isolated weight-\((1,2)\) fixed point.  If not, classify the smallest
> new discrete-gauge/orbifold field and source term that excludes the trivial
> sector.  In either branch, derive independently the integer bubble rank
> \(R=2\) and the restriction (499.5); then (499.6) closes the topology
> without an action comparison.

This is the smallest non-circular route presently visible.  Merely summing
over flat \(C_3\) bundles is insufficient because the trivial sector remains
and a finite topological phase supplies no positive stress tensor.

---

## 9. Reproducibility and references

The executable certificate
`scripts/499_equivariant_defect_transgression.py` verifies:

- the cyclic cohomology and weight arithmetic through degree four;
- the transfer/torsion and admitted-base top-cohomology obstruction;
- the codimension/link table and lens-cover degree divisibility;
- the nontrivial-holonomy/zero-free-section countermodel;
- the O'Neill and metric-only provenance anchors;
- the mod-three splitting and no-additive-lift obstruction;
- the complete finite-\(SU(2)\) \(C_3\)-character census;
- the rank-two discriminant/no-splitting theorem;
- the exact ALE energies and sharp \(100\pi^2/3\) endpoint;
- the registered NO-GO and every stated conditional theorem.

Standard mathematical inputs used in the proof are documented in Allen
Hatcher's [*Vector Bundles and K-Theory*](https://pi.math.cornell.edu/~hatcher/VBKT/VB.pdf)
(Euler classes and obstructions) and
[*Algebraic Topology*](https://pi.math.cornell.edu/~hatcher/AT/ATpage.html)
(coverings, Bocksteins and Poincaré duality).  The fact that positive-degree
cohomology of a finite group is annihilated by its order is proved in Brian
Conrad's [finite-group cohomology note](https://math.stanford.edu/~conrad/210BPage/handouts/cohomkill.pdf).
The secondary finite-gauge interpretation is the one introduced by
Dijkgraaf and Witten in
[*Topological Gauge Theories and Group Cohomology*](https://doi.org/10.1007/BF02096988).
