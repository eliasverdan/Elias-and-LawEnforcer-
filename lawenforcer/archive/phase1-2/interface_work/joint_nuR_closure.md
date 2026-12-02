# Common \(\nu_R\) joint closure

## Wilson projective support, the decomposable Majorana field, and the exact global Standard Model subgroup

**Status:** exact representation-theoretic/interface note

**Scope:** one fibre, or one already-admissible four-dimensional background field configuration
**Not claimed:** dynamical activation, existence of a Wilson-compatible zero mode, or equality of the two existing scalar actions

## Executive result

There is one exact common closure statement behind the Wilson/\(\nu_R\) and
Segre/Majorana lanes, but it requires one interface datum that should be
stated rather than hidden.

Let

\[
 \widetilde G_{\rm PS}
 =SU(4)\times SU(2)_L\times SU(2)_R
\]

and let a nonzero decomposable bosonic field

\[
 \Delta=u\otimes r\in (\mathbf4,\mathbf1,\mathbf2)
\]

be given. Its two rank-one partial supports determine an order-three Wilson
representative \(W_\Delta\). The Wilson centralizer is exactly the stabilizer
of the **projective** line \([\Delta]\); it has two abelian directions. The
stabilizer of the **nonzero vector** \(\Delta\) is the kernel of the residual
line phase and has Lie algebra

\[
 \mathfrak{su}(3)_C\oplus\mathfrak{su}(2)_L\oplus\mathfrak u(1)_Y,
 \qquad
 Y=T_{3R}+\frac{B-L}{2}.
\]

At global-group level,

\[
 \operatorname{Stab}_{\widetilde G_{\rm PS}}(\Delta)
 \cong
 \frac{SU(3)_C\times SU(2)_L\times U(1)_Y}{\mathbb Z_3}.
\]

The retained local fields do not see the diagonal element

\[
 \gamma=(-\mathbf1_4,-\mathbf1_2,-\mathbf1_2).
\]

For the minimal faithful Pati--Salam group

\[
 G_{\rm PS}^{\rm f}
 =\widetilde G_{\rm PS}/\langle\gamma\rangle,
\]

the full stabilizer is connected and is exactly

\[
 \operatorname{Stab}_{G_{\rm PS}^{\rm f}}(\Delta)
 \cong
 \frac{SU(3)_C\times SU(2)_L\times U(1)_Y}{\mathbb Z_6}.
\]

On the associative-algebra lane, the same two partial supports give

\[
 \mathcal A_N
 =M_3(\mathbb C)\oplus\mathbb C_\ell
  \oplus\mathbb H_L\oplus\mathbb C_R.
\]

If a nonzero Majorana block has the charge-conjugate support of the same
\(\Delta\), the finite first-order condition has the unique largest solution

\[
 \mathcal A_{\rm SM}
 =M_3(\mathbb C)\oplus\mathbb H_L\oplus\mathbb C.
\]

Under the faithful unimodular one-family action, its global gauge group is
the same \(\mathbb Z_6\) quotient above.

The common field also supplies the active Majorana coefficient in the
generalized parent calculus. For

\[
 \Delta_0=w\,e_{R,+}\otimes e_\ell,
\]

the exact quadratic field map

\[
 H_{\dot aI\dot bJ}
 =(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI}
\]

has the single active right-neutrino entry

\[
 M_R=H_{+\ell,+\ell}=(k^R)^*w^2.
\]

Thus \(k^R\ne0\) and \(w\ne0\) imply the nonzero block required by the
equalizer; an independent linear Majorana scalar is not needed.

The required interface datum is:

> **Common-support hypothesis.** The bosonic
> \((\mathbf4,\mathbf1,\mathbf2)\) field used as the rank-one order
> parameter is identified, by the finite real/charge-conjugation structure,
> with the charge-conjugate of the
> \((\bar{\mathbf4},\mathbf1,\mathbf2)\) Majorana line, and the nonzero
> Majorana block uses precisely those two partial supports.

This hypothesis is smaller than an equality of potentials or a new
symmetry-breaking ansatz. It is nevertheless indispensable: there is no
nonzero **complex-linear** Pati--Salam intertwiner
\((\bar4,1,2)\to(4,1,2)\). The relation is anti-linear charge conjugation
(or, equivalently, a complex-linear identification with the
charge-conjugate bundle), not an unnoticed equality of complex
representations.

## 1. Conventions and definitions

### 1.1 Three levels of group statement

We distinguish:

1. the Lie algebra;
2. the connected subgroup inside the simply connected product
   \(\widetilde G_{\rm PS}\);
3. the full subgroup inside the minimal faithful quotient
   \(G_{\rm PS}^{\rm f}\).

The distinction matters. The same local Lie algebra corresponds to a
\(\mathbb Z_3\) quotient in the product cover and to the familiar
\(\mathbb Z_6\) quotient after the diagonal Pati--Salam \(\mathbb Z_2\) has
been removed.

The faithful quotient is not an arbitrary convention. On

\[
 (\mathbf4,\mathbf2,\mathbf1)
 \oplus(\bar{\mathbf4},\mathbf1,\mathbf2),
\]

the entire central kernel is

\[
 \{1,\gamma\},\qquad
 \gamma=(-\mathbf1_4,-\mathbf1_2,-\mathbf1_2).
\]

The same \(\gamma\) acts trivially on
\((\mathbf4,\mathbf1,\mathbf2)\), on the adjoint fields, and on the
\((\mathbf6,\mathbf2,\mathbf2)\) coset field. This is the global convention
proved in source [S1].

### 1.2 Fermionic and bosonic carriers

Write

\[
 V_4=\mathbb C^4,\qquad V_R=\mathbb C^2,\qquad V_L=\mathbb C^2.
\]

The right-handed chiral fermion carrier used in the Segre/equalizer
construction is

\[
 \mathcal R_F=\bar V_4\otimes V_R
 \cong(\bar{\mathbf4},\mathbf1,\mathbf2).
\]

The bosonic parent Majorana field in the transferred Pati--Salam calculus
and in the minimal matching EFT is

\[
 V_\Delta=V_4\otimes V_R
 \cong(\mathbf4,\mathbf1,\mathbf2).
\]

These are conjugate, not complex-linearly isomorphic, irreducible
representations. The existing parent-equivalence calculation establishes
that the generalized finite fluctuation contains the complete complex
\((\mathbf4,\mathbf1,\mathbf2)\) multiplet [S2]. The metric-bundle monolith,
by contrast, places its bosonic \(\nu_R\) component in a scalar
\(\mathbf{16}\), whose right chiral carrier is written
\((\bar{\mathbf4},\mathbf1,\mathbf2)\) [S3]. Consequently, a literal
identification of the two complex fields is not automatic.

There is, however, a charge-conjugation identification. Complex conjugation
sends

\[
 \bar V_4\otimes V_R
 \longrightarrow V_4\otimes\bar V_R,
\]

and the invariant symplectic form of \(SU(2)_R\) identifies
\(\bar V_R\) with \(V_R\). Their composition is a
\(\widetilde G_{\rm PS}\)-equivariant anti-linear map

\[
 C:\mathcal R_F\longrightarrow V_\Delta.
\]

Equivalently, it is a complex-linear identification
\(\overline{\mathcal R_F}\cong V_\Delta\). The finite real structure \(J\)
is the natural source of this conjugation. No complex-linear map
\(\mathcal R_F\to V_\Delta\) is being asserted.

### 1.3 Minimal common-support hypothesis

The theorem below assumes only the following interface.

**Hypothesis \(H_{\rm int}\).**

1. Both lanes use the same principal \(G_{\rm PS}^{\rm f}\)-bundle, or an
   explicitly supplied isomorphism between their associated
   \(V_\Delta\)-bundles.
2. A nonzero decomposable bosonic background
   \(\Delta\in V_\Delta\) is related to the active fermionic Majorana line
   \(L\subset\mathcal R_F\) by
   \[
    \mathbb C\Delta=C(L).
   \]
3. The Majorana operator on \(L\oplus JL\) is the active component of the
   generalized quadratic map
   \[
    H_{\dot aI\dot bJ}
    =(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI},
   \]
   with \(k^R\ne0\). Hence its coefficient on
   \(\Delta=w\,u\otimes r\) is
   \(m=(k^R)^*w^2\ne0\), and it uses the two partial-support characters
   determined by this same line.
4. The gauge lift uses the charge-conjugate support convention: on the
   projective stabilizer, the ratio of the two one-dimensional algebra
   characters is the phase by which the bosonic line transforms, up to
   complex conjugation. Equivalently,
   \[
    \chi_\ell=\chi_R
    \quad\Longleftrightarrow\quad
    g\Delta=\Delta.
   \]

Item 4 is automatic once a common finite representation and its real
structure have actually been fixed, but it is not a consequence of merely
noting that two separate papers each contain a field labelled
\(\nu_R\) or \(\Delta\). In an adapted \(SU(2)_R\) basis, charge conjugation
can exchange the two right eigenlines; this replaces \(\chi_R\) by
\(\overline{\chi_R}\). The existing equalizer calculation proves that the
two conventions are real-star isomorphic [S4].

No equality of kinetic terms, potentials, cutoff moments, or VEV scales is
part of \(H_{\rm int}\).

For a **global constant condensate in the Wilson sector**, one further
bundle condition is necessary. Since \(W_\Delta\Delta=\omega\Delta\), the
bare vector has character \(\chi_1\). It must be tensored with the inverse
boundary flat line \(L_{\chi_2}\), where

\[
 \chi_2=\chi_1^{-1},\qquad
 \chi_2(W)=\omega^2.
\]

We call

\[
 \widehat\Delta
 \in L_{\chi_2}\otimes E_\Delta
\]

the **inverse-character-dressed field**. Its tensor-product holonomy is
trivial:

\[
 (\chi_2\chi_1)(W)=1.
\]

The two primitive boundary characters and their inversion ambiguity are
the exact flat lines described in [S11]. The theorem below separates the
local stabilizer statement, which does not need this dressing, from the
global constant-condensate corollary, which does.

### 1.4 Rank-one field and its Wilson representative

Let

\[
 0\ne\Delta=w\,u\otimes r\in V_4\otimes V_R,
 \qquad w\in\mathbb C^\times,
\]

with \(u,r\) unit vectors. Define

\[
 P_\ell=|u\rangle\langle u|,
 \qquad
 P_R=|r\rangle\langle r|.
\]

For \(\omega=e^{2\pi i/3}\), define

\[
 \begin{aligned}
 W_4(\Delta)&=\omega(1-P_\ell)+P_\ell,\\
 W_L(\Delta)&=1,\\
 W_R(\Delta)&=\omega P_R+\omega^2(1-P_R),\\
 W_\Delta&=(W_4(\Delta),W_L(\Delta),W_R(\Delta)).
 \end{aligned}
\]

Since \(\operatorname{rank}(1-P_\ell)=3\),

\[
 \det W_4=\omega^3=1,
\]

and \(\det W_R=\omega^3=1\). Thus \(W_\Delta\in\widetilde G_{\rm PS}\)
and \(W_\Delta^3=1\).

Replacing \(C\), the \(SU(2)_R\) eigenline, or the deck generator by its
conjugate can replace \(W_\Delta\) by \(W_\Delta^{-1}\). This is the existing
generator-conjugation/Weyl ambiguity, not a different centralizer.

### 1.5 Projective and vector stabilizers

Define

\[
 \begin{aligned}
 \widetilde G_N
   &:=\operatorname{Stab}_{\widetilde G_{\rm PS}}([\Delta]),\\
 \widetilde G_\Delta
   &:=\operatorname{Stab}_{\widetilde G_{\rm PS}}(\Delta).
 \end{aligned}
\]

The line stabilizer carries a canonical phase character

\[
 \eta_\Delta:\widetilde G_N\longrightarrow U(1),
 \qquad
 g\Delta=\eta_\Delta(g)\Delta,
\]

and

\[
 \widetilde G_\Delta=\ker\eta_\Delta.
\]

This elementary distinction is the group-theoretic counterpart of the
difference between the partial-support algebra and the Majorana equalizer.

## 2. Exact group calculation

### Lemma 2.1 — Wilson centralizer equals projective stabilizer

\[
 C_{\widetilde G_{\rm PS}}(W_\Delta)
 =\operatorname{Stab}_{\widetilde G_{\rm PS}}([\Delta]).
\]

Both groups are connected and

\[
 \widetilde G_N
 \cong U(3)\times SU(2)_L\times U(1)_R.
\]

#### Proof

Choose a gauge in which

\[
 u=e_4,\qquad r=e_+.
\]

Then

\[
 W_4=\operatorname{diag}(\omega,\omega,\omega,1),
 \qquad
 W_R=\operatorname{diag}(\omega,\omega^2).
\]

An \(SU(4)\) element commutes with \(W_4\) precisely when it preserves the
\(3+1\) eigenspace decomposition. It has the unique form

\[
 g_4(A)
 =\operatorname{diag}\!\left(A,(\det A)^{-1}\right),
 \qquad A\in U(3).
\]

An \(SU(2)_R\) element commutes with \(W_R\) precisely when it has the form

\[
 g_R(t)=\operatorname{diag}(t,t^{-1}),
 \qquad t\in U(1).
\]

The \(SU(2)_L\) factor is unrestricted. Hence

\[
 C_{\widetilde G_{\rm PS}}(W_\Delta)
 =
 \left\{
  \bigl(g_4(A),q,g_R(t)\bigr):
  A\in U(3),\ q\in SU(2)_L,\ t\in U(1)
 \right\}.
\]

Conversely, if a unitary product \(g_4\otimes g_R\) preserves the
decomposable line \(\mathbb C(u\otimes r)\), uniqueness of the two factors
of a nonzero simple tensor implies

\[
 g_4u\in\mathbb Cu,\qquad g_Rr\in\math Cr.
\]

Unitarity then preserves the orthogonal complements, so \(g_4\) and \(g_R\)
commute with the two projectors and hence with \(W_4,W_R\). This proves the
equality. The displayed product is connected. \(\square\)

This recovers, with the global product retained, the rank-five Wilson
centralizer computed in [S5] and corrects any shorthand in which the Wilson
line alone is said to give the rank-four Standard Model group.

### Lemma 2.2 — the vector removes exactly one phase

In the parameterization above,

\[
 \eta_\Delta(A,q,t)=t(\det A)^{-1}.
\]

Therefore

\[
 \widetilde G_\Delta
 =
 \left\{
  \bigl(g_4(A),q,g_R(\det A)\bigr):
  A\in U(3),\ q\in SU(2)_L
 \right\}
 \cong U(3)\times SU(2)_L.
\]

It is connected, and its Lie algebra is

\[
 \mathfrak{su}(3)_C\oplus\mathfrak{su}(2)_L\oplus\mathfrak u(1)_Y.
\]

#### Proof

At the representative,

\[
 g_4(A)e_4=(\det A)^{-1}e_4,\qquad
 g_R(t)e_+=t e_+.
\]

Thus

\[
 (g_4(A)\otimes g_R(t))\Delta
 =t(\det A)^{-1}\Delta.
\]

The vector is fixed exactly when \(t=\det A\). This gives the displayed
kernel and proves connectedness.

To identify the abelian generator, write

\[
 A=zs,\qquad s\in SU(3),\qquad z=e^{i\theta/6}.
\]

Then

\[
 \begin{aligned}
 g_4&=\operatorname{diag}(zs,z^{-3}),\\
 g_R&=\operatorname{diag}(z^3,z^{-3}).
 \end{aligned}
\]

Differentiating in \(\theta\) gives

\[
 \frac12\operatorname{diag}
 \left(\frac13,\frac13,\frac13,-1\right)
 +\frac12\operatorname{diag}(1,-1)
 =\frac{B-L}{2}+T_{3R}.
\]

This is \(Y\), and it annihilates \(\Delta\). The independent abelian
combination acts nontrivially. \(\square\)

The infinitesimal calculation agrees with the explicit stabilizer audit in
[S6].

### Lemma 2.3 — exact global form in the product cover

Define

\[
 \Phi:
 SU(3)\times SU(2)_L\times U(1)
 \longrightarrow \widetilde G_\Delta
\]

by

\[
 \Phi(s,q,z)
 =
 \left(
  \operatorname{diag}(zs,z^{-3}),
  q,
  \operatorname{diag}(z^3,z^{-3})
 \right).
\]

Then \(\Phi\) is surjective and

\[
 \ker\Phi
 =
 \left\{
  (z^{-1}\mathbf1_3,\mathbf1_2,z):z^3=1
 \right\}
 \cong\mathbb Z_3.
\]

Consequently,

\[
 \boxed{
 \widetilde G_\Delta
 \cong
 \frac{SU(3)_C\times SU(2)_L\times U(1)_Y}{\mathbb Z_3}.}
\]

#### Proof

Every \(A\in U(3)\) can be written \(A=zs\) with \(s\in SU(3)\); changing
\(z\) by a cube root of unity changes \(s\) by the inverse central element.
This is precisely the displayed kernel. \(\square\)

Thus the often-written unquotiented product
\(SU(3)\times SU(2)\times U(1)\) is only a local shorthand even before the
faithful Pati--Salam quotient is imposed.

### Lemma 2.4 — exact global form in the faithful Pati--Salam quotient

Let

\[
 p:\widetilde G_{\rm PS}\longrightarrow G_{\rm PS}^{\rm f}
\]

be the quotient by \(\langle\gamma\rangle\). Then

\[
 G_\Delta^{\rm f}
 :=\operatorname{Stab}_{G_{\rm PS}^{\rm f}}(\Delta)
 =p(\widetilde G_\Delta)
\]

and

\[
 \boxed{
 G_\Delta^{\rm f}
 \cong
 \frac{SU(3)_C\times SU(2)_L\times U(1)_Y}{\mathbb Z_6}.}
\]

The complete kernel is generated by

\[
 k_6
 =
 \left(
  e^{2\pi i/3}\mathbf1_3,\,
  -\mathbf1_2,\,
  e^{i\pi/3}
 \right).
\]

There are no additional disconnected stabilizer components.

#### Proof

The element \(\gamma\) acts trivially on \(V_\Delta\), so the action descends
to the quotient and

\[
 p^{-1}(G_\Delta^{\rm f})=\widetilde G_\Delta.
\]

The kernel of \(p\circ\Phi\) consists of the triples mapped either to the
identity or to \(\gamma\).

The identity case gives \(z^3=1\), as in Lemma 2.3. In the \(\gamma\) case,

\[
 q=-\mathbf1_2,\qquad z^3=-1,\qquad
 s=-z^{-1}\mathbf1_3.
\]

Taking \(z=e^{i\pi/3}\) yields
\(s=e^{2\pi i/3}\mathbf1_3\), giving \(k_6\). Its powers exhaust both cases,
so the kernel is exactly cyclic of order six. Since
\(\widetilde G_\Delta\cong U(3)\times SU(2)\) is connected and the quotient
is finite central, the full quotient stabilizer is connected. \(\square\)

This agrees with the independent exhaustive centre calculation for the
one-family Standard Model action [S4].

### Lemma 2.5 — global Wilson centralizer

In the faithful quotient,

\[
 G_N^{\rm f}
 :=C_{G_{\rm PS}^{\rm f}}(p(W_\Delta))
 =p(\widetilde G_N)
\]

and

\[
 G_N^{\rm f}
 \cong
 \frac{U(3)\times SU(2)_L\times U(1)_R}
 {\langle(-\mathbf1_3,-\mathbf1_2,-1)\rangle}.
\]

It is connected and has rank five.

#### Proof

For a lift \(g\in\widetilde G_{\rm PS}\), centralizing \(p(W_\Delta)\)
would allow

\[
 gW_\Delta g^{-1}W_\Delta^{-1}\in\{1,\gamma\}.
\]

The \(SU(2)_L\) component of the left-hand side is always the identity
because \(W_L=1\), whereas the \(SU(2)_L\) component of \(\gamma\) is
\(-\mathbf1_2\). The \(\gamma\) option is impossible. Hence a quotient
centralizer lifts to an ordinary centralizer. Under the parameterization of
Lemma 2.1, \(\gamma\) is

\[
 (A,q,t)=(-\mathbf1_3,-\mathbf1_2,-1).
\]

The result follows. \(\square\)

## 3. Exact associative-algebra calculation

### 3.1 The support algebra

Let \(L\subset\mathcal R_F\) be the charge-conjugate line associated with
\(\Delta\) by \(H_{\rm int}\), and let its two rank-one partial supports be
denoted again by \(P_\ell,P_R\), with the understood charge-conjugation
convention. Their commutants are

\[
 \operatorname{Cent}_{M_4(\mathbb C)}(P_\ell)
 =M_3(\mathbb C)\oplus\mathbb C_\ell,
\]

and

\[
 \operatorname{Cent}_{\mathbb H_R}(P_R)
 =\mathbb C_R.
\]

Leaving the left quaternionic factor intact gives

\[
 \mathcal A_N
 =M_3(\mathbb C)\oplus\mathbb C_\ell
  \oplus\mathbb H_L\oplus\mathbb C_R.
\]

This is simultaneously:

1. the partial-support algebra of the Segre line;
2. the fixed algebra of \(W_\Delta\), up to \(W_\Delta\leftrightarrow
   W_\Delta^{-1}\);
3. the associative counterpart of the projective stabilizer
   \(G_N^{\rm f}\).

The first two statements are proved independently in [S4], [S7], and [S8].

### 3.2 The nonzero Majorana block

Let

\[
 N_R=L\oplus JL.
\]

On this active two-dimensional support, write

\[
 \pi(a)=
 \begin{pmatrix}
  \chi_R(a)&0\\
  0&\chi_\ell(a)
 \end{pmatrix},
 \qquad
 \pi^o(b)=
 \begin{pmatrix}
  \chi_\ell(b)&0\\
  0&\chi_R(b)
 \end{pmatrix},
\]

and

\[
 D_M=
 \begin{pmatrix}
  0&m\\
  \bar m&0
 \end{pmatrix},
 \qquad m\ne0.
\]

The phase and magnitude of \(m\) do not affect the following equalizer.

### Lemma 3.1 — maximal first-order equalizer

Among real unital star subalgebras
\(\mathcal B\subseteq\mathcal A_N\), the unique largest subalgebra satisfying

\[
 [[D_M,\pi(a)],\pi^o(b)]=0
 \qquad(a,b\in\mathcal B)
\]

is

\[
 \mathcal A_{\rm SM}
 =\ker(\chi_\ell-\chi_R)
 \cong
 M_3(\mathbb C)\oplus\mathbb H_L\oplus\mathbb C.
\]

#### Proof

Direct multiplication gives an off-diagonal defect proportional to

\[
 m\,
 [\chi_\ell(a)-\chi_R(a)]
 [\chi_R(b)-\chi_\ell(b)].
\]

Taking \(b=a\) gives

\[
 -m[\chi_\ell(a)-\chi_R(a)]^2=0.
\]

Since \(m\ne0\) and \(\mathbb C\) has no nonzero nilpotents,

\[
 \chi_\ell(a)=\chi_R(a)
\]

for every \(a\in\mathcal B\). Hence every admissible \(\mathcal B\) is
contained in the equalizer. Conversely, the double commutator vanishes on
the equalizer, so it is itself admissible and is the unique largest solution
by inclusion. \(\square\)

This reproduces the complete active-support proof in [S4] and [S8].

### Lemma 3.2 — the algebra and group remove the same phase

Under \(H_{\rm int}\), the restriction of the two support characters to the
Pati--Salam unitary subgroup satisfies

\[
 \chi_\ell=\chi_R
 \quad\Longleftrightarrow\quad
 \eta_\Delta=1.
\]

Therefore the Majorana equalizer and the vector stabilizer are the
associative and group versions of the same one-dimensional phase closure.

#### Proof

Use the adapted gauge of Lemma 2.1. On the bosonic line the phase is

\[
 \eta_\Delta=t(\det A)^{-1}.
\]

Charge conjugation sends the right \(SU(2)\) support to the conjugate
eigenline. Thus, on the unitary slice, one may take

\[
 \chi_\ell=(\det A)^{-1},
 \qquad
 \chi_R=t^{-1}.
\]

Then

\[
 \chi_\ell=\chi_R
 \quad\Longleftrightarrow\quad
 t=\det A
 \quad\Longleftrightarrow\quad
 \eta_\Delta=1.
\]

Choosing the opposite right eigenline complex-conjugates both the displayed
embedding and the equalizer. It leaves the real star-algebra isomorphism
class and the stabilizer subgroup unchanged up to conjugacy. \(\square\)

This is the only point at which the common-support identification is used.
Without it, the two reductions merely have isomorphic output types; they
need not be reductions of the same background field.

### Lemma 3.3 — the same field supplies the active Majorana block

In the transferred generalized Pati--Salam calculus, let

\[
 H_{\dot aI\dot bJ}
 =(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI}.
\]

At

\[
 \Delta_0=w\,e_{R,+}\otimes e_\ell,
\]

the restriction of \(H\) to the active right-neutrino support is

\[
 M_R=(k^R)^*w^2,
\]

and every component with an index outside that support vanishes. Hence

\[
 k^R w\ne0
 \quad\Longrightarrow\quad
 M_R\ne0,
\]

which is precisely the binary activation condition in Lemma 3.1.

#### Proof

The representative has the single nonzero component

\[
 \Delta_{+\ell}=w.
\]

Substitution into the quadratic field dictionary gives

\[
 H_{+\ell,+\ell}
 =(k^R)^*\Delta_{+\ell}\Delta_{+\ell}
 =(k^R)^*w^2,
\]

while every other entry contains a zero component of \(\Delta\). \(\square\)

If the global Wilson background is retained, use the dressed field
\(\widehat\Delta\). Its quadratic carrier is invariant:

\[
 (\chi_2\chi_1)^2=1.
\]

Equivalently, separating the boundary and gauge factors,

\[
 \underbrace{\chi_2^2}_{=\chi_1}
 \underbrace{\chi_1^2}_{=\chi_2}
 =\chi_0.
\]

Thus both the physical condensate and its generalized Majorana square
descend to the fused/trivial boundary character.

## 4. Joint-closure theorem

### Theorem 4.1 — common \(\nu_R/\Delta\) joint closure

Assume:

1. the parent compact group is
   \(\widetilde G_{\rm PS}=SU(4)\times SU(2)_L\times SU(2)_R\);
2. the physical local-field action uses either the product cover or the
   faithful quotient
   \(G_{\rm PS}^{\rm f}=\widetilde G_{\rm PS}/\langle\gamma\rangle\);
3. \(0\ne\Delta\in(\mathbf4,\mathbf1,\mathbf2)\) is decomposable;
4. \(W_\Delta\) is constructed from the two partial supports of this same
   \(\Delta\), or a pre-existing Wilson element is aligned with it by one
   common Pati--Salam conjugation;
5. \(H_{\rm int}\) holds, with \(k^R\ne0\), so that the same nonzero
   \(\Delta\) gives
   \(M_R=(k^R)^*w^2\ne0\) on the charge-conjugate active support.

Then:

#### (a) Wilson/projective stage

\[
 C_{\widetilde G_{\rm PS}}(W_\Delta)
 =\operatorname{Stab}_{\widetilde G_{\rm PS}}([\Delta])
 \cong U(3)\times SU(2)_L\times U(1)_R.
\]

Its Lie algebra is

\[
 \mathfrak{su}(3)_C\oplus\mathfrak{su}(2)_L
 \oplus\mathfrak u(1)_{B-L}\oplus\mathfrak u(1)_{T_{3R}}.
\]

The associated fixed/support algebra is

\[
 \mathcal A_N
 =M_3(\mathbb C)\oplus\mathbb C_\ell
  \oplus\mathbb H_L\oplus\mathbb C_R.
\]

#### (b) Nonzero-vector/Majorana stage

\[
 \operatorname{Stab}(W_\Delta,\Delta)
 =
 C(W_\Delta)\cap\operatorname{Stab}(\Delta)
 =
 \operatorname{Stab}(\Delta).
\]

At Lie-algebra level this is exactly

\[
 \mathfrak{su}(3)_C\oplus\mathfrak{su}(2)_L\oplus\mathfrak u(1)_Y.
\]

The corresponding unique largest first-order algebra is exactly

\[
 \mathcal A_{\rm SM}
 =M_3(\mathbb C)\oplus\mathbb H_L\oplus\mathbb C.
\]

#### (c) Connected and full global groups

Inside the product cover,

\[
 \operatorname{Stab}_{\widetilde G_{\rm PS}}(W_\Delta,\Delta)
 \cong
 \frac{SU(3)_C\times SU(2)_L\times U(1)_Y}{\mathbb Z_3}.
\]

Inside the minimal faithful quotient,

\[
 \operatorname{Stab}_{G_{\rm PS}^{\rm f}}(p(W_\Delta),\Delta)
 \cong
 \frac{SU(3)_C\times SU(2)_L\times U(1)_Y}{\mathbb Z_6}.
\]

The latter is the full stabilizer, not merely its identity component. It is
connected and contains no additional discrete factor.

#### (d) Spectral-algebra global group

After the faithful unimodular action on the inherited one-family module, the
connected unitary gauge group of \(\mathcal A_{\rm SM}\) has the same full
kernel \(\mathbb Z_6\). Hence the group-stabilizer and finite-algebra lanes
close to the same global Standard Model group, not only to the same Lie
algebra.

#### (e) Boundary-dressed global condensate

The bare representative satisfies

\[
 W_\Delta\Delta=\omega\Delta.
\]

Consequently it does not define a constant physical condensate in the
undressed Wilson sector. If, and only if, its boundary coefficient carries
the inverse character \(\chi_2=\chi_1^{-1}\), then

\[
 \widehat\Delta\in L_{\chi_2}\otimes E_\Delta
\]

has trivial combined holonomy and passes the character-level descent
condition for a covariantly constant condensate. Its generalized Majorana
square is trivial as well:

\[
 H(\widehat\Delta)\sim
 (k^R)^*\widehat\Delta^{\,2},
 \qquad
 \chi(H)=\chi_2^2\chi_1^2=\chi_0.
\]

This is a necessary-and-sufficient **character descent** statement. It does
not by itself prove a normalizable mode, boundary regularity, or a stable
solution of the field equations.

#### Proof

Parts (a)--(c) are Lemmas 2.1--2.5. The inclusion

\[
 \operatorname{Stab}(\Delta)\subseteq
 \operatorname{Stab}([\Delta])=C(W_\Delta)
\]

gives the pair-stabilizer identity. Lemmas 3.1 and 3.2 prove that the finite
first-order condition kills precisely the same line phase. Lemma 3.3 proves
that the same rank-one field supplies the nonzero active block in the
generalized quadratic calculus. The exhaustive one-family central-kernel
calculation quoted in [S4] proves part (d). Finally,
\(\chi_2=\chi_1^{-1}\) and the two displayed character products prove
part (e).
\(\square\)

## 5. What the theorem does not prove

### 5.1 Global compatibility requires the inverse boundary character

The Wilson representative acts on the chosen vector by

\[
 W_\Delta\Delta=\omega\Delta,
\]

not by \(\Delta\). It preserves the projective line but not the vector.
Therefore a bare constant covariantly parallel bulk zero mode in this
component does not coexist with the nontrivial holonomy.

At the character level there is an exact repair. Assign the inverse boundary
character \(\chi_2\) to the physical coefficient:

\[
 \widehat\Delta\in L_{\chi_2}\otimes E_\Delta,
 \qquad
 \chi_2(W)=\omega^2.
\]

Then

\[
 W\widehat\Delta=(\omega^2\omega)\widehat\Delta
 =\widehat\Delta.
\]

Its square is also invariant because

\[
 \chi_2^2\chi_1^2=\chi_1\chi_2=\chi_0.
\]

Thus inverse-character dressing is necessary and sufficient for the
constant condensate and its quadratic Majorana carrier to descend through
the Wilson character. What remains unproved is analytic and dynamical:

1. construction of the dressed associated bundle as the physical scalar
   bundle in the chosen orbifold model;
2. existence and normalizability of the dressed zero mode;
3. boundary regularity and matching conditions;
4. stability of a nonzero solution of the field equations.

### 5.2 The \(\mathbb Z_6\) is a quotient kernel, not an extra symmetry

The \(\mathbb Z_6\) in

\[
 (SU(3)\times SU(2)\times U(1))/\mathbb Z_6
\]

acts trivially on the faithful one-family representation. It is not a
residual direct-product discrete gauge group. Likewise, the deck
\(\mathbb Z_3\) labelling the Wilson background is not automatically an
extra factor in the unbroken four-dimensional gauge group. The existing
global analysis explicitly warns that changing Wilson/ADE labels is not a
continuous gauge loop and that the colour \(\mathbb Z_3\) is not the centre
of \(SU(4)\) [S1].

### 5.3 Cover versus faithful quotient remains a line-operator choice

Local fields select the faithful quotient as the minimal group, but they do
not decide whether the ultraviolet theory retains the product cover together
with a diagonal \(\mathbb Z_2\) one-form symmetry. The two choices have the
same Lie algebra and local stabilizer calculation but different genuine line
operators. Source [S1] makes this distinction explicit.

### 5.4 No residual matter parity for this fundamental field

The theorem concerns a fundamental
\((\mathbf4,\mathbf1,\mathbf2)\) rank-one vector. Its full stabilizer is
connected. In particular, there is no additional matter-parity
\(\mathbb Z_2\) left by this field. A conventional
\((\mathbf{10},\mathbf1,\mathbf3)\) Pati--Salam triplet can have different
discrete remnants; that is a different representation and is not covered by
this theorem.

### 5.5 The active Majorana block is quadratic, not an elementary cubic

The transferred parent field is a genuine
\((\mathbf4,\mathbf1,\mathbf2)\) multiplet, but the existing representation
audit shows that a triple product with one such \(\Delta\) contains no
Pati--Salam singlet. The allowed Majorana carrier is quadratic:

\[
 \operatorname{Sym}^2(\mathbf2,\mathbf4)
 =(\mathbf3,\mathbf{10})\oplus(\mathbf1,\mathbf6),
\]

and the transferred calculus contains the composite

\[
 H\sim(k^R)^*\Delta\Delta.
\]

At the rank-one background the quadratic map gives the exact active entry

\[
 M_R=(k^R)^*w^2.
\]

Hence the same \(\Delta\) used in the group lane supplies the Majorana block
used by the equalizer whenever \(k^R,w\ne0\). The remaining input is the
nonzero seed \(k^R\), not a second bosonic field. This still does not derive
a renormalizable linear \(\nu_R\nu_R\Delta\) coupling. See [S2] and [S9].

### 5.6 Activation and vacuum selection remain open/negative

The closed Segre orbit is intrinsic, but the zero field is equally symmetric.
Current index, boundary-equivariance, Hodge/Morita, and tangential-crossing
routes do not force a nonzero Majorana coefficient [S8]. Moreover, the
minimally transferred one-generation spectral scalar potential has a global
minimum with \(\Delta=0\) [S9].

The positive rank-one potential in the minimal matching EFT does select one
gauge orbit with the stabilizer computed here, but its scale and coefficients
are matching inputs; it is not the unmodified transferred spectral
potential [S10].

Accordingly, Theorem 4.1 is an exact **kinematic and interface theorem**, not
a spontaneous-breaking theorem.

### 5.7 Equality of the two actions is not assumed

The transferred spectral scalar polynomial and the relative/matching EFT
have been explicitly classified as different configuration spaces with
different selection logic [S2], [S9]. The common-support hypothesis
identifies only the associated rank-one field and its group action. A claim
that the two actions, Hessians, or path-integral measures coincide would
require a separate matching theorem.

### 5.8 Generation number and flavour are irrelevant to the closure theorem

The group and algebra calculations work for one active line and do not
derive three physical generations, Yukawa matrices, or a Majorana scale.
Tensoring the finite module by a generation space preserves the equalizer
but does not select its dimension [S4].

## 6. Dependency ledger

### Exact inputs already established

1. The Pati--Salam compact product and the one-family chiral carrier.
2. The faithful diagonal \(\mathbb Z_2\) kernel of the retained fields [S1].
3. The order-three Wilson fixed algebra and rank-five centralizer [S4], [S5].
4. The unique closed decomposable Segre orbit and its two partial supports
   [S7], [S8].
5. The unique largest Majorana first-order equalizer [S4], [S8].
6. The full \((\mathbf4,\mathbf1,\mathbf2)\) generalized parent fluctuation
   [S2].
7. The exhaustive \(\mathbb Z_6\) kernel of the faithful one-family Standard
   Model action [S4].

### One explicit interface hypothesis

\[
 \boxed{H_{\rm int}:
 \text{the two lanes use the same charge-conjugate rank-one support and a
 common quadratic Majorana map with }k^R\ne0.}
\]

This includes a same-associated-bundle identification if the spectral and
relative EFT fields were originally introduced on separate configuration
spaces.

### Additional input needed for a global physical vacuum

1. the inverse-character-dressed field
   \(\widehat\Delta\in L_{\chi_2}\otimes E_\Delta\) as the physical scalar
   bundle, if a constant Wilson-sector condensate is claimed;
2. existence and normalizability of its nonzero mode;
3. a nonzero activation/VEV mechanism with \(k^R\ne0\);
4. a dynamical action whose relevant configuration is stable;
5. if a Majorana mass is claimed, the required quadratic carrier/coupling
   and its scale.

### Not needed for the theorem

1. a K3/ALE derivation of the Wilson line;
2. three-generation forcing;
3. numerical Yukawas;
4. the spectral cutoff moments;
5. the electroweak metric-section step.

## 7. Recommended paper-level statement

The strongest safe concise statement is:

> A nonzero decomposable
> \((\mathbf4,\mathbf1,\mathbf2)\) Pati--Salam field determines two
> rank-one partial supports. Their order-three Wilson representative fixes
> the rank-five projective stabilizer and the algebra
> \(M_3(\mathbb C)\oplus\mathbb C_\ell\oplus\mathbb H_L\oplus\mathbb C_R\).
> The nonzero vector removes the residual line phase. In the generalized
> parent calculus the same field gives
> \(M_R=(k^R)^*w^2\) on its charge-conjugate support, and the finite
> first-order condition removes the same phase. The resulting Lie algebra is the
> Standard Model Lie algebra; the stabilizer is
> \((SU(3)\times SU(2)\times U(1))/\mathbb Z_3\) in the Pati--Salam product
> cover and
> \((SU(3)\times SU(2)\times U(1))/\mathbb Z_6\) in the minimal faithful
> Pati--Salam quotient. This is an exact common-support theorem conditional
> on the explicitly stated charge-conjugate field identification and
> nonzero activation. Since \(W\Delta=\omega\Delta\), a constant
> Wilson-sector condensate additionally requires the inverse boundary
> character \(\chi_2\); the dressed field and its quadratic square then have
> trivial combined character. This character descent is not by itself a
> proof of a normalizable mode or of dynamical vacuum selection.

## 8. Exact source ledger

**[S1] Global Pati--Salam quotient and centre conventions**

- `../GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md:15-65`:
  complete central-kernel calculation and
  \(G_{\rm PS}^{\rm f}=(SU(4)\times SU(2)_L\times SU(2)_R)/\mathbb Z_2\).
- `../GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md:180-209`:
  Wilson/ADE sector labels, and the warning that colour \(\mathbb Z_3\) is
  not the centre of \(SU(4)\).

**[S2] Parent field and representation embedding**

- `../PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md:15-35`:
  represented parent algebra, module, and real structure.
- `../PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md:69-83`:
  complete complex \((2_R,1_L,4)\) Majorana fluctuation and its pointed
  neutrino component.
- `../PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md:98-128`:
  exact transfer and the separation from the relative-EFT configuration
  space.
- `../PARENT_PATI_SALAM_SPECTRAL_EQUIVALENCE_v94.md:142-165`:
  absence of an elementary Majorana cubic and the quadratic carrier.

**[S3] Metric-bundle bosonic \(\nu\)-field**

- `../sm_from_lorentzian_metrics_standalone_clean.tex:20664-20681`:
  scalar \(\nu\in\Gamma(S_F^+)\) in the \(\mathbf{16}\).
- `../sm_from_lorentzian_metrics_standalone_clean.tex:22431-22443`:
  the monolith's \(\nu_R\)-VEV field content and claimed rank reduction.

**[S4] Wilson fixed algebra, equalizer, hypercharge, and global kernel**

- `../SM_SPECTRAL_ALGEBRA_RECOVERY_v94.md:116-191`:
  exact Wilson fixed algebra and rank-five zero-mode symmetry.
- `../SM_SPECTRAL_ALGEBRA_RECOVERY_v94.md:193-321`:
  complete active-support first-order equalizer proof.
- `../SM_SPECTRAL_ALGEBRA_RECOVERY_v94.md:323-385`:
  explicit embedding and hypercharge.
- `../SM_SPECTRAL_ALGEBRA_RECOVERY_v94.md:387-412`:
  exhaustive global \(\mathbb Z_6\) kernel.
- `../SM_SPECTRAL_ALGEBRA_RECOVERY_v94.md:224-226`:
  conjugate right-eigenline convention.

**[S5] Existing Wilson centralizer and its rank-five correction**

- `../sm_from_lorentzian_metrics_standalone_clean.tex:7123-7167`:
  Wilson matrix and proof that its actual centralizer has two \(U(1)\)
  factors and needs a further \(\nu_R\) step.
- `../WILSON_INTRINSIC_FORCING_GATE_v94.md:139-181`:
  reconstruction of the Wilson representative from the two rank-one
  projectors.

**[S6] Existing nonzero-vector stabilizer**

- `../MAJORANA_VACUUM_BREAKING_BRIDGE_v94.md:44-87`:
  projective-line versus nonzero-vector orbit dimensions and the connected
  Standard Model stabilizer.

**[S7] Segre partial supports**

- `../INTRINSIC_MAJORANA_LINE_GATE_v94.md:25-54`:
  \((\bar4,1,2)\) carrier and decomposable orbit.
- `../INTRINSIC_MAJORANA_LINE_GATE_v94.md:93-147`:
  partial-support projectors and their commutants.
- `../INTRINSIC_MAJORANA_LINE_GATE_v94.md:149-187`:
  Wilson-free equalizer chain.

**[S8] Basis-independent orbit/equalizer and activation obstruction**

- `../Y14_CANONICAL_SM_ALGEBRA_THREE_GATE_v94.md:127-256`:
  unique closed Segre orbit and the nonzero-activation distinction.
- `../Y14_CANONICAL_SM_ALGEBRA_THREE_GATE_v94.md:258-343`:
  basis-independent maximal equalizer.
- `../Y14_CANONICAL_SM_ALGEBRA_THREE_GATE_v94.md:384-422`:
  no complex-linear equivariant
  \((\bar4,1,2)\to(4,1,2)\) activation map and the negative activation
  status.

**[S9] Transferred scalar field and dynamical obstruction**

- `../Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:3-31`:
  exact transferred field content and global \(\Delta=0\) obstruction.
- `../Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:33-65`:
  field dictionary and
  \(H_{\dot aI\dot bJ}=(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI}\).
- `../Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:106-112`:
  the aligned decomposable representative
  \(\Delta_{\dot aJ}=w\delta_{\dot a1}\delta_{J1}\).

**[S10] Constructed rank-one matching EFT**

- `../M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:7-73`:
  \(\Delta\in(4,1,2)\), positive rank-one selector, exact stabilizer, and
  matching-input status.
- `../M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:118-156`:
  singular-value proof, hypercharge stabilizer, and gauge matching.

**[S11] Inverse primitive boundary characters**

- `../I3_BOUNDARY_CHARACTER_GLUE_v94.md:72-92`:
  the primitive Wilson flat line, its inverse, the fused
  \(\mathbb Z_3\) character, and uniqueness up to inversion/conjugation.
- `../I3_BOUNDARY_CHARACTER_GLUE_v94.md:96-110`:
  classification of the two primitive flat boundary lines.

## Final verdict

\[
 \boxed{
 \begin{gathered}
 \text{same projective support: exact Wilson/fixed-algebra match},\\
 \text{same nonzero phase closure: exact group/equalizer match},\\
 \text{Lie algebra: exactly SM},\\
 \text{cover global group: }(SU(3)\times SU(2)\times U(1))/\mathbb Z_3,\\
 \text{faithful full global group: }(SU(3)\times SU(2)\times U(1))/\mathbb Z_6,\\
 \text{field identity: conditional on explicit charge-conjugate support
 interface},\\
 \text{constant Wilson condensate: requires inverse character }\chi_2,\\
 \text{active block: }M_R=(k^R)^*w^2,\\
 \text{normalizable mode and dynamical activation: not proved}.
 \end{gathered}}
\]
