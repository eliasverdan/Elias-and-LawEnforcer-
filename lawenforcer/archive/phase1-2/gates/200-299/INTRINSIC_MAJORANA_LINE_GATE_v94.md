# Intrinsic Majorana-line gate

## Outcome

The \(Y^{14}\) Cartan--spin data identify the right-handed Pati--Salam sector
\(\mathcal R=(\bar 4,1,2)\). They cannot distinguish a representative line
inside a compact Pati--Salam orbit, but SC299 shows that they *do*
intrinsically distinguish the decomposable orbit type: it is the unique
closed orbit of \(SL_4(\mathbb C)\times SL_2(\mathbb C)\) in
\(\mathbb P(\bar4\otimes2)\), and the unique Schmidt stratum maximizing the
surviving factorwise algebra.

There is nevertheless a stronger conditional theorem than the Wilson route:

> Given a nonzero Majorana activation on the intrinsic closed orbit, its
> two partial support projectors canonically produce the Pati--Salam-to-SM
> associative-algebra reduction, with no Wilson topology and no primitive cube
> root.  The finite first-order condition then produces
> \(\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)\).

Thus no pointed representative is needed for the abstract algebra:
representatives give conjugate embeddings. The residual input is only whether
the Majorana channel is activated with nonzero amplitude.

## 1. Why chirality and reality do not select the line

The Cartan decomposition and internal chirality split one particle family as

\[
 \mathcal H_P=(4,2,1)\oplus(\bar4,1,2).
\]

This canonically distinguishes the two eight-dimensional chiral sectors.  It
does not distinguish a ray in \(\mathcal R=\bar4\otimes2\).

A decomposable ray has the form

\[
 [u\otimes v]\in\mathbb P(\bar4\otimes2),
 \qquad [u]\in\mathbb{CP}^3,\quad[v]\in\mathbb{CP}^1.
\]

The space of such rays is \(\mathbb{CP}^3\times\mathbb{CP}^1\).
The group \(SU(4)\times SU(2)_R\) acts transitively on this space.  All
candidate decomposable lines are equivalent before symmetry breaking; there
is no invariant way to name one.  The real structure \(J\) associates to
every line its charge-conjugate line but does not select the original line.

This no-point theorem is compatible with an intrinsic orbit theorem.
Identifying \(\bar4\otimes2\) with \(4\times2\) matrices, the decomposable
locus is the common zero set of the \(2\times2\) minors. It is the unique
closed orbit of the complexified group; every rank-two orbit has it in its
closure. The representation therefore names the orbit without naming a
point.

## 2. No invariant Majorana-bilinear theorem

### Theorem 2.1

The right particle module \(\mathcal R=(\bar4,2)\) admits no nonzero
Pati--Salam-invariant complex scalar bilinear, symmetric or antisymmetric.

### Proof

For complex vector spaces \(A,B\),

\[
 \operatorname{Sym}^2(A\otimes B)
 \cong
 (\operatorname{Sym}^2A\otimes\operatorname{Sym}^2B)
 \oplus
 (\Lambda^2A\otimes\Lambda^2B).
\]

Taking \(A=\bar4\) and \(B=2\) gives

\[
 \operatorname{Sym}^2(\bar4\otimes2)
 =(\overline{10},3)\oplus(6,1).
\]

Neither summand is \((1,1)\).  Similarly,

\[
 \Lambda^2(\bar4\otimes2)
 =(6,3)\oplus(\overline{10},1),
\]

which also contains no singlet.  Hence \(\mathcal R\otimes\mathcal R\) has no
scalar invariant.  A nonzero Majorana pairing must break the Pati--Salam
symmetry and select a direction.

## 3. Partial-support theorem

Let \(L_N=\mathbb C(u\otimes v)\subset\bar4\otimes2\) be a nonzero
decomposable line.  Normalize \(u\) and \(v\), and define

\[
 P_\ell=|u\rangle\langle u|,
 \qquad
 P_R=|v\rangle\langle v|.
\]

These projectors are the two partial supports of the rank-one density
projector on \(L_N\) and are independent of the phase of its generator.

### Theorem 3.1

\[
 \begin{aligned}
 \operatorname{Cent}_{M_4(\mathbb C)}(P_\ell)
   &\cong M_3(\mathbb C)\oplus\mathbb C_\ell,\\
 \operatorname{Cent}_{\mathbb H_R}(P_R)
   &\cong\mathbb C_R.
 \end{aligned}
\]

Leaving the opposite quaternionic ideal intact gives

\[
 \mathcal A_N
 =M_3(\mathbb C)\oplus\mathbb C_\ell
  \oplus\mathbb H_L\oplus\mathbb C_R.
\]

### Proof

Choose bases with \(u=e_4\) and \(v=e_1\).  A matrix commutes with
\(P_\ell=\operatorname{diag}(0,0,0,1)\) precisely when its off-diagonal
\(3\times1\) and \(1\times3\) blocks vanish.  The remaining algebra is
\(M_3(\mathbb C)\oplus\mathbb C\).

Represent a quaternion by

\[
 q(\alpha,\beta)=
 \begin{pmatrix}
 \alpha&\beta\\-\bar\beta&\bar\alpha
 \end{pmatrix}.
\]

Commutation with \(P_R=\operatorname{diag}(1,0)\) forces \(\beta=0\), leaving
the complex slice

\[
 \{\operatorname{diag}(z,\bar z):z\in\mathbb C\}.
\]

## 4. First-order equalizer and Wilson-free recovery

Let the rank-one Majorana operator pair \(L_N\) with \(JL_N\).  On this active
two-dimensional support,

\[
 \pi(a)=\operatorname{diag}(z_R(a),z_\ell(a)),
 \qquad
 \pi^o(b)=\operatorname{diag}(z_\ell(b),z_R(b)).
\]

For a nonzero Majorana coefficient, the first-order commutator is
proportional to

\[
 (z_\ell(a)-z_R(a))(z_R(b)-z_\ell(b)).
\]

Taking \(b=a\) shows that the unique maximal real star-subalgebra satisfying
the condition is the equalizer \(z_\ell=z_R\).  Consequently,

\[
 \boxed{
 \mathcal A_{\rm SM}
 \cong M_3(\mathbb C)\oplus\mathbb H_L\oplus\mathbb C
 \cong\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C).}
\]

The whole reduction is

\[
 \mathcal A_{\rm PS}
 \xrightarrow{\;\text{partial supports of }L_N\;}
 \mathcal A_N
 \xrightarrow{\;D_M\text{ first order}\;}
 \mathcal A_{\rm SM},
\]

independent of the existence or order of a Wilson holonomy.

## 5. Status of the existing orbifold construction

The orbifold parity prescription contains precisely the same pointed data:

\[
 P_4=\operatorname{diag}(-1,-1,-1,+1),
 \qquad
 P_R=\operatorname{diag}(+1,-1).
\]

Their positive eigenspaces select the lepton line and one right-doublet line,
whose tensor product is the line called \(\nu_R\).  Reproducing the parity
table verifies the consequences of this choice; it does not derive the two
parity operators from unpointed Cartan geometry.

## 6. What the result now means

There are two honest levels of claim:

1. **Unconditional algebraic-geometric core.**  The ordered \(6+4\) Cartan
   split gives
   \(M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R\).
2. **Pointed Majorana theorem.**  A decomposable rank-one Majorana block on the
   inherited chiral real module forces
   \(\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)\) through its support and
   the first-order condition.

Bare \(Y^{14}\) geometry now selects the decomposable orbit type but cannot
force a nonzero coefficient by an equivariant algebraic rule. This binary
activation is the single residual input in the Wilson-free route. It is much
cleaner than separately inputting colour, a Wilson conjugacy class, a right
complex slice, a particular line, and the equality of two \(U(1)\) factors.

The verification in scripts/286_intrinsic_majorana_line_audit.py checks the
homogeneous orbit, representation decompositions, partial-support commutants,
and real dimensions of the equalizer.

The strengthening audits

    python scripts/299_majorana_closed_orbit_selector.py
    python scripts/300_basis_independent_majorana_equalizer.py

return \(21\) and \(18\) passes with no failures.
