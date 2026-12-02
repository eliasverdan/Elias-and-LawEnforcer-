# Intrinsic-forcing gate for the order-three Wilson reduction

## Outcome

The full Wilson element

\[
 W=\left(
 \operatorname{diag}(\omega,\omega,\omega,1),
 1,
 \operatorname{diag}(\omega,\omega^2)
 \right)
\]

is **conditionally unique**, but it is not selected by the unpointed
(Y^{14}) Cartan--Clifford algebra alone.

The distinction is exact:

1. given a (\mathbb Z_3) holonomy and the requirement that its commutant have
   the Standard Model nonabelian factors, the conjugacy class is unique up to
   generator conjugation and (L\leftrightarrow R);
2. given the colour (A_2\subset E_8) identification, its (SU(4)) component
   is the canonical generator of (Z(SU(3)_C));
3. neither the colour (3+1) projector nor the noncentral complex direction
   in (\mathbb H_R) is distinguished by the abstract unpointed algebra.

Thus Gate 2 does not close as an unconditional derivation.  It yields a useful
no-go and identifies precisely the missing datum: a distinguished decomposable
line, or equivalently its colour/lepton and right-doublet projectors.

## 1. Classification and conditional uniqueness

An order-three element of (SU(4)) is conjugate to a diagonal matrix with
entries in ({1,\omega,\omega^2}) and product one.  There are five conjugacy
classes.  Exactly two nontrivial classes have a (3+1) eigenvalue splitting:

\[
 (1,\omega,\omega,\omega),
 \qquad
 (1,\omega^2,\omega^2,\omega^2).
\]

They are exchanged by relabelling the generator of (\mathbb Z_3), and their
commutant is

\[
 S(U(3)\times U(1)).
\]

The nontrivial order-three conjugacy class in (SU(2)) is unique:

\[
 \operatorname{diag}(\omega,\omega^2),
\]

with commutant (U(1)).  Consequently, after requiring that (SU(2)_L) be
preserved and (SU(2)_R) be reduced to its Cartan, one obtains uniquely

\[
 W_L=1,qquad W_R=\operatorname{diag}(\omega,\omega^2).
\]

This proves uniqueness **given the desired commutant**.  It does not explain
why geometry selects that commutant.

Indeed (\mathbb Z_3) alone permits four inequivalent L/R patterns:

\[
 (1,1),\quad(C,1),\quad(1,C),\quad(C,C),
 \qquad C=\operatorname{diag}(\omega,\omega^2).
\]

Spacetime orientation can distinguish the labels (L) and (R), but it does
not by itself say why exactly the right factor carries the nontrivial class.

## 2. Naturality no-go theorem

### Theorem 2.1

There is no inner-automorphism-natural rule which selects the desired Wilson
element from the unpointed real star algebra

\[
 \mathcal A_{\rm PS}=M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R.
\]

### Proof

Suppose a rule assigns (W_4\in M_4(\mathbb C)) using only the unpointed
algebra and is natural under its inner automorphisms.  Then

\[
 uW_4u^{-1}=W_4
 \qquad\text{for every }u\in U(4).
\]

Hence (W_4) lies in the centre of (M_4(\mathbb C)), so it is scalar.  The
desired element has two distinct eigenvalues with multiplicities (3+1) and
is not scalar.  It therefore cannot be selected by such a rule.

Likewise, an element of (\mathbb H_R) fixed by every inner automorphism lies
in (Z(\mathbb H)=\mathbb R).  The desired (W_R) determines a noncentral
complex slice (\mathbb C\subset\mathbb H_R), so it also cannot be selected
without additional pointed data.  This proves the claim.

The theorem is not a failure of imagination about potentials.  It is a
symmetry obstruction: before a vacuum or projector is selected, all colour
lines in (\mathbb C^4) and all complex directions in (\mathbb H_R) are
equivalent under the internal automorphism group.

## 3. Exact status of the colour-cap route

SC117 proves the following conditional statement.  If colour (SU(3)_C) is
identified with the (SU(3)) factor in

\[
 E_8\supset(E_6\times SU(3))/\mathbb Z_3,
\]

then the diagonal glue centre is (Z(SU(3)_C)=\mathbb Z_3), and its embedding
in Pati--Salam (SU(4)), under (4=3_C\oplus1_\ell), is exactly

\[
 W_4=\operatorname{diag}(\omega,\omega,\omega,1).
\]

This is a genuine canonical determination **after** the colour-cap
identification is supplied.  Existing v94 audits also show that the
identification is not derived within the present architecture: the metric
fibre and K3/ADE completion are separate geometries, and the determinant
disfavours rather than selects the enhanced locus.  It is uniqueness-reduced
to the observed colour and three-generation spectrum, not obtained from the
bare (Y^{14}) bundle.

Moreover, this argument fixes only (W_4).  SC117 explicitly leaves the
(SU(2)_R), hypercharge, and (L/R) data separate.

## 4. A stronger route that makes the Wilson element unnecessary

The fixed algebra depends only on the eigenspace projectors of (W), not on
the numerical choice of a primitive cube root.  Let

\[
 P_\ell:\mathbb C^4\to\mathbb C^4,
 \qquad
 P_R:\mathbb C^2_R\to\mathbb C^2_R
\]

be rank-one projectors.  Then

\[
 \operatorname{Cent}_{M_4(\mathbb C)}(P_\ell)
 \cong M_3(\mathbb C)\oplus\mathbb C_\ell,
\]

and the stabilizer of (P_R) in (\mathbb H_R) is a complex slice
(\mathbb C_R\).  Leaving (\mathbb H_L) intact gives directly

\[
 \mathcal A_P
 =M_3(\mathbb C)\oplus\mathbb C_\ell
  \oplus\mathbb H_L\oplus\mathbb C_R.
\]

If (P_\ell) and (P_R) arise as the two partial supports of a geometrically
distinguished decomposable line

\[
 L_N\subset S_6^-\otimes S_4^-,
\]

then the entire first reduction is intrinsic and no Wilson order is needed.
The order-three element becomes one topological representative of the same
projector data:

\[
 W_4=\omega(1-P_\ell)+P_\ell,
 \qquad
 W_R=\omega P_R+\omega^2(1-P_R).
\]

This is the promising strengthening route.  It transfers the real burden to
Gate 3: can the (Y^{14}) real/chiral geometry distinguish (L_N) and its
Majorana pairing without first naming it (\nu_R)?

## 5. Verdict

\[
 \boxed{
 \begin{gathered}
 \text{Wilson fixed-point calculation: exact},\\
 \text{Wilson conjugacy class: conditionally unique},\\
 \text{intrinsic Wilson selection from unpointed }Y^{14}:\text{ impossible},\\
 \text{projector/Majorana replacement: viable and stronger}.
 \end{gathered}}
\]

The verification `scripts/285_wilson_intrinsic_forcing_audit.py` enumerates the
order-three classes, their centralizer dimensions, the four L/R patterns, and
the naturality obstruction.
