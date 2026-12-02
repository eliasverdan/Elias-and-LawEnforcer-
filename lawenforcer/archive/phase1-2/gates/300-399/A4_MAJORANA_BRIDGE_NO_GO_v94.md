# The (A_4;3_s) Majorana bridge: common-channel no-go and completion criterion

## Executive result

The missing theorem cannot be proved from the boundary/ALE relative operator
currently used in the flavour ledger.  In fact, that operator obeys an exact
no-go theorem.

The local orientation-dependent Schur block has the common-channel form

\[
 C(n)=(n_a\sigma_a)U,
 \qquad n\in\mathbb R^3,
 \]

with one Schur map (U), independent of the orientation index (a).  The
Clifford relation gives

\[
 C(n)^*C(n)=|n|^2U^*U.
\]

Consequently its symmetric quadratic coefficient in orientation space is
exactly (delta_{ab}U^*U).  It has no trace-free symmetric component and
therefore cannot produce the (A_4;3_s) generation tensor

\[
 C_{0L}=E_{01}+E_{10}+E_{02}+E_{20}.
\]

There is a second, independent obstruction.  Even if a raw projector
(nn^T) is postulated before the determinant trace, full (A_4)-invariant
averaging gives

\[
 \frac1{12}\sum_{R\in A_4}Rnn^TR^T=\frac{|n|^2}{3}I_3,
\]

whose projection onto (C_{0L}) is zero.

Thus the present construction gives

\[
 z=0,
 \]

where (zC_{0L}) is the desired Majorana bridge.  For the direct-neutrino
interpretation of the ledger solar angle, the required value is instead

\[
 \frac{z}{y-x}
 =
 \frac{\tan(2\theta_{12})}{2\sqrt2}
 =0.843318637444\ldots,
 \qquad
 \sin^2\theta_{12}=\frac{e^{-1/12}}3.
\]

The result is therefore a theorem-level obstruction, not merely an
unfinished coefficient calculation.

The exact audit is
`scripts/305_a4_majorana_bridge_no_go.py` (39/39 PASS).

## 1. Representation-theoretic setup

Let (V\simeq\mathbb R^3) be the real tetrahedral representation of (A_4).
In the regular-generation basis ((q=0,q=1,q=2)), real symmetric generation
tensors decompose as

\[
 \operatorname{Sym}^2(V)
 =
 \mathbf1\oplus\mathbf2\oplus\mathbf3_s.
\]

In the signed-permutation realization used by the existing scripts:

- (mathbf1) is spanned by (I_3);
- (mathbf2) is the trace-free diagonal plane;
- (mathbf3_s) is the off-diagonal symmetric space.

Write

\[
 B_0=E_{12}+E_{21},\qquad
 B_1=E_{02}+E_{20},\qquad
 B_2=E_{01}+E_{10}.
\]

Then

\[
 F:V\longrightarrow\mathbf3_s,
 \qquad
 F(v)=v_0B_0+v_1B_1+v_2B_2
\]

is (A_4)-equivariant:

\[
 F(Rv)=RF(v)R^T.
\]

The exact intertwiner calculation gives

\[
 \dim\operatorname{Hom}_{A_4}(V,\mathbf3_s)=1.
\]

Hence (F) is unique up to one overall scalar.  In particular,

\[
 F(0,1,1)=C_{0L}.
\]

The Galois involution (1\leftrightarrow2) exchanges (B_1) and (B_2).
It therefore selects the even line (v_1=v_2), on which (C_{0L}) is the
minimal nonzero (q=0)-to-light bridge.

This establishes the shape of the missing operator.  It does not establish
that the relative Dirac operator supplies a nonzero source (v), nor does it
fix the overall coefficient.

## 2. Clifford-square no-go theorem

### Theorem 1

Let (sigma_a) be Pauli matrices and let (U) be any fixed Schur-channel
map for which

\[
 C(n)=(n_a\sigma_a)U.
\]

Then the trace-free symmetric orientation coefficient of (C(n)^*C(n))
vanishes identically.

### Proof

The Pauli matrices obey

\[
 \sigma_a\sigma_b+\sigma_b\sigma_a=2\delta_{ab}I_2.
\]

Therefore

\[
 \begin{aligned}
 C(n)^*C(n)
 &=n_an_bU^*\sigma_a\sigma_bU\\
 &=\frac12n_an_bU^*(\sigma_a\sigma_b+\sigma_b\sigma_a)U\\
 &=|n|^2U^*U.
 \end{aligned}
\]

Equivalently, the symmetric coefficient tensor is

\[
 K_{(ab)}=\delta_{ab}U^*U.
\]

Subtracting its orientation trace gives zero.  Hence neither the diagonal
doublet nor the off-diagonal (mathbf3_s) occurs.  (square)

### Corollary 1

Changing the primitive orientation (n) cannot induce any generation-space
matrix element.  Any off-diagonal generation tensor already present in
(U^*U) was input through (U); it was not constructed from the (A_4)
orientation.

### Correction to the earlier block description

The statement in the older determinant-block ledger that
(C(n)^*C(n)) “contains (nn^T)” is not true for the displayed
common-channel Pauli operator.  The outer product (nn^T) can be retained as
an external coefficient-space moment, but it is not the value of the
Clifford square.  The script in that ledger itself computes

\[
 (n\cdot\sigma)^*(n\cdot\sigma)=I_2,
\]

which is precisely Theorem 1.

The orbit weight (1/12) may still be a valid quotient-measure statement.
It does not, by itself, produce a non-scalar Majorana tensor.

## 3. Invariant-average no-go theorem

### Theorem 2

Let (Q\in\operatorname{Sym}^2(V)).  Its invariant (A_4) average is

\[
 \mathcal A(Q)
 =
 \frac1{12}\sum_{R\in A_4}RQR^T
 =
 \frac{\operatorname{tr}Q}{3}I_3.
\]

In particular,

\[
 \Pi_{\mathbf3_s}\mathcal A(Q)=0,
 \qquad
 \langle C_{0L},\mathcal A(Q)\rangle_F=0.
\]

### Proof

The average commutes with the irreducible real triplet representation.  Its
image is therefore the one-dimensional invariant subspace in
(operatorname{Sym}^2(V)), spanned by (I_3).  Trace preservation fixes the
displayed coefficient.  Since (C_{0L}) is trace-free, its Frobenius pairing
with the average vanishes.  (square)

For (Q=nn^T) and (|n|=1), this is the familiar second moment
(I_3/3).  That second moment is useful as a scalar normalization or row
factor, but it cannot orient a Majorana eigenvector.

## 4. Why the “symmetric direction” does not close the theorem

The vector

\[
 n_\triangle=\frac{(1,1,1)}{\sqrt3}
\]

is not invariant under (A_4).  Its orbit has four elements.  It is fixed by
a residual (\mathbb Z_3) subgroup, and choosing it is a vacuum-orientation
choice.  Its full orbit-projector average is again (I_3/3).

The earlier conditional solar script performs two valid but conditional
calculations:

1. a tri-bimaximal Majorana texture, inserted in the usual (A_4) form, has
   (sin^2\theta_{12}=1/3);
2. multiplying that observable by (e^{-1/12}) gives the quoted numerical
   value.

It does not derive the tri-bimaximal texture from (C(n)^*C(n)).  Its scan
also correctly shows that an arbitrary rank-one lifting direction leaves the
solar angle unpinned.  The phrase “(A_4)-symmetric direction” should
therefore be read as “a residual-subgroup direction chosen in an (A_4)
triplet,” not as a full (A_4)-invariant vector.

## 5. The bridge/gap coefficient theorem

Use the basis

\[
 |0\rangle,\qquad
 |+\rangle=\frac{|1\rangle+|2\rangle}{\sqrt2},\qquad
 |-\rangle=\frac{|1\rangle-|2\rangle}{\sqrt2}.
\]

Then

\[
 C_{0L}
 \longmapsto
 \begin{pmatrix}
 0&\sqrt2&0\\
 \sqrt2&0&0\\
 0&0&0
 \end{pmatrix}.
\]

If the diagonal (0,+) entries are (x,y), the block

\[
 \begin{pmatrix}
 x&\sqrt2z\\
 \sqrt2z&y
 \end{pmatrix}
\]

obeys

\[
 \tan2\theta=\frac{2\sqrt2z}{y-x}.
\]

For

\[
 \sin^2\theta=\frac{e^{-1/12}}3,
\]

the required ratio is

\[
 \boxed{
 \frac{z}{y-x}=0.843318637444\ldots
 }.
\]

The current invariant scalar gives (z=0).  Taking (y-x=0) does not evade
the result: it restores a degeneracy and makes the eigenvector angle
undetermined rather than predicted.

This ratio is a direct-neutrino-basis diagnostic.  A physical PMNS theorem
must subsequently diagonalize the charged-lepton operator and extract the
standard angles from (U_e^*U_\nu).

## 6. Why (A_4) cannot fix the missing normalization

The most general real (A_4)-equivariant linear operation on symmetric
generation tensors acts independently on the three irreducible summands:

\[
 L(Q)=g_1\Pi_{\mathbf1}Q
      +g_2\Pi_{\mathbf2}Q
      +g_3\Pi_{\mathbf3_s}Q.
\]

The three reduced coefficients (g_1,g_2,g_3) are independent.  In
particular, (A_4) covariance is preserved for every value of
(g_3/g_1) and (g_3/g_2).  The diagonal isolated-versus-pair Majorana gap
lives in the (mathbf1\oplus\mathbf2) sector, whereas the bridge lives in
(mathbf3_s).  Symmetry therefore cannot relate their coefficients.

This is the exact reason that uniqueness of the intertwiner does not imply a
prediction of the solar angle.  The tensor shape is unique up to scale; the
scale is precisely the needed physical datum.

## 7. Minimal completion criterion

The missing theorem can be completed only if the (Y^{14}) construction
supplies all of the following.

1. **A nonzero covariant orientation source.**  The full tangential or
   boundary/ALE relative operator must contain an anisotropic triplet channel,
   rather than only the common map (U).  Schematically this could appear as

   \[
   C(n)=\sum_a n_a\sigma_aU_a,
   \]

   with a nonzero trace-free symmetric channel Gram tensor.  The maps (U_a)
   must be derived from the operator, not selected to fit the answer.

2. **Survival under the physical quotient.**  The triplet must remain as a
   covariant spurion or a canonically selected boundary/vacuum orientation.
   A full invariant (A_4) trace removes it.  If a residual subgroup is used,
   the boundary condition or vacuum-selection principle must be independently
   derived.

3. **The orientation-to-generation intertwiner.**  The induced triplet must
   enter the regular-generation coefficient module through (F).  This part
   is now fixed uniquely up to scale by (A_4).

4. **A reduced-coefficient identity.**  The same normalized operator
   calculation must give both

   \[
   z=\frac{\langle C_{0L},M_R^{\rm eff}\rangle_F}
           {\langle C_{0L},C_{0L}\rangle_F}
   \]

   and the gap (y-x), and prove their ratio without a fitted coefficient.
   (A_4) alone cannot do this.

5. **Full lepton diagonalization.**  The resulting (M_R), (m_D), and
   charged-lepton matrix must be combined before a physical PMNS claim is
   made.

For a Galois-even source (v=(v_0,t,t)) with induced coefficient (g_3),
the bridge coefficient is (z=g_3t).  The direct-neutrino solar target is
therefore the sharp scalar gate

\[
 \boxed{
 \frac{g_3t}{y-x}=0.843318637444\ldots
 }.
\]

This equation is the appropriate endpoint of the next operator calculation;
it must emerge from independently defined geometric quantities on both sides.

## 8. Adjudication

The attempted derivation has produced a useful negative theorem:

\[
 \boxed{
 \text{common Pauli/Schur channel}
 +\text{ invariant }A_4\text{ averaging}
 \;\Longrightarrow\;
 z=0.
 }
\]

Accordingly:

- the (A_4) scalar factor (1/3) remains a valid group-moment result;
- it is not an operator derivation of the solar eigenvector;
- (C_{0L}) is the unique minimal Galois-even bridge direction up to scale;
- the current boundary/ALE operator does not generate it;
- an anisotropic covariant channel plus an independent coefficient identity
  would be a genuinely new geometric result, not a repackaging of the existing
  scalar moment.

The solar number should remain labelled conditional until those completion
conditions are met.

## 9. Pointed-McKay refinement

SC306 identifies a route around the *direction* part of this no-go which does
not alter the Clifford-square calculation. The three generation labels are
objects of a pointed fusion ring: \(q=0\) is the tensor unit and must be fixed
by every unital automorphism. The physical tip symmetry is therefore the
Galois exchange \(1\leftrightarrow2\), under which
\((0,1,1)\) and \(C_{0L}\) survive.

The exact charged \(T^*\) maps on the two conjugate supports are nonzero,
rank one, and have identical profile quadratic forms. Hence the bridge
direction and paired support are intrinsic to the pointed boundary data.

This does not contradict the common-channel no-go: \(C_{0L}\) now comes from
pointed fusion data rather than \(C(n)^*C(n)\). Its reduced Majorana
coefficient and its ratio to the diagonal gap remain uncomputed. See
POINTED_MCKAY_MAJORANA_BRIDGE_COMPLETION_v94.md.
