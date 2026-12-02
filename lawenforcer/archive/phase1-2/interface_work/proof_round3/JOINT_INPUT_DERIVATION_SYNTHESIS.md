# Proof round 3: derivation of the two remaining inputs

## Executive result

The two inputs do not have the same endpoint.

\[
\boxed{
\begin{gathered}
\text{bulk dressed-\(\Delta\) realization: constructed},\\
\text{complete physical \(V_{16}\) atom: derived},\\
\text{auxiliary-to-physical realization/product: not derived},\\
\text{simultaneous regular three-sector particle selection: not derivable
from current data}.
\end{gathered}}
\]

The first input is closed as an existence theorem.  Starting from the
already-derived inverse-character line \(L_2\), the explicit
colour-preserving Pati--Salam cocharacter

\[
 \lambda(z)=
 \left(
 \operatorname{diag}(z^{-1},z^{-1},z^{-1},z^3),
 1,
 \operatorname{diag}(z^{-4},z^4)
 \right)
\]

satisfies

\[
 \lambda(\omega^2)=W_\Delta
\]

and acts on the selected \(\Delta\) ray with weight \(-1\).  It constructs

\[
 j:L_2^*\hookrightarrow E_\Delta^W,\qquad
 j^*A_{\rm PS}=A_2^*.
\]

Hence

\[
 \widehat\Delta=w\,\operatorname{id}_{L_2}
\]

is a global parallel rank-one field and solves the positive matched
\(\Delta\) equation.

The second input reduces but does not close.  The monolith fixes \(V_{16}\)
as the complete vertical carrier of one physical chiral multiplicity and
fixes the Lorentzian horizontal symbol

\[
 \sigma(D_X)(\xi)=c_X(\xi)\otimes1_{V_{16}}.
\]

Conditional on a realization map that preserves the full vertical
Clifford/\(\operatorname{Spin}(10)\) module, an auxiliary coefficient can be
attached to a complete physical \(V_{16}\) atom.  But the APS result proves
only index one,

\[
 \dim\ker D^+_{W,a}
 =1+\dim\operatorname{coker}D^+_{W,a},
\]

not a canonical kernel line.  Moreover \(D_{W,a}\) lives on the auxiliary
K3 completion \(W\), not physical Lorentzian spacetime.  Thus
\(D_{W,a}\otimes1_{V_{16}}\) remains a formal spectator Fredholm product,
not a derived physical operator.

What also remains unforced is the separate physical selection rule choosing

\[
 K_0\oplus K_1\oplus K_2
\]

rather than one sector or another multiplicity vector.

---

## 1. Closure of the \(\Delta\) input

Let \(L_2\to W\) be the selected lift of the inverse boundary character.
Define

\[
 \begin{aligned}
 E_4&=(L_2^{-1})^{\oplus3}\oplus L_2^3,\\
 E_L&=\underline{\mathbb C}^{\,2},\\
 E_R&=L_2^{-4}\oplus L_2^4.
 \end{aligned}
\]

All determinant lines cancel, so these are associated to a genuine
Pati--Salam principal bundle.  In the chosen product lift their boundary
holonomies are exactly

\[
 \operatorname{diag}(\omega,\omega,\omega,1),
 \qquad
 \operatorname{diag}(\omega,\omega^2).
\]

In the faithful quotient this is the class \(p(W_\Delta)\).

Inside

\[
 E_\Delta^W=E_4\otimes E_R
\]

the leptonic/right-up ray is

\[
 L_2^3\otimes L_2^{-4}=L_2^*.
\]

The induced traceless connections are

\[
 A_4=(-A_2,-A_2,-A_2,3A_2),
\qquad
 A_R=(-4A_2,4A_2),
\]

so the vacuum ray sees

\[
 3A_2-4A_2=-A_2.
\]

This proves all four previously missing properties:

1. full bulk Pati--Salam bundle;
2. decomposable rank-one embedding;
3. exact boundary Wilson value;
4. dual induced connection.

The construction is not unique, but nonuniqueness is now a selection issue,
not an existence gap.

Detailed proof:
[delta cocharacter lift](delta_cocharacter_lift.md).

---

## 2. Reduction of the external-product input

The \(14\)-dimensional Clifford factorization gives

\[
 \Delta_{14}^+
 \cong
 (S_4^+\otimes V_{16})
 \oplus
 (S_4^-\otimes\overline V_{16}).
\]

Thus the complete vertical \(\operatorname{Spin}(10)\) atom multiplying a
physical chiral mode is already fixed.  Under Pati--Salam it is reducible:

\[
 V_{16}\!\downarrow_{G_{\rm PS}}
 =(\mathbf4,\mathbf2,\mathbf1)
  \oplus(\bar{\mathbf4},\mathbf1,\mathbf2).
\]

Consequently Pati--Salam covariance alone does not force both summands with
equal multiplicity.  Suppose an actual auxiliary coefficient
\(M_a^{\rm aux}\) has been obtained, either from cokernel vanishing or by
choosing a subspace of the full APS kernel, and a realization map

\[
 \rho_a:M_a^{\rm aux}
 \longrightarrow M_a^{\rm physical}
\]

is supplied.  If \(\rho_a\) preserves the full vertical
Clifford/\(\operatorname{Spin}(10)\) module, the physical carrier is

\[
 M_a^{\rm physical}\otimes V_{16}.
\]

This derives the finite carrier only conditionally.  It does not construct
\(\rho_a\), identify \(D_{W,a}\otimes1\) with the physical operator, or
select the multiplicities \(n_a\).  The last operation is a distinct
selection rule

\[
 \mathsf{Sel}\bigl(\{\operatorname{Ind}_{\rm APS}D^+_{W,a}\}_{a=0}^2\bigr)
 =\bigoplus_{a=0}^2n_a\chi_a.
\]

The K3/Wilson completion and Lorentzian spacetime are explicitly different
four-geometries, so neither bridge is ordinary Kaluza--Klein separation.

---

## 3. Strong no-go for regular particle selection

Write the particle coefficient as

\[
 K=\bigoplus_a n_a\chi_a.
\]

Physical CPT produces the balanced carrier

\[
 (V_{16}\otimes K)
 \oplus
 (\overline V_{16}\otimes\overline K).
\]

This works for arbitrary \((n_0,n_1,n_2)\).  In particular, CPT does not
force \(n_1=n_2\) within the particle half.

The constructed condensate has

\[
 \chi(\widehat\Delta)=\chi_2\chi_1=\chi_0,
\qquad
 \chi(\widehat\Delta^2)=\chi_0.
\]

Therefore it supplies no transitive map

\[
 \chi_a\to\chi_{a+1}.
\]

The one-family objects

\[
 K=\chi_0
\qquad\text{and}\qquad
 K=\chi_1
\]

are explicit countermodels: both admit Pati--Salam carriers, CPT completion
and the same global neutral dressed-\(\Delta\) background, with a zero
Majorana block allowed when no Hom intertwiner is supplied.  Neither is
regular.

The regular object is forced only after adding an invertible particle-sector
translation

\[
 Ue_aU^{-1}=e_{a+1}
\]

or the equivalent per-\(V_{16}\) minimal faithful
\(C^*(\mathbb Z _3)\)-module principle.  No existing geometric field
implements \(U\).

Detailed proof:
[family selection endpoint](family_selection_endpoint.md).

### The strongest Majorana attempt is obstructed

One can try to combine two perfect particle-coefficient pairings.  A neutral
self-duality \(K\cong K^*\), which is stronger than CPT, gives
\(n_1=n_2\).  Retaining \(L_2^2\) as a charged family Hom line and requiring
one common, everywhere nondegenerate Clifford-linear Hom-line isomorphism on
all three selected blocks gives \(n_0=n_2\).  This charged map alone is only
the reflection \(a\mapsto2-a\), not a transitive shift.  The separate neutral
reflection and charged reflection together would produce the missing
particle-sector translation.

On the selected root branch, write

\[
 c_a=2u_a,\qquad u_a^2=-2,\qquad x=c_1(L_2).
\]

The Hom-bundle condition requires

\[
 u_a+u_b=-2x,\qquad b=2-a.
\]

The fixed block gives \(x=-u_1\), while the other two give

\[
 u_0+u_2=2u_1.
\]

Equal root norms in the common negative-definite \(E_8(-1)\) lattice then
force \(u_0=u_1=u_2\), contradicting their different boundary classes.
Thus even after adding the stronger neutral particle self-duality, the most
direct common all-three-block charged operator mechanism that could complete
regularity is incompatible with the current action-minimizing root triple.
This does not exclude rank-deficient or vanishing maps, pair-only maps, or
sector-dependent Hom lines; those weaker objects do not force regularity.

---

## 4. The two inputs do not close each other

There is a simple conceptual reason.  The \(\Delta\) line has to be dressed
by \(\chi_2\) precisely so that its Wilson character \(\chi_1\) cancels.
The resulting physical field is neutral.  Neutrality is what makes the
global vacuum exist, but it also prevents that vacuum from acting as the
charged invertible defect that would cyclically permute the family sectors.

Thus:

\[
\boxed{
\text{global \(\Delta\) descent removes, rather than supplies, the required
family-translation charge}.}
\]

The bare charged factor cannot be used instead because it neither descends
as the constant condensate nor acts invertibly on complete \(V_{16}\) atoms.

---

## 5. New index-compatibility obstruction

The cocharacter construction produces a nontrivial associated
\(V_{16}\)-bundle if it is coupled to the auxiliary Wilson operator.
Its weights are

\[
 (-1)^6,\quad 3^2,\quad(-3)^3,\quad5^3,\quad(-7)^1,\quad1^1,
\]

so, for \(x=c_1(L_2)\),

\[
 \operatorname{ch}(E_{16})=16+88x^2.
\]

On the closed K3 root branch, the complex positive-chiral particle block has

\[
 \operatorname{ind}D_{u_a,E_{16}}
 =32+8u_a^2+88x^2.
\]

In the coefficient-line convention \(u_a^2=x^2=-2\), this is \(-160\), not
\(16\).  It is not the index of the CPT-balanced selfadjoint completion,
whose net index is zero; the conjugate block does not restore \(16\).  If
\(L_2\) denotes the spin\(^{c}\) determinant rather than the coefficient
line, then \(x^2=-8\) and the number changes, but the spectator equality
still fails.

Therefore one cannot simultaneously claim, without a new proof, that:

1. the auxiliary \(V_{16}\) is honestly coupled to the induced bulk
   Pati--Salam connection; and
2. its family index is the old spectator product
   \(16\,\operatorname{ind}D_{W,a}\).

The relative APS problem is even stricter because its boundary eta invariant
also changes.

This leaves three clean options:

- keep the auxiliary APS \(V_{16}\) factor external and spectator-like;
- recompute the genuinely Pati--Salam-twisted APS index;
- construct compensating gauge topology and prove full bulk-plus-boundary
  spectator equivalence.

The first is sufficient for the \(\Delta\) existence theorem but does not
identify all auxiliary and physical gauge bundles.

---

## 6. Revised standalone-paper status

The proof chain can now be stated more sharply:

1. the metric/Clifford lane derives Pati--Salam and one chiral
   \(V_{16}\) atom;
2. the K3/ADE lane derives three available index-one character sectors;
3. the Wilson-compatible cocharacter derives the global dressed
   \(\Delta\) bundle and its parallel rank-one vacuum;
4. the Higgs/operator dictionary and spectral normalization are explicit;
5. a formal auxiliary real relative family product exists for every
   selected particle coefficient \(K\);
6. no current theorem realizes that auxiliary coefficient as a physical
   multiplicity or selects \(K=K_{\rm reg}\).

Accordingly, after closing the \(\Delta\) input, the external-family input
has two logically separate missing bridges:

\[
\boxed{
\text{an auxiliary-to-physical realization map, and a physical
translation/selection rule for the regular particle coefficient}.}
\]

Neither should be hidden as an index theorem.  A future positive derivation
must first connect the two geometries while preserving the complete vertical
module, and must then construct an invertible character-shift defect or
derive the per-\(V_{16}\) faithful sector algebra from the fermion measure.

There is also a newly exposed technical choice: spectator versus genuinely
gauge-twisted APS family index.

---

## 7. Proof-obligation ledger

| Obligation | Status |
|---|---|
| Extend \(\ell_2\) as a nonflat line \(L_2\) | closed on selected root branch |
| Construct \(P_{\rm PS}^W\) with boundary \(p(W_\Delta)\), represented by \(W_\Delta\) in the product lift | closed by explicit cocharacter |
| Embed \(L_2^*\) as decomposable \(\Delta\) ray | closed |
| Prove dual induced connection | closed |
| Produce parallel finite-action rank-one \(\Delta\) solution | closed for positive matched sector |
| Derive \(V_{16}\) carrier of one physical chiral atom | closed by Clifford decomposition |
| Prove a one-dimensional APS kernel | open: equivalent to cokernel vanishing |
| Attach auxiliary APS data to a complete physical \(V_{16}\) atom | conditional on a full-module-preserving realization map |
| Identify \(D_{W,a}\otimes1\) with the physical operator | open across the two geometries |
| Select all three particle character sectors | disproved from current assumptions |
| Produce a transitive particle-sector defect | open and now isolated |
| Realize the charged-reflection component by one common perfect \(L_2^2\) Hom line | obstructed on the selected root triple; a separate neutral particle self-duality is also required |
| Couple induced PS bundle to APS \(V_{16}\) without changing index | false naively; requires new twisted-index analysis |
