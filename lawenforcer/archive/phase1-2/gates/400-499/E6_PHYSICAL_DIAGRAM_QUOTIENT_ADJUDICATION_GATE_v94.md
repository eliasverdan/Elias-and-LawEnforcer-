# Physical \(E_6\) diagram-involution quotient adjudication gate (v94)

**Script 478 — registration fixed on 2026-08-05 before the first certificate
evaluation.** This work was requested as Script 477.  The live number audit
found that 477 had already been consumed by a completed monolith-propagation
pass, so the certificate was advanced before implementation or evaluation.

**Planned certificate:**
scripts/478_e6_physical_diagram_quotient_adjudication.py

## 1. Decisive question and scope

Script 474 proved that the complete unframed odd invariant space first appears
at degree eleven, has dimension two, and is entirely odd under the nontrivial
\(E_6\) diagram involution \(\tau\).  It therefore left one binary physical
fork:

> Is \(\tau\) actually included in the gauge/configuration-space quotient of
> the committed completed-wall K3/ALE theory?

This gate answers that question for the **current pointed, Wilson-framed
completed-wall theory**.  A transformation can be an exact lattice
automorphism, relate conjugate saddles, or be a global/antiunitary symmetry
without being gauged.  “Gauged” here requires an automorphism of the complete
selected configuration groupoid and an explicit quotient declaration; an
automorphism of the bare \(E_6\) root lattice is insufficient.

The gate also records, separately, what is known about a possible enlarged
theory containing both conjugate framings.  It may not turn an absent
\(\mathbb Z_2\) lift or quotient declaration into a convention.

No measured mass, mixing angle, ordering, cosmological target, or other
empirical datum may enter.

## 2. Source hierarchy

The adjudication uses the following hierarchy.

1. **Selected full data and internal stabilizer:** Gate 319 and its executable
   certificate.  Its fixed affine-\(E_6\) framing is
   \(w=(0,0,1,0,3,0,0)\), with tip triple \((1,3,0)\), and its theorem states
   that the diagram stabilizer is trivial.
2. **Selected completed-wall branch:** Gate 418's committed asymmetric
   affine-\(E_6\) stable point, consumed and reproduced by Gate 448, and the
   canonical partial-\(E_6\) orbifold completion.  These fix the individual
   character lines.  This is a committed regulator/overlap branch; it is not
   silently upgraded to a fully admitted Gate-465 physical family.
3. **Conjugate-sector relation:** Gates 316, 319 and 322 retain the conjugate
   Wilson/instanton saddle and its antiunitary/reality pairing.  A sum over
   conjugate boundary conditions is not, by itself, a gauge quotient.
4. **Global configuration-space clauses:** the monolith fixes the K3 marking,
   period plane, primitive order-three boundary datum, Wilson representative
   and APS/Feynman boundary condition, modulo the named gauge, deck,
   stabilizer and expected ADE equivalences.  Boundary-character inversion
   gives conjugate local glue descriptions; promoting that label/glue
   relation to a full physical quotient requires the global base/groupoid,
   bundle, operator and determinant lifts tested below.
5. **Algebraic consequence:** Scripts 468 and 474 supply \(\tau\), the Weyl
   package, and the exact degree-11/12 outer-action splits.

Later, full-data statements override an inference based only on an abstract
lattice or boundary-character automorphism.

Two old monolith passages attach Galois breaking to a BPST
instanton-number/orientation assignment.  Gate 316 subsequently proves that
the required BPST saddle is incompatible with the Wilson framing.  Those
passages are treated as superseded mechanism records, not as either current
breaking evidence or a source inconsistency.

## 3. Exact finite-to-affine bridge

Use finite \(E_6\) nodes with edges

\[
 (0,1),(1,2),(2,3),(3,4),(2,5)
\]

and outer involution

\[
 \tau_f=(0\ 4)(1\ 3).
\]

Use affine \(E_6\) with central node zero and arms

\[
 0-1-2,\qquad 0-3-4,\qquad 0-5-6.
\]

Delete the neutral affine tip 2 and identify finite nodes with affine nodes by

\[
 \iota=(4,3,0,5,6,1).
\]

The affine charged-arm inversion is

\[
 p_{\rm aff}=(3\ 5)(4\ 6).
\]

The certificate must check exactly that \(p_{\rm aff}\) preserves the affine
Cartan matrix and null root, that \(\iota\) preserves the finite Cartan matrix,
and that

\[
 p_{\rm aff}\,\iota=\iota\,\tau_f .
\]

This identifies the finite diagram involution with the already-audited affine
Galois arm swap rather than merely comparing their names.

## 4. Algebraic extension versus physical gauging

The certificate must distinguish three tests.

### 4.1 Root-lattice extension

It must verify

\[
 \tau^2=1,\qquad \tau^T A_{E_6}\tau=A_{E_6},\qquad
 \tau\notin W(E_6),\qquad -\tau\in W(E_6).
\]

Thus \(W(E_6)\rtimes\langle\tau\rangle\) is an algebraically available group
of order \(103680\).  This is not yet a physical quotient.

### 4.2 Pointed/framed stabilizer

For

\[
 w=(0,0,1,0,3,0,0),\quad
 u=(0,0,4,0,0,0,0),\quad
 v=(6,3,0,5,4,4,2),
\]

the certificate must compute their affine images.  An internal lift on the
selected quiver requires, at minimum,

\[
 p_{\rm aff}w=w,\qquad p_{\rm aff}v=v
\]

and preservation of the selected stability/connection data.  Failure already
at \(w\) is a complete obstruction to an internal automorphism of that fixed
framed quiver.

The character version is also exact.  If
\(\omega=e^{2\pi i/3}\), the selected and conjugate Wilson characters at a
deck generator are \(1+3\omega\) and \(1+3\bar\omega\).  Their inequality
proves that no complex-linear in-sector unitary conjugacy identifies the two
representations.  Antiunitary complex conjugation relates them externally; it
does not supply a unitary gauge lift.

### 4.3 Complete physical quotient contract

A positive physical-gauging result requires all of:

1. compatible order-two base/orbifold maps on the wall and cap, or a
   separately declared configuration-groupoid relabelling equivalence with
   the same effect;
2. a \(T^*\) automorphism inducing \(a\mapsto-a\) on the boundary
   \(\mathbb Z_3\);
3. coherent bundle and clutching lifts on the selected character lines;
4. preservation/intertwining of the connections, Dirac operator,
   APS/Calderon domain, action coefficients and determinant/Pfaffian line;
5. an anomaly/coherence check for the order-two lift; and
6. an explicit declaration that the physical configuration stack/path
   integral is quotiented by the resulting semidirect \(\mathbb Z_2\), rather
   than merely containing or summing conjugate sectors.

The current theory may be adjudicated negative only if its authoritative
fixed-framing theorem explicitly places \(\tau w\) in a distinct boundary
condition **and** an affirmative, exhaustive definition of the current
configuration quotient excludes an identification of those conditions (or a
source explicitly declares them distinct superselection/global sectors).
Simple failure to locate a doubled quotient is insufficient and fires Exit 4.
This remains a statement about the current theory, not a universal obstruction
to constructing a different enlarged theory.

The certificate must also run four controls:

1. the identity transformation stabilizes the selected framing;
2. a symmetric framing with equal charged-tip multiplicities admits a linear
   arm swap but does not thereby become gauged;
3. the doubled module \(w\oplus\bar w\) admits a linear swap but does not
   thereby become gauged; and
4. \(-\tau\in W(E_6)\) does not imply \(\tau\in W(E_6)\): the remaining
   \(Z\mapsto-Z\) is not an \(SO(3)_{\rm HK}\) rotation because
   \(\det(-I_3)=-1\).

## 5. Consequence for the selector sector

The output must keep the following statements separate:

\[
\begin{array}{ll}
\text{(a)}&\text{degree-11 space is odd under }\tau,\\
\text{(b)}&\text{degree-11 is projected from the configuration/observable
algebra if and only if the relevant physical quotient includes }\tau,\\
\text{(c)}&\text{degree-11 coefficients are independently matched or
unmatched},\\
\text{(d)}&\text{a conjugate-sector sum enforces or does not enforce an even
effective action}.
\end{array}
\]

A negative quotient result leaves the odd directions in the quotient
configuration algebra.  It does not show that an exact ungauged global or
antiunitary symmetry permits odd Wilsonian coefficients.  Such coefficients
vanish if either gauging projects them out or a separately proved unbroken
global symmetry forces an even action.  Nor does a negative quotient derive
the coefficients, make them nonzero, defeat Script 474's rank-at-most-two
vanishing theorem, select a vacuum, or upgrade a prediction.

## 6. Artifacts and admission rails

The deterministic package is written outside physical family data at

quotient_adjudication_data/sc478_e6_diagram_quotient/

and contains exactly:

1. manifest.json;
2. source_provenance.json;
3. finite_affine_intertwiner.npz;
4. framed_stabilizer.npz;
5. quotient_adjudication.json;
6. selector_propagation.json; and
7. hashes.json.

Every artifact carries one package ID.  JSON is canonical and NPZ archives
are deterministic.  A second run must reproduce every artifact byte for byte.
The certificate snapshots family_data before and after execution.

The following rails are mandatory:

\[
\begin{array}{l}
\texttt{new\_model\_datum\_admitted=false},\\
\texttt{family\_data\_written=false},\\
\texttt{degree11\_coefficients\_derived=false},\\
\texttt{physical\_selector\_derived=false},\\
\texttt{prediction\_upgraded=false},\\
\texttt{empirical\_targets\_used=[]}.
\end{array}
\]

## 7. Certificate tiers

- **S — source and parent provenance**
- **F — finite \(E_6\) outer extension**
- **A — affine bridge and exact intertwiner**
- **W — Wilson framing and character obstruction**
- **G — full physical gauging contract**
- **P — degree-11 propagation and scope**
- **R — artifacts, hashes, admission and reproducibility**
- **V — scoped verdict**

## 8. Predeclared exits

The exits are evaluated in the following mutually exclusive priority order.

1. **Exit 5 — source or exact-algebra inconsistency.** Parent hashes, Cartan
   actions, the finite-to-affine bridge, or authoritative scope statements
   conflict.
2. **Exit 1 — physically gauged diagram involution.** The complete gauging
   contract passes for the current selected theory.  The degree-11 odd sector
   is projected out.
3. **Exit 3 — exact global/conjugation symmetry, not gauged.** The fixed
   branch is not invariant, but a complete doubled-sector lift is committed as
   an exact unbroken global or antiunitary symmetry without a gauge quotient.
   The certificate states separately whether this forces an even effective
   action; paired sectors are not identified as one configuration.
4. **Exit 2 — resolved negative in the current pointed/Wilson-framed theory.**
   The exact involution maps the selected framing to a distinct conjugate
   boundary condition, the fixed-framing source explicitly says it is not an
   internal symmetry, and the exhaustive current quotient definition (or an
   explicit distinct-sector statement) excludes identification of the two
   boundary conditions.  Odd invariants are not projected from the current
   quotient configuration algebra; their coefficients and any global
   conjugate-sector constraint remain separate questions.
5. **Exit 4 — physical quotient underdetermined.** The algebraic and
   fixed-sector tests close, but the authoritative record does not determine
   whether the current physical configuration quotient identifies the
   conjugate sectors.

No exit may promote a Gate-465 family, a selector coefficient, an isolated
vacuum, or a neutrino prediction.

## 9. Certified result

The first registered canonical run on 2026-08-05 passed **116/116** checks
and fired **Exit 2 — resolved negative in the current pointed/Wilson-framed
theory**.  The common deterministic package ID is

sc478-2ed56bad27d51da10239.

The exact finite-to-affine bridge is

\[
 \iota=(4,3,0,5,6,1),\qquad
 p_{\rm aff}=(3\ 5)(4\ 6),\qquad
 p_{\rm aff}\iota=\iota\tau .
\]

The affine map preserves the Cartan matrix and null root, while the selected
quiver data transform as

\[
\begin{aligned}
 w&=(0,0,1,0,3,0,0)
   \longmapsto (0,0,1,0,0,0,3),\\
 v&=(6,3,0,5,4,4,2)
   \longmapsto (6,3,0,4,2,5,4).
\end{aligned}
\]

Equivalently, the tip framing and exact cyclotomic character change as

\[
 (1,3,0)\longmapsto(1,0,3),\qquad
 1+3\omega\ne1+3\bar\omega .
\]

The full affine diagram automorphism group is \(S_3\), but the stabilizer of
the selected framing has order one.  Gate 319 explicitly classifies the image
as a different/conjugate boundary condition and denies an internal symmetry
of either framed problem.  Together with the affirmative current
configuration-space definition on the full tuple containing \(W\), this
excludes \(\tau\) from the present quotient.  Therefore

\[
 \texttt{outer\_automorphism\_is\_physical\_quotient=false}
\]

on the registered scope.

This is not a universal no-go.  The algebraic extension
\(W(E_6)\rtimes\mathbb Z_2\) exists and has order \(103680\); a doubled
\(w\oplus\bar w\) module admits a linear swap.  Gauging it would define an
enlarged theory and requires a global groupoid/base lift, bundle and clutching
lifts, operator/domain/action intertwiners, a determinant/Pfaffian coherence
certificate, and an explicit \(\mathbb Z_2\) quotient declaration.  The
status of an exact ungauged conjugate-sector symmetry and whether it forces an
even total effective action remain separately unresolved.  Accordingly those
unconstructed global lift/anomaly fields are serialized as null, not false;
only the proved fixed-branch lift failure and absence from the affirmative
current quotient are false.

Consequently the two degree-11 invariants are **not projected out by the
current gauge/configuration quotient**.  Their coefficients are still
unmatched, permission by the full effective action is not inferred, and the
entire odd sector still vanishes on rank-at-most-two FI triplets with zero
first jet on rank one.  No Gate-465 family, selector, vacuum, model datum or
prediction is promoted; family_data remains byte-for-byte unchanged.
