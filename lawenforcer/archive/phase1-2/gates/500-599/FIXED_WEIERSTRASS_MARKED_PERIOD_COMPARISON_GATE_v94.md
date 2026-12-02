# Fixed-Weierstrass marked-period comparison gate (Script 501)

**Status at registration:** criteria and serialization contract frozen before
the canonical Script-501 evaluation.  An exploratory exact audit has already
exhibited the candidate minor (-2/49); this is therefore an independent replay
and adjudication gate, not a blinded discovery claim.

**Immediate predecessor:** Script 500, package
`sc500-8dee3fea857db8a2db7d`.

**Question:** is either the Script-500 root-clear centre or its (E_6)-wall
endpoint the marked positive period plane of the fixed resolved Weierstrass K3

\[
 y^2=x^3+s^4z^4x+z^5(s^7+z^7)
\]

with the registered published (C_1,\ldots,C_8) resolution marking and
polarization

\[
 H_0=6(S+3F)+\omega_7+\omega_8,
 \qquad H_0^2=130?
\]

The gate is allowed to prove inequality from exact necessary invariants.  It
must not report transcendental period coordinates unless it actually computes
them.

## 1. Comparison target and scope

The nontrivial target is the Script-500 wall endpoint (V_C(0)), not only its
root-clear centre (V_C(X_0)).  The centre has nonzero periods on the six
(E_6) curves, whereas every component of the fixed resolved
(\mathrm{II}^*) fibre is algebraic.  The endpoint at least shares the exact
72-root (E_6) wall.

The claim-bearing comparison is **strictly marked** by the already registered
published first-(E_8) curves (C_1,\ldots,C_8).  No unstated lattice
automorphism or remarking is allowed.  Equality up to an unregistered
automorphism that fixes only the primitive (E_6) subsystem is a separate,
undefined question.

The elliptic-(U) extension

\[
 F=e_1,\qquad S=f_1-e_1
\]

is adopted here as the canonical completion of the named standard coordinate
order.  Because Scripts 491 and 500 did not serialize this identification, all
direct (H_0)-vector tests using it are secondary diagnostics.  The gate's
decisive equality verdict must also follow from the published (E_8) marking
alone.

## 2. Fixed-anchor necessary invariant

Let (G) be the standard K3 lattice Gram matrix in coordinate order

\[
 (e_1,f_1,e_2,f_2,e_3,f_3,C_1,\ldots,C_8,D_1,\ldots,D_8).
\]

For an orthonormal positive frame (W), define the published-(E_8) period
matrix

\[
 R_{E_8}(W)=C_{E_8}^{T}GW\in\mathbb R^{8\times3},
\]

where (C_{E_8}) is the matrix of the eight named curve vectors.  Right
multiplication (W\mapsto WO), (O\in SO(3)), preserves both
(\operatorname{rank}R_{E_8}) and

\[
 B_{E_8}=R_{E_8}R_{E_8}^{T}.
\]

All eight (\mathrm{II}^*) curves are algebraic on the fixed resolved
Weierstrass K3.  Their periods on
(\operatorname{span}(\Re\Omega,\Im\Omega)) vanish, so necessarily

\[
 \operatorname{rank}R_{E_8}(W_{\rm fixed})\le1.
\]

With the registered normalized Kähler ray
(\kappa_0=H_0/\sqrt{130}) and

\[
 H_0\cdot(C_1,\ldots,C_8)=(0,0,0,0,0,0,1,1),
\]

the invariant is fixed more sharply:

\[
 B_{E_8}^{\rm fixed}=\frac1{130}
 \begin{pmatrix}
 0_{6\times6}&0\\
 0&\begin{matrix}1&1\\1&1\end{matrix}
 \end{pmatrix}.
\]

Therefore either rank greater than one or disagreement with this exact Gram
matrix disproves equality of marked positive planes.  No integration of
(\Omega) is needed for such a negative conclusion.

## 3. Frozen Script-500 replay

The run must verify the Script-500 package and hash ledger, decode the stored
endpoint, and independently reconstruct

\[
 V_C(X)=U(I+X^TAX+C^TQC)-EX+KC
\]

at (X=0) and (X=X_0=M/12).  It must compare the stored endpoint with the
replay exactly, verify positive-frame Gram identities, and reconstruct the
published (E_8) period rows directly from (C_i^TGV_C(X)).

The exploratory audit disclosed the endpoint witness

\[
 r_7=\left(\frac37,-\frac37,-\frac67\right),\qquad
 r_8=\left(-\frac27,\frac27,\frac{10}{21}\right),
\]

and the two-column minor

\[
 \det\begin{pmatrix}3/7&-6/7\\-2/7&10/21\end{pmatrix}
 =-\frac2{49}.
\]

The canonical run must rederive rather than merely copy these values.  It must
also compute the full row rank, the (C_7,C_8) Gram determinant, the
annihilator dimension inside the candidate three-plane, and the complete
fixed-versus-candidate invariant residual.

At the root-clear centre it must verify that the full (E_8) period matrix has
rank three and that at least one (E_6) curve has nonzero period.  This is a
separate control and is not a substitute for the endpoint comparison.

## 4. Secondary canonical-​U diagnostics

Under the newly explicit standard extension (F=e_1, S=f_1-e_1), reconstruct

\[
 H_0=(12,6,0,0,0,0;
 -18,-12,-6,-9,-12,-15,-5,-9;0^8)^T.
\]

The run must verify primitivity, (H_0^2=130), the eight registered curve
pairings, and its exact projection and residual against both Script-500
planes.  It must separately compare the physical Kähler column selected by

\[
 e_K=(1,2,4)^T/\sqrt{21}
\]

with (H_0/\sqrt{130}).  These checks strengthen the interpretation but may
not be the sole basis for the exit because the (U)-identification was not
previously serialized.

## 5. Equality fields and semantic correction

The following states must remain distinct:

1. `fixed_weierstrass_period_values_defined`: whether actual marked periods of
   the fixed equation have been computed;
2. `fixed_weierstrass_period_equality_defined`: whether equality with the
   Script-500 plane has a rigorous truth value;
3. `fixed_weierstrass_period_equality_value`: that truth value when defined;
4. `same_published_E8_hodge_locus`;
5. `same_E6_wall_at_endpoint`;
6. `same_oriented_E6_marked_period_domain_component`; and
7. `same_fixed_H0_polarized_locus`.

A necessary-invariant mismatch sets equality to defined/false while leaving
the actual fixed period values undefined.  It also refines Script 500's phrase
"same marked/polarized component": what its path proved was compatibility in
the same oriented (E_6)-marked period-domain component, not membership in the
fixed (H_0)-polarized locus.

## 6. Promotion firewall

This gate does not construct a replacement period plane, a period inverse, a
partial-(E_6) smoothing atlas, a Ricci-flat metric, connection data, a
Gate-465 physical family, overlaps, matched effective coefficients, a selected
vacuum, or a neutrino/cosmology prediction.  `family_data/`, `operator_data/`,
`k3_realization_data/`, `physical_family_matching_data/`, and all paper sources
are protected from writes.

## 7. Seven mutually exclusive, stage-ordered exits

1. **Provenance inconsistency.** Parent package, hashes, registration, marking,
   or protected-source checks do not compose.
2. **Target/marking underdefined.** The named published (E_8) comparison or
   endpoint-versus-centre distinction cannot be reconstructed exactly.
3. **Anchor algebra failure.** The fixed equation, curve algebraicity,
   (H_0^2=130), or registered curve-pairing constraints are inconsistent.
4. **Comparison unavailable.** Exact candidate period rows or invariant ranks
   cannot be certified.
5. **Resolved negative marked match.** Any exact necessary invariant fails;
   fixed-period values may remain unknown, but equality is rigorously false.
6. **Necessary conditions pass; equality unresolved.** All algebraic filters
   agree, but no independent fixed transcendental period plane is available.
7. **Exact fixed-anchor equality.** Independently acquired fixed marked periods
   and the normalized (H_0) axis agree exactly with the candidate plane.

Exit 5 is a completed negative comparison, not a failed calculation.

## 8. Seventy-two registered checks

The canonical score is frozen as:

- **P (10):** source, registration, parent-package and immutability provenance;
- **A (12):** fixed equation, published marking, algebraic curves and
  polarization constraints;
- **E (10):** exact endpoint and centre replay;
- **I (12):** frame-invariant (E_8) ranks, minors, Grams and Hodge-annihilator
  tests;
- **K (8):** secondary canonical-(U), (H_0), and Kähler-axis diagnostics;
- **J (8):** exit adjudication, semantic split and promotion firewall; and
- **D (12):** deterministic serialization, package hashes and unchanged rerun.

Every check must pass for a valid certificate, including checks that verify a
negative equality verdict.

## 9. Thirteen registered artifacts

Script 501 writes exactly these timestamp-free files under
`k3_period_comparison_data/sc501_fixed_weierstrass_marked_period_comparison/`:

1. `manifest.json`;
2. `registered_marking.npz`;
3. `fixed_anchor_constraints.npz`;
4. `canonical_h0_extension.npz`;
5. `endpoint_plane_replay.npz`;
6. `e8_period_invariant.npz`;
7. `hodge_annihilator_test.npz`;
8. `marked_plane_comparison.npz`;
9. `fixed_weierstrass_periods.npz`;
10. `equality_adjudication.json`;
11. `source_provenance.json`;
12. `promotion_gap.json`; and
13. `hashes.json`.

All artifacts carry one deterministic package ID.  JSON is sorted canonical
JSON.  NPZ members are pickle-free, deterministic, finite where numerical,
and use explicit defined masks plus correctly shaped empty arrays for absent
transcendental data.  `hashes.json` hashes the other twelve files.  A second
unchanged run must reproduce every byte before `DONE` is entered.

## 10. Required handoff

If Exit 5 fires, the root-clear Script-500 family remains a valid abstract
Torelli-compatible re-anchor but is excluded as the registered fixed-equation
anchor.  The next construction should solve for a new complement/positive
plane constrained first by the fixed (E_8) rank-one and (H_0) conditions,
then by actual fixed Hodge periods, before repeating exhaustive root clearance.

## 11. Evaluation result

**72/72 — EXIT 5: RESOLVED NEGATIVE FIXED-WEIERSTRASS MARKED MATCH.**

Two unchanged canonical runs produced byte-identical thirteen-artifact
packages with common ID `sc501-b1935ee638cc03261df3`.  The Script-500 parent
and its Script-491 algebraic parent both verify under their hash ledgers, and
the stored wall endpoint equals an independent exact replay of (V_C(0)).

The decisive result uses only the already shared published (E_8) marking.
At the fixed resolved Weierstrass complex structure all eight
(\mathrm{II}^*) curves are algebraic, so their rows on any compatible
positive three-plane have rank at most one.  With (H_0^2=130) and
(H_0\cdot(C_1,\ldots,C_8)=(0^6,1,1)), their frame-invariant Gram is the
rank-one matrix whose only nonzero block is
(130^{-1}\bigl(\begin{smallmatrix}1&1\\1&1\end{smallmatrix}\bigr)).

The Script-500 endpoint instead gives

\[
 R_{E_8}(V_C(0))=
 \begin{pmatrix}
 0_{6\times3}\\
 3/7&-3/7&-6/7\\
 -2/7&2/7&10/21
 \end{pmatrix},
\]

with exact rank two, disclosed minor (-2/49), and (C_7,C_8) Gram
determinant (8/2401>0).  Hence its (E_8)-annihilator inside the candidate
plane is only one-dimensional and cannot contain the fixed two-dimensional
Hodge plane.  This is invariant under every right (SO(3)) frame rotation and
does not use the newly adopted elliptic-(U) extension.  The root-clear centre
is even farther away: its published-(E_8) period matrix has rank three and
its (C_1) period norm is (19/72), although (C_1) is algebraic at the
fixed anchor.

As a secondary diagnostic, adopting (F=e_1, S=f_1-e_1) gives the primitive

\[
 H_0=(12,6,0,0,0,0;-18,-12,-6,-9,-12,-15,-5,-9;0^8),
\]

of square 130.  Its endpoint projection is
((993/49,-15/49,-30/7)), with nonzero orthogonal residual of square
(-718244/2401); the centre residual has square
(-163924151/460992).  Thus (H_0) lies in neither plane under this explicit
full marking, and the designated endpoint Kähler column also fails the equal
(C_7,C_8) pairing required by (H_0).

The logical status is now precise:

- actual fixed-Weierstrass transcendental period values remain undefined;
- equality with the Script-500 marked plane is defined and **false**;
- the endpoint shares the exact (E_6) wall and remains in the same oriented
  (E_6)-marked period-domain component;
- it is not in the fixed published-(E_8) Hodge locus or fixed
  (H_0)-polarized locus; and
- equality up to an unregistered lattice automorphism remains outside this
  strict marked comparison.

This refines Script 500's phrase “same marked/polarized component”: the proved
statement was oriented (E_6)-marked component compatibility, not fixed
(H_0)-polarized membership.  No atlas, metric, Gate-465 family, coefficient,
vacuum or prediction is promoted.

The next target is no longer “compare this (C) more accurately.”  This
candidate is excluded.  Script 502 should construct a replacement marked
positive plane constrained from the outset by the fixed rank-one (E_8)
period condition and normalized (H_0) axis, then acquire or rigorously
enclose the true fixed Hodge periods and repeat full-lattice root clearance.
