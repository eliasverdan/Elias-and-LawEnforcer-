# Where can the Majorana order parameter come from? A record check of the "gauge or geometric order parameter" sketch (9 November 2026)

*Exploratory, written in chat. Nothing computed; not refereed. The author asked "let's try the sketch you set out",
after the main session proposed, in conversation on 8–9 Nov, a framework in which the Majorana order parameter is
gauge or geometric data with a computed potential and the Higgs doublet is a pseudo-Goldstone boson of the resulting
breaking. Before any work, the record was checked. Tags: [R] record, source named; [I] added here.*

## 0. In brief

- **The sketch is not new, and both of its concrete forms are closed** [R].
  - As a Wilson line (gauge–Higgs unification): the cosets that carry the Majorana field are Sp(16)/U(8) (the
    linear arena) and Sp(32)/U(16) (the whole menu 10 ⊕ 126). Orbifold or Wilson-line twists that preserve Pati–Salam
    leave an unbroken group containing U(8) (U(16)), so the potential is U(8)-invariant at every loop order, Hosotani
    included. D5 and its rival E are U(8)-conjugate, so it cannot see the bit, and U(8) → PS needs a declared 4D Higgs
    with free couplings (`../boson_channel_tests_2026-10-31/frontier_survey/REPORT.txt` §2.8;
    `../creative_round_so10_2026-10-29/NOTE.md` §3.9; `../necessary_conditions_2026-10-28/NOTE.md` §2.3).
  - As a Goldstone vacuum aligned by the gauge interactions (Peskin–Preskill): the alignment prefers the entangled,
    colour-breaking orientation, Casimir 11/2 against D5's 13/2: wrong sign (closed register X6). A fermion condensate
    forms in the most attractive channel, the colour-breaking (6,1,1) (X7). Both are in
    `../vacuum_bit_loop_2026-10/working/B_closed_register.txt`.
  - The hope that a finite (UV-insensitive) potential removes the reading dependence of the gauge-loop sign is already
    answered more sharply: every Λ² term is a norm on each irreducible multiplet (Schur), so it cannot tell directions
    inside the decuplet apart; the reading dependence enters only through the sextet, that is through premise B2
    (`../gauge_loop_so77_2026-11-05/REPORT.md` §4 step 10, §8).
- **The pattern behind the failures** [I, §2]: under strict K2 every boson has even SU(4) quadrality, so the
  quadrality-2 Majorana field can only be elementary, a fermion composite, or a component of a larger group's gauge
  field. All three corners are closed in the record.
- **The structural opening** is the rank-one cone, S = XXᵀ, on which "one heavy state rather than a spread" is
  kinematic. That is the author's premise question (a), on which the record contradicts itself (§3). *14 Nov (record update): cone scoping A (refereed) found the conflict is not real: the record names three cones and asks two different questions, admissibility of a constrained field (yes) and whether anything makes the cone the field space without declaring it (no) (`../cone_k2_scoping_2026-11-09/SYNTHESIS.md` §0).*

## 1. The sketch, as proposed

- The Majorana order parameter is not an elementary scalar with a free quartic, but gauge or geometric data whose
  potential the gauge interactions compute: a Wilson-line component of a larger connection (Hosotani-like) or a
  condensate.
- The light Higgs doublet is a pseudo-Goldstone boson of the same breaking, so that its lightness follows from the
  vacuum's selection instead of a second tuning.
- Motivation: gauge loops are the only dynamics in the record that select D5 without a declared sign (W1), and the
  gauge-loop window failed through the elementary scalar's own couplings: B1's norm, the norm portal to the doublet,
  and B3's heavy spectrum (`../gl_mechanisms_2026-11-06/NOTE.md` §§5–7).

## 2. Why every corner closes: a quadrality trichotomy [I]

- Strict K2 puts c = exp(3πi(B−L)) = (−1)^q on every state, with q the SU(4) quadrality, and requires (−1)^{2s} c = +1
  (SPEC K2). So every boson has even q, and every fermion odd q.
- The Majorana field (10,1,3) has q = 2. A q = 2 boson is therefore one of:
  1. **elementary**, or a composite of other elementary q = 2 bosons (which reduces to the elementary case);
  2. **a fermion composite**, a product of an even number of q-odd fermions;
  3. **a component of the gauge field of a larger group** G ⊃ PS whose adjoint contains a q = 2 piece.
- Status of each corner [R]:
  1. Elementary: its potential is declared, or, from B1's shape-blind start, set by gauge loops, which select D5 but
     fail as a vacuum on the scale, the light Higgs, the signs and the neutrinos (GL §§5–7, GL-NR). Every other
     dynamics tested is blind, has the wrong sign, or works only when declared (BP §9.1).
  2. Fermion composite: fermion-induced potentials prefer the spread (`thm:lock`, the partner lock); a composite
     decuplet's fermion box lifts D5 eight times more than the spread (GL-Z); the most attractive channel is the
     colour-breaking sextet (X7); gauge alignment has the wrong sign (X6).
  3. Gauge component: for Sp(16) and Sp(32), the groups whose cosets are the arena and the menu, the unbroken group
     contains U(8) (U(16)), which is blind (frontier survey §2.8). [I] The same holds for SU(16) with 16 = 8 ⊕ 8̄, whose
     coset SU(16)/SO(16) also contains Sym²(8): the centraliser of Pati–Salam is a U(1), and its centraliser contains
     S(U(8) × U(8)). It is not shown for every G.
- So the failures are not a shortage of clever mechanisms. Strict K2 confines the order parameter to three corners,
  and each is closed for its own reason.

## 3. The opening: the rank-one cone (the author's question (a))

- If the Majorana field is constrained to S = XXᵀ, it has rank one by construction, and "one heavy state rather than a
  spread", the U(8)-visible remainder of input (i) (`input-routes` check, 1 Nov), becomes kinematic.
- With an elementary X ≅ (4,1,2) this is natural, but X has q = 1, so it is the product form: K2′, not strict K2. A
  ℤ₂ gauging of X → −X does not help; with a discrete ℤ₂ the group is the product form (SPEC K2′). *9 Nov, after the
  scopings: that holds for a flat or deconfined ℤ₂. If the ℤ₂ confines, the theory is the tipped cone, which strict K2
  admits (SPEC K2′, 9 Nov; `../cone_k2_scoping_2026-11-09/`).* The record has an alignment result in that content,
  Test J's heavy (1,1,3) (BP §9.1 item 3).
- Under strict K2 the cone must be a constraint on S itself. The record answers both ways
  (`../obstruction_audit_2026-10-28/NOTE.md` §0 item 5(a)): TCS Prop. S3 and RS l.1556–1557 say the cone is admissible;
  NAS §1 says "every route lands on the linear arena". *14 Nov (record update): not a contradiction: the two answer different questions (`../cone_k2_scoping_2026-11-09/SYNTHESIS.md` §0, scoping A, refereed).*
- [I] The cone's tangent directions at S = xxᵀ are δS = x δxᵀ + δx xᵀ: 16 real directions in Sym²(8), all with c = +1.
  So the cone's fluctuations do not themselves violate strict K2; the question is what dynamics confines S to the cone
  without an X.

## 4. What this suggests next [I]

- Do not re-propose the Wilson-line or the vacuum-alignment versions; they are closed for the reasons in §0.
- Two choices remain, both the author's:
  - **(A) The cone under strict K2.** Settle question (a): find what could confine the (10,1,3) ⊕ (6,1,1) field to the
    rank-one cone without an elementary X (a constraint, a sigma model, a gauge redundancy acting on S), check it
    against strict K2, and reconcile TCS Prop. S3 and RS with NAS §1. This is the one place where the hardest half of
    input (i) could become kinematic.
  - **(B) Revisit strict K2 for bosons.** With the product form, the cone is natural and an alignment result exists.
    The cost: an elementary (4,1,2) boson, which strict K2's kinematic reading excludes. The author kept strict K2 on
    16 Oct.
- The pseudo-Goldstone Higgs half of the sketch was not found closed as such. It depends on a breaking pattern that
  §2 leaves no unclosed source for, so it is not pursued separately here.
