# Door H10 against route (b): Kac–Moody hidden symmetries in the (6,4) frame (9 November 2026)

*Fork of the main session. The author chose "Scope H10" after the outside search
(`../outside_search_2026-11-09/NOTE.md`), which left H10 as the record's one untested door of the kind route (b) needs:
gauge-like structure that acts on the Majorana condensate with fixed couplings.

Tags: [R] the record; [C] computed here (`working/h10_checks.py`, output `working/h10_checks_output.txt`); [A] argued
here; [L] literature. Not pre-registered, not committed. *14 Nov (record update): committed since, in ffc152a (11 Nov).*

**Refereed 9 Nov** (`working/referee_mm_h10.txt`, items H10-1 to H10-10, with independent code in
`working/referee_mm_h10/`): 0 MUST-FIX, 2 SHOULD-FIX, 8 MINOR, all accepted and applied (§7). The verdict stands. The
lever section turned out to be record content, and the coverage of the lemma was widened.

Aliases: ES = `../e_series_2026-10/NOTE.md`; DLR = `../dynamics_last_round_2026-10-27/NOTE.md`;
BP = `../dynamics_blueprint_2026-10/NOTE.md`; FS = `../boson_channel_tests_2026-10-31/frontier_survey/REPORT.txt`;
NAS = `../nonadditive_spectral_2026-10/NOTE.md`; ITER_05 = `../vacuum_bit_loop_2026-10/iterations/ITER_05.md`;
SU16 = `../vacuum_su16_exchange_2026-10/NOTE.md`.*

## 0. In brief

- **Verdict: CLOSED for route (b)**, as "CLOSED (theorem), for the vacuum bit η". As a dynamics source, H10 reduces to
  door 0: any coset model built on these algebras would be a definition, not a derivation (DLR §2.2).
- **The class splits cleanly.** It turns on the form k carried by the extra node of a rank-10 tree T_{2,k,10−k} whose
  level zero is gl(10) [R: DLR §2.2].
  - **Odd k** (k = 3, 7: E10; k = 5: T₂,₅,₅; k = 1, 9: the finite A10): level parity, since Σm_a = kℓ (DLR §2.2; ES §4
    for E10). Odd levels flip the fibre chirality, so there is no chiral 16 [R].
  - **Level zero without so(10)** (DE10, with gravity line gl(9); K(E9), with so(9)): the (6,4) frame is lost [R].
  - **Even k.** k = 2 (or 8) gives D10 = O(10,10), which is finite (generalised geometry, CLOSED-NEW in GBM A2) [R].
    k = 4 (or 6) gives T_{2,4,6}, the only infinite case. It acts on the chiral 16 with image su(8,8): "PASS-EMPTY" [R].
- **New here: the blindness lemma** [A + C; confirmed independently by the referee].
  - In the (6,4) frame, a level-one generator that keeps the chiral 16 lies in 16 ⊗ 16̄ = 1 ⊕ 45 ⊕ 210.
  - One nonzero 4-form generator together with so(6,4) generates all of su(8,8). This was checked for a random 4-form
    and for coordinate 4-forms of every type (0 to 4 V4 indices): 255 dimensions each [C; referee R1-R2].
  - The reason: Λ⁴V is absolutely irreducible under so(6,4); its commutant is R (referee R5).
  - The algebra's only invariant Hermitian form is the Krein form A, with signature (8,8). It contains every one of
    the 63 generators of su(8) on each chiral half, checked element by element (referee R2).
  - So D5 and the entangled point E are K-conjugate, and every K-invariant functional of the Majorana condensate is
    blind to the bit η (NAS Fact 1).
  - More generally, every K-image on the 16 larger than so(6,4) + gl(1) is η-blind (§2).
  - To select D5, K would have to be broken. The direction of the breaking then becomes the datum: the outside
    search's relocation (§3.1 there).
- **The record's fixed signs, carried by the coset** [R + C].
  - A T₂,₄,₆ coset with the (6,4)-twisted involution puts the (6,4) norm on its level-one fields. That norm is
    (−1)^(number of V4 indices): compact (+) versus left–right-mixing (−) in su(8,8).
  - The record already has these norms and their reversed (ghost) sign for the L–R block's exchange (ITER_05 §3.1;
    I5-01a; SU16 l.137-139; FS row 15 and §5 risk 4).
  - FS's two levers both point the wrong way under them: χ₋ suppression, and a (10,2,2) excess over its Casimir
    partner, the (15,1,3). This would hold if a coset model exchanged its level-one fields through non-derivative
    couplings. It does not: it couples through derivatives, and its negative-norm directions are ghosts.
    - χ₋ is the Λ⁴V4 singlet. FS defines it so (FS l.33, §2.7; ITER_05 §3.1) [R]: χ₋ is the L–R grading
      P_LL − P_RR, which on the 16 is the product of the four V4 gammas. It is attractive, which FS already found is
      the wrong sign.
    - The (10,2,2) is repulsive, where the lever needs it in excess. This is FS's lever for the families that tie
      c_X10 to c_R153. In general FS needs c_R3 + c_X10 > 2b (FS l.23).
  - New here is only that the T₂,₄,₆ coset has these norms.
- **No theory stands behind T_{2,4,6}** [R]. It is not hyperbolic, and no dilaton-free gravity-plus-form theory
  realises it with a gl(10) level zero (DLR §2.2).
- **What is left.**
  - With this, BP's door table has no UNTESTED row left.
  - Still open in the record:
    - the OPEN-GENERIC doors: H3's independent connection, H8's fermion towers, H12† and door 0;
    - seam O17, which can only characterise.
  - No test is recommended.

## 1. What H10 is, and what the record already had

- **The hypothesis** (BP H10, l.198-201). The family lies in a finite-dimensional representation of K_θ(E10), with θ
  the (6,4)-twisted involution. The fibre chirality is the spin lift Ω of −1 ∈ SO₀(6,4) [R].
- **NG-G4** (BP §2.4, l.612-632). Ω acts as (−1)^level, so no K(E10)-invariant subspace has one chirality.
  - "H10 dropped, first way" is another hidden symmetry: UNTESTED, low prior.
  - The second way, a chirality that is not the lift of −1, is CLOSED. The third way leaves Kac–Moody altogether [R].
- **BP §3.2 item 4** (l.925-926): "Build K(DE10), or another algebra whose level zero contains so(6,4) without −1
  acting as (−1)^level, in the (6,4) frame. Low prior." [R]
- **DLR §2.2 (27 Oct) did most of this** [R]:
  - DE10's longest A-chain has 8 nodes, so its gravity line is gl(9) and it loses the frame.
  - The even-form family T_{2,k,10−k}, in which T_{2,4,6} is the unique infinite case.
  - A prototype: the twisted relations hold, and γ_F commutes with K, so the 16 alone is a module. The image has
    dimension 255 and an (8,8) invariant form, positive on (4,2,1) and negative on (4̄,1,2), so it is su(8,8).
  - The level-one generator lies in the 210 current channel, not in the Sym²(16) Yukawa and Majorana menu.
  - Verdict: "PASS-EMPTY. Door H10 stays UNTESTED as dynamics."
- **This note** answers the dynamics question for route (b).

## 2. The blindness lemma [A + C]

- **Statement.** Take a Kac–Moody algebra with a (6,4)-twisted involution θ and a gl(10) level zero. Suppose its K_θ
  acts on the chiral 16 by itself (no level parity), and some level-one generator acts on the 16 as a 4-form or a
  6-form. Then:
  - K_θ's image on the 16 contains su(8,8). It is su(8,8) or u(8,8) when K preserves ψ†Aψ, and sl(16,C) as a real
    algebra otherwise (referee R3, R6);
  - that image contains su(8) on each chiral half, in particular on the right-handed carrier 8 = (4̄,1,2);
  - so every K_θ-invariant functional of the Majorana condensate H ∈ Sym²(8) takes the same value at D5 and at E. It is
    blind to η.
- **Proof sketch.**
  1. A generator that preserves the 16 is an even element of the Clifford algebra, so it lies in 16 ⊗ 16̄ = 1 ⊕ 45 ⊕
     210. The 45 is level zero. On the chiral 16 a 6-form is ±i times the dual 4-form [C, referee R3]; with the phase
     that preserves ψ†Aψ it is the dual 4-form generator.
  2. Λ⁴V is an absolutely irreducible so(6,4)-module [L; referee R5: commutant R]. So the so(6,4)-module spanned by
     one nonzero 4-form generator is all of the 210.
  3. 45 ⊕ 210 = 255 = dim su(8,8). The generated algebra preserves the (8,8) form, its only invariant Hermitian form
     (referee R2), so it is su(8,8). C1 gives 255 for a random 4-form, for Γ⁶⁷⁸⁹ and for Γ⁰¹²⁶; the referee gives 255
     for every coordinate type. Level zero alone gives 45.
  4. su(8,8) ⊃ s(u(8) ⊕ u(8)) ⊃ su(8)_R; the referee checked all 63 generators on each half. D5 and E are both rank
     one: H = vvᵀ, and SU(8) is transitive on unit vectors of C⁸ (NAS Fact 1, check c1) [R]. So they are
     su(8)_R-conjugate.
- **The 2-form case.** It adds only i·so(6,4): 90 real dimensions, so(10,C) as a real algebra [C: C1(c); referee R4].
  - It is the finite D10, which the record closes as generalised geometry [R].
  - D10's level-one B-field is in Λ²V = 45, which contains the PS adjoint. But it couples to fermions through H = dB,
    a derivative, so it gives no linear coupling to the marginals [A].
  - It is η-blind too: so(10,C) has an open dense orbit on the 16 (referee R4), so every continuous K-invariant
    functional is constant there.
- **What would escape the lemma: only K-breaking.**
  - A constant coset value is G-equivalent to the base point and breaks nothing.
  - K is broken by the coset velocity, whose direction is initial data, or by a G-breaking potential, which is
    declared. Either way the direction is the datum: relocation (outside search §3.1).
  - The lemma also assumes the family's 16 is a K-module by itself. A family inside a larger K-module brings extra
    fermions.
- **Coverage without enumerating algebras** [referee R1–R6].
  - A real Lie algebra of operators on the 16 that contains the spinor so(6,4) and has a nonzero Λ⁴ component contains
    su(8,8) (real phase) or sl(16,C), hence su(8) on each half.
  - One whose extra part is i·so(6,4) is so(10,C), with an open dense orbit.
  - Only an image inside so(6,4) + gl(1) (K acting through level zero, which is SO(6,4) invariance; I2-03,
    REFORMULATION) is not η-blind.

## 3. The fixed signs on Λ⁴V and the two frontier levers [C + R]

| piece of Λ⁴V | V4 indices | dim_R | (6,4) norm | in su(8,8) |
|---|---|---|---|---|
| (1,1,1) = vol(V4) = χ₋ | 4 | 1 | + | compact |
| (15,1,1) | 0 | 15 | + | compact |
| (15,3,1) ⊕ (15,1,3) | 2 | 45 + 45 | + | compact |
| (10,2,2) ⊕ (10̄,2,2) | 1 | 80 | − | L–R mixing |
| (6,2,2) | 3 | 24 | − | L–R mixing |

[C: C2 confirms the commute/anticommute rule with the Krein form on all 210 products; C3 gives the signatures; the
referee re-derived both (S1). ITER_05 §3.1's referee computation found the same 24 + 104 negative components.]

Λ²V for comparison: the PS adjoints (15,1,1), (1,3,1), (1,1,3) are positive and the (6,2,2) is negative. This matches
the min–max scoping's 5-form and spinor readings.

- **The levers** [R: FS §0 l.39-41, §5, §6 S4 l.448-451]:
  - χ₋ suppression;
  - a (10,2,2) excess of 3, 16 or 41 % over its Casimir partner, the (15,1,3) (C₂ = 6 for both). This holds in the
    families that tie c_X10 to c_R153. In general FS needs c_R3 + c_X10 > 2b (FS l.23).
- **The record's reading** (FS §2.7, l.216-217): "an SO(6,4)-covariant singlet mode has positive norm and attractive
  exchange: it lowers the Majorana double trace, never raises it."
- **Applied to the table:**
  - χ₋ is attractive, as FS found.
  - The (10,2,2) has negative norm, so its exchange is reversed (a ghost direction, I5-01a), while its Casimir partner,
    the (15,1,3), is attractive.
- **Scope.** FS's sign is for SO(6,4)-covariant singlet modes with linear, non-derivative couplings to first moments
  (FS 2.6–2.7). A coset sigma model couples its level-one fields to fermions only through derivatives, and "vectors
  give nothing at constant fields" (FS l.393).
- **So** the reversal of both levers is record content. New here is only that a T₂,₄,₆ coset carries these norms on
  level one.

## 4. Verdict and what is left

- **H10 for route (b): CLOSED (theorem), for the vacuum bit η.**
  - Odd forms fail by level parity [R]. Frames without so(10) lose the fibre [R].
  - Even forms fail in one of two ways.
    - With only 2-forms the algebra adds i·so(6,4), is finite and is η-blind [R + C].
    - With a 4-form or 6-form, K's symmetry is blind to the bit (§2).
  - K-breaking backgrounds relocate the bit.
- **H10 as dynamics** reduces to door 0. T_{2,4,6} has no hyperbolic billiard and no known supergravity, so a coset
  model on it would be a definition, and the lemma makes its K-invariant sector blind [R + A].
- **Not enumerated:** Kac–Moody algebras whose level zero contains so(6,4) without a gl(10) gravity line; higher-rank or
  cyclic diagrams; Borcherds algebras.
  - Every K-image on the 16 larger than so(6,4) + gl(1) is η-blind: one with a Λ⁴ component contains su(8,8) or
    sl(16,C), and so(10,C) has an open dense orbit (referee R1–R6).
  - So their only ways out are K-breaking, which relocates the bit, and K acting through level zero alone, which is
    SO(6,4) invariance (I2-03, REFORMULATION).
- **Record consequence** (applied to BP on 9 Nov at the author's request: the table row, the counts after the table,
  §2.4, §3.2 item 4, the untested-doors line and §9.3):
  - BP's door table row H10 could move from UNTESTED to "CLOSED (theorem), for the vacuum bit η". The grounds: odd
    forms by level parity, D10 finite (and η-blind), 4- and 6-forms by the blindness lemma, and K-breaking backgrounds
    relocating the bit. As dynamics it is door 0.
  - Cite this note, DLR §2.2 and ES §4.
  - BP l.1338 and the counts after the table ("UNTESTED 1 (H10, low prior)", l.906) change with it.

## 5. Checks

- `working/h10_checks.py`. Run 3 is the cited output, `working/h10_checks_output.txt`.
- Run 1 (`h10_checks_run1_output_BUGGY.txt`) undercounted C1(b) as 160. The closure loop stopped when only the last
  chunk of a round added nothing. Fixed by counting every addition in the round.
- Run 2 (`h10_checks_run2_output_C3BUG.txt`) merged the (10,2,2) and (6,2,2) blocks in C3. np.isclose's relative
  tolerance was too loose at large keys. Fixed with exact matching of the rounded keys.
- C2 was unaffected by both bugs. No python process was left running.
- The referee's independent code (`working/referee_mm_h10/ref_h10_lemma.py`, `ref_signs_norms.py`) used its own
  gammas, conjugated by a random unitary, with scattered timelike directions. It reproduced every number here.

## 6. Limits

- The irreducibility of Λ⁴V and the uniqueness of the (8,8) form are now checked numerically (referee R2, R5), not
  proved here.
- FS's "positive (6,4) norm is attractive" is for linear, non-derivative singlet couplings. A coset model couples
  through derivatives and nobody has built one, so its actual exchange signs are not known.
- Which phase the twisted relations of a 6-form node select was not checked. Either phase is η-blind.
- Higher-rank, cyclic and Borcherds algebras were not enumerated. The coverage statement in §2 covers them for η.

## 7. Referee dispositions (9 Nov)

All 10 H10 items of `working/referee_mm_h10.txt` were accepted and applied.

- **SHOULD-FIX.**
  - [H10-1] The lever reversal is record content (ITER_05 §3.1, I5-01a, SU16 l.137-139, FS row 15). Only "the
    T₂,₄,₆ coset carries these norms" is new.
  - [H10-2] "No untested door left" is scoped to BP's table. The OPEN-GENERIC doors and O17 remain.
- **MINOR.**
  - [H10-3] χ₋ is FS's own definition, and FS is quoted directly.
  - [H10-4] The scope of the sign reading and of the second lever.
  - [H10-5] The 6-form's ±i phase.
  - [H10-6] The odd-k list.
  - [H10-7] The escape (K-breaking by velocity or potential) and coverage without enumeration.
  - [H10-8] The 2-form case's content and η-blindness.
  - [H10-9] The D5–E conjugacy citation.
  - [H10-10] BP's grade wording and the dependent lines.
