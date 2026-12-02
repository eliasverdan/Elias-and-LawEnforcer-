# Screen L120: the three-family 120 loophole of the monotone anti-correlation (16 November 2026)

*Author, 16 Nov: "proceed as recommended", then "Yes, referee both".*

- *Files: `BRIEF.txt` (written before the computation, with the definitions and verdicts); `working/l120_check.py` and
  `working/l120_check_output.txt`; `working/REFEREE.txt` with the referee's own code in `working/referee/`;
  `DISPOSITIONS.txt`, which takes precedence over this note.*
- *Refereed once on 16 Nov: STANDS-WITH-CORRECTIONS, 1 MUST, 7 SHOULD, 6 MINOR, all accepted. The text below is the
  corrected version. Nothing outside this folder was edited.*
- *Order of work: the fixed-matrix reading (script §4) was added after the first run had returned CLOSED. Its
  definitions were not fixed in advance.*
- *Tags: [R] record, [C] computed here, [I] inference.*

## 0. Short answer

**Verdict.**
- **In the brief's reading: L120-CLOSED, by the first clause of CLOSED.** The lightest Dirac multiplet is
  family-antisymmetric and degenerate.
- The brief's second clause, a strictly negative compact-channel weight, is met by every feasible point but is not
  used. It rested on the brief's hypothesis that positive weights are the healthy ones, which BIG's (iv) paragraph
  does not support.
- **A fixed-matrix reading, outside the brief, meets the letter of the brief's OPEN.** It is filed as RELOCATES on an
  inference [I]: it replaces whole multiplets by declared fixed combinations of the symmetric and antisymmetric
  family parts, and it needs a boost-channel weight that no mediator on record supplies. On that inference the ledger
  does not change.

**What the computation shows.**
- **The loophole lies only in the non-positive orthant** [R, REFEREE_T2_T3 l.100-103; C, 0 of 4 × 10⁵ samples in each
  reading]. Part (A) of the theorem is untouched by the 120.
- **A non-positive orthant is not excluded by sign alone** [I]. BIG's (iv) paragraph has gauge loops giving either
  sign, by scheme and boundary mass. This reverses the brief's step 4. The earlier referees called the loophole
  one-signed, not ghost-free.
- **It needs a boost-channel weight of the compact sign** [C]. In both readings w_p, the weight of the (6,2,2)
  channel, must be strictly negative.
  - Pati–Salam gauge loops have w_p = 0 and fail for both overall signs. With a boost weight b added they still fail
    when both sextets are present. With one sextet field in the fixed-matrix reading, −(1,½,½,0) with b < −8/κ gets
    both right [C, by hand, after the referee read; not itself refereed].
  - The SO(10)-symmetric direction, (1,½,½,1) in this normalisation, fails: the decuplet ties the 126's sextet.
  - On the fibre that channel has the opposite sign to the compact ones [R, state_structures NOTE l.77].
  - So no mediator on record supplies the weight [I]. Whether any completion has a compact-signed (6,2,2) vector at
    these weights was not tested.
- **Multiplet reading** (the brief's: whole multiplets, one bare Dirac mass). Both conditions hold exactly when
  2|w₆| < |w_p| < |w_R| + |w₆|/2. The lightest Dirac multiplet is then always the family-antisymmetric (1,2,2). Its
  vacuum value gives every colour block the singular values (m, m, 0): m_t = m_c and m_u = 0 at tree level. The
  referee found the same under every other definition of (iv) tried.
- **Fixed-matrix reading** (content F: one doublet field per channel and Higgs column, with a fixed family matrix).
  The boost Casimir is a mean: 6 + 12a₁ on the (1,2,2) and 14 − 4a₁₅ on the (15,2,2), with a the antisymmetric
  fraction of the family matrix. (iv) holds exactly when κ = 12a₁ + 4a₁₅ − 8 > 0 and |w_p|κ > 8|w₆|. So a₁ > ⅓, and a
  top-dominated light doublet (a₁ at most about ½) needs a₁₅ > ½ and |w_p| > 4|w₆|. The fermion masses do not exclude
  this.
- **A correction to my recommendation.** I expected the loophole to die on the antisymmetric Yukawa matrices alone.
  That holds only in the multiplet reading.

## 1. The computation

Channel vectors (C₆, C_L, C_R, C_p), in the normalisation of REFEREE_T2_T3 l.82-84. The referee recomputed all of them
with an independent build.

| Multiplet | Vector |
|---|---|
| (10,1,3) decuplet | (9,0,8,12) |
| sextet of the 10 | (5,0,0,4) |
| sextet of the 126 | (5,0,0,20) |
| A = (1,2,2) ⊗ Sym² | (0,3,3,6) |
| B = (1,2,2) ⊗ Λ² | (0,3,3,18) |
| C = (15,2,2) ⊗ Sym² | (8,3,3,14) |
| D = (15,2,2) ⊗ Λ² | (8,3,3,10) |
| (6,1,3) of the 120 | (5,0,8,12) |
| (10,1,1) of the 120 | (9,0,0,12) |

**Why B and D are family-antisymmetric** [C, referee]. A Dirac term with family matrix K, symmetrised over the two
copies of 16 ⊗ C³, splits as (ℓr + rℓ) ⊗ (K + Kᵀ) plus (ℓr − rℓ) ⊗ (K − Kᵀ). The first lies in Sym²(16) ⊗ Sym²(C³),
the second in Λ²(16) ⊗ Λ²(C³). The split is defined in the common family basis of the two copies; it is invariant
under K → U K Uᵀ only. The rule fixes that basis, because its channel operators act as ρ(T) ⊗ 1.

**Multiplet reading.** The ordering is right when the decuplet is strictly below both sextets. (iv) is right when the
lightest Dirac multiplet is a (1,2,2), strictly below C and D. There is one bare mass for the whole Dirac block. For
w ≤ 0, with a_i = |w_i|:
- B − A = (0,0,0,12), so B is never above A, and strictly below it unless w_p = 0.
- C − B = (8,0,0,−4): B below C needs a_p > 2a₆. D − B = (8,0,0,−8): B below D needs a_p > a₆.
- With w_p = 0 the lightest (1,2,2) is A, and C − A = (8,0,0,8) puts C at or below it. So (iv) needs a_p > 2a₆, and
  then B is the lightest.
- Decuplet against the 10's sextet: (4,0,8,8), satisfied unless w₆ = w_R = w_p = 0. Against the 126's sextet:
  (4,0,8,−8), which needs a_p < a_R + a₆/2.
- Together: 2a₆ < a_p < a_R + a₆/2, hence a_R > ¾a_p > 0.
- The other Majorana multiplets of the three-family menu: the (6,1,3) and (10,1,1) of the 120 are never below the
  decuplet for w ≤ 0. The (6,1,3) ties it at w₆ = 0, so strictness against it adds a₆ > 0. If the L-decuplet must
  also lie below both sextets, add a_p < a_L + a₆/2.

Example: w = (−1,−3,−3,−2.5) gives decuplet − sextets = −48 and −8, and C − B = 2, D − B = 12, A − B = 30. The
record's example (−1,−1,−1,−1.2) satisfies only the weaker definition "D above B"; under the brief's definition its
lightest Dirac multiplet is C.

For monotone non-linear f the same dominance applies [C, referee]: B, C and D all dominate A componentwise. If (iv)
holds, the lightest Dirac multiplet is B.

**Fixed-matrix reading.** (iv) reads 8w₆ + w_p(8 − 4a₁₅ − 12a₁) > 0, which gives κ > 0 and a_p κ > 8a₆. What the
ordering adds depends on the Majorana content:
- with both (6,1,1) sextets as whole multiplets: a_p < a_R + a₆/2, hence a_R > ½a_p;
- with one sextet field of C_p = 4 + 16s: (16s − 8)a_p < 4a₆ + 8a_R. For a right-handed-only sextet, s = ½, there is
  no upper bound on a_p and no lower bound on a_R.

Only the decuplet and the (6,1,1) carry symmetric family matrices. A rank-one matrix y u vᵀ has antisymmetric fraction
(1 − |⟨u,v⟩|²)/2 ≤ ½; with a small second singular value the bound is slightly above ½.

**Gauge loops.** With s(1,½,½,0) + b(0,0,0,1): s = +1 would need b < −1 and b > 1; s = −1 needs |b| < 1 for the
ordering and |b| > 2 for (iv). So they fail for every b when both sextets are present [C, by hand, referee]. Against a
single sextet at the mean vector (5,0,0,12) the ordering holds for s = −1 and every b, and (iv) on fixed matrices needs
b < −8/κ. For example κ = 2 and b = −5 give (iv) = +2 and decuplet − sextet = −8 [C, by hand, mine].

## 2. What it means

- **For the theorem.** T3's three-family scope line can be made exact:
  - (A) holds at three families as at one.
  - (B′) If f is non-increasing in each argument and (iv) holds on the menu's multiplets, the lightest Dirac multiplet
    is family-antisymmetric and gives two degenerate masses and one zero in every charged-fermion sector.
  - (B″) For linear rules on fixed family matrices, (iv) needs 12a₁ + 4a₁₅ > 8 and a boost weight of the compact sign
    with |w_p| > 8|w₆|/(12a₁ + 4a₁₅ − 8).
- **For the ledger.** No change in the brief's reading. In the fixed-matrix reading, no change on the inference that
  the boost-channel mediator is declared [I].
- **Not tested.**
  - Whether any completion has a healthy (6,2,2) mediator at these weights, for example from SO(10) thresholds with
    unequal weights.
  - What content F holds for the sextet (one field or two).
  - Whether the vacuum needs the decuplet below the 120's Majorana multiplets, or the L-decuplet below the sextets.

## 3. Record lines

*Applied 16 Nov at the author's instruction ("Yes, apply them"), as dated notes: SPEC J3's (iv)/ordering bullet and §4's
searches block; the state-structures NOTE's scope line; the spec-paper plan's DISPOSITIONS (T3); a note appended to
REFEREE_T2_T3. S7 was added to `PAPERS.md`. START_HERE, the context packs, PAPER_PLAN and BIG were not touched. The
lines as proposed:*

1. SPEC J3, (iv)/ordering bullet: "16 Nov, Screen L120 (refereed once): the three-family 120 loophole lies only in the
   non-positive orthant and needs a boost-channel weight of the compact sign, which Pati–Salam gauge loops and
   SO(10)-symmetric weights do not give. On whole multiplets the lightest Dirac multiplet is then family-antisymmetric,
   with m_t = m_c. On fixed family matrices it needs 12a₁ + 4a₁₅ > 8. No count change, on the inference that the
   mediator is declared."
2. `state_structures_2026-11-14/NOTE.md` scope line and `spec_paper_plan_2026-11-16/DISPOSITIONS.txt` T3: a dated
   pointer to this note.
3. REFEREE_T2_T3 l.90: a dated pointer. The 120 has no (15,1,1); the (9,0,0,12) entry is (10,1,1) + (10̄,1,1), and the
   list omits the (6,3,1) (5,8,0,12).
