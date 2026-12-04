# Sitarz's fermionic spectral action as a source of κ: a scoping (9 November 2026)

*Fork of the main session. The author chose "Scope Sitarz's κ term" after the referee of the min–max scoping
(`../minmax_scoping_2026-11-09/NOTE.md` §4, corrected by referee item MM-1) left Sitarz's four-fermion exchange as the
one thread of the day not closed outright. It had the right sign for κ, its size depended on the regulator reading and
on the cutoff's moments, and it was graded "at most MODEL-BUILDING".

The question: with the record's own normalisation, does that term supply κ, and with gauge loops all of (i)?

Tags: [R] the record; [C] computed here (`working/sitarz_size.py`, output `working/sitarz_size_output.txt`); [A] argued
here; [L] literature; [P] Sitarz, arXiv:0808.4127. Not pre-registered, not refereed, not committed.* *14 Nov (record update): committed since, in ffc152a (11 Nov).*

## 0. In brief

- **Verdict: CLOSED as a source of (i)** on the record's arena and normalisation. It is MODEL-BUILDING only on the
  decuplet carrier, with the cutoff moments freed and tuned into a narrow window. Four reasons, any one of which
  suffices on the strict-K2 arena:
  1. **Its own reading selects E.**
     - The term exists only through power divergences, that is, with a momentum cutoff. In a mass-independent reading
       it carries an extra (m_R/Λ)⁴ and vanishes (referee MM-1).
     - Under a positive momentum cutoff the gauge Λ² term, proportional to tr m_V², sends η to E on the strict-K2
       arena: −0.95 b at w = M_N and −10.6 b at w = m_R (crux rem:sign:loops, l.2667–2672; RO) [R].
     - Sitarz's terms depend only on the Takagi values, so they tie D5 and E (referee Z4; NAS Fact 1).
     - So in the one reading where the term exists, the vacuum it helps make rank one is E, not D5 [A].
  2. **With the record's normalisation it is negligible.**
     - f₀ is traded for the gauge coupling. f₂Λ² is fixed by Newton's constant: "the same coefficient fixes Newton's
       constant" (crux num:rem:tunings; CC2007). The spectral cutoff is Λ = 1.2×10¹⁵ GeV, from unification (crux
       l.3074).
     - Then the exchange is R ≈ (0.08–0.25)(Λ/M̄_Pl)⁴ of the bosonic single trace: 5×10⁻¹⁵ to 1.5×10⁻¹⁴ at the
       record's Λ [C].
  3. **Even with Λ free it needs a tuned Planck-scale cutoff.**
     - R reaches 1 only at Λ ≈ 1.4–1.9 M̄_Pl (3.5–4.5×10¹⁸ GeV).
     - Li's boundedness window (net single trace negative, double trace larger) is then 3–19 % wide in Λ [C]. That is
       a tuning, and it sits above the reduced Planck mass.
     - It is also far from the scale where the spectral gauge relations g₄ = g_L = g_R hold. With strict K2's content
       they meet near 10¹⁵ GeV (crux l.3074; W2).
  4. **Its frame is already excluded.** The spectral relations behind f₀ and f₂ are excluded by the top mass, with
     misses of 4–13 GeV against allowances near 1 GeV (crux Prop. num:prop:spectral) [R]. Sitarz's correction is
     10⁻¹⁴ of the quartics there and cannot repair them [A].
- **The decuplet carrier (premise B2).** On the decuplet a rank-one block is a product (crux l.2711–2712), and the gauge
  Λ² terms cannot tell decuplet directions apart (W1 Step 10) [R]. So there κ alone would give D5.
  - It would need B2 (declared).
  - It would also need the four-fermion strength f₀/f₂² freed from g and Newton's constant (declared) and tuned into
    the window.
  - The term has no quantum definition [P; referee].
  - So the trade is (i)'s sign for at least two declared items: MODEL-BUILDING, and no count reduction (R5 clause 1).
    It predicts nothing generic Pati–Salam lacks: a contact term at the Planck scale (clause 2).
- **What it shows** [A]. This is the record's pattern again. The reading that gives κ the right sign is the reading
  that gives η the wrong one (RO: "the bit is the choice of reading"). A κ source helps only where η is already
  settled, which is the decuplet carrier, a premise.

## 1. The question

- **The term** [P; referee MM-1, Z1–Z5].
  - Sitarz's action Tr f((D + P_Ψ)²) has, at the next order, the non-derivative term (Ψ̄DΨ)². Its coefficient, with Ψ
    normalised by the action's own kinetic term, is c ≈ 2π²k f₀/(f₂²Λ⁴), with k = 2 (k = 3 as printed).
  - In the Majorana sector its Hartree piece is a positive double trace, and its exchange piece a negative single
    trace. Both favour rank one at fixed norm (referee Z3), and both are functions of the Takagi values (Z4).
  - Relative to the bosonic single trace f₀/(2π²), the exchange is R = kκ_F/(64 f₂²), with κ_F ≈ 4–8 a combinatorial
    factor (referee Z5; not computed exactly).
- **What would be needed.** For the term to supply κ, the net single trace must be negative (R > 1). The quartic at
  rank one must also stay bounded (Hartree double trace > net single trace). Then (i) follows if η is settled.
  - By cor:onebit on the decuplet: a rank-one block there is a product.
  - Or by a gauge tilt with the right sign in the same reading.

## 2. The size with the record's normalisation [C]

- **The normalisation** [R].
  - f₂ from Newton's constant. CCM's Einstein–Hilbert coefficient 96f₂Λ²/(24π²) = 1/(16πG) gives
    f₂ = (π²/8)(M̄_Pl/Λ)². The factor is [L, from memory], O(1)-uncertain. The record states the tie in crux
    num:rem:tunings.
  - f₀ cancels in R.
- **Results** (`working/sitarz_size_output.txt`):

| Λ (GeV) | f₂ | R (k = 2–3, κ_F = 4–8) |
|---|---|---|
| 1.2×10¹⁵ (the record's spectral cutoff) | 5.1×10⁶ | 4.8×10⁻¹⁵ to 1.5×10⁻¹⁴ |
| 10¹⁶ | 7.3×10⁴ | 2×10⁻¹¹ to 7×10⁻¹¹ |
| 10¹⁷ | 730 | 2×10⁻⁷ to 7×10⁻⁷ |
| 10¹⁸ | 7.3 | 0.002 to 0.007 |
| 2.4×10¹⁸ (M̄_Pl) | 1.23 | 0.08 to 0.25 |

- **R = 1** at Λ = 1.42–1.87 M̄_Pl (3.5–4.5×10¹⁸ GeV).
- **Li's window.** 1 < R < κ_F/(κ_F − κ_H), with the Hartree-to-exchange ratio κ_H/κ_F taken between 1/8 and 1/2 (not
  computed here). That is 3.4–18.9 % wide in Λ.
  - The lower ratio matches the record's uniform-exchange band, 1 < c < 8/7 (FS, as summarised in the author's memory
    file).

## 3. The reading problem [R + A]

- **Mass-independent reading.** The term vanishes, through the extra (m_R/Λ)⁴ (referee MM-1).
- **Cutoff reading, strict-K2 arena (with the sextet).**
  - The record's gauge tilt on the rank-one orbit is dominated by the Λ² term, proportional to tr m_V², which is
    largest at D5. It gives −0.95 b at w = M_N and −10.6 b at w = m_R, towards E (crux rem:sign:loops, l.2667–2672;
    RO l.92–97) [R].
  - A Λ² term grows as Λ² relative to every quartic term. Raising Λ towards the Planck scale, where Sitarz's term would
    reach b, makes it larger still [A].
  - Sitarz's terms tie D5 and E. So the combination is rank one and E: colour-breaking.
- **Cutoff reading, decuplet carrier (B2).**
  - The Λ² gauge terms are multiples of the norm on each irreducible multiplet, so they cannot tell decuplet directions
    apart (W1 Step 10, REPORT l.250–258) [R].
  - On the decuplet a rank-one block is a product (crux l.2711–2712) [R].
  - So D5 would follow if R were in Li's window. That is §4.

## 4. The decuplet carrier and the count

- **What it costs.**
  - B2: the Majorana field in the decuplet only, a declared premise of the gauge-loop line.
  - Freeing f₀/f₂² from the gauge coupling and Newton's constant, or a Planck-scale cutoff in conflict with the
    spectral gauge relations. Either way the strength is declared, and it must sit in a 3–19 % window.
  - A quantum definition of Sitarz's action, which the paper does not give. In a Grassmann reading P² ≠ P adds a
    (Ψ†Ψ)² term (referee MM-1).
- **R5.**
  - Clause 1: (i)'s sign out, at least B2 and a tuned strength in. No reduction.
  - Clause 2: a contact interaction at Λ near the Planck scale, unobservable, and generic to any four-fermion
    completion. CLAUSE2-NONE.
- **Grade.** MODEL-BUILDING on B2 with freed moments. CLOSED otherwise.

## 5. Checks and limits

- `working/sitarz_size.py` is arithmetic on the referee's formula for R and on CCM's Einstein–Hilbert normalisation.
  - It does not compute κ_F or κ_H, so the window's width is a range.
  - The R = 1 location moves as (κ_F)^(−1/4), a factor of about 1.2 across the range.
- The η argument rests on the record's cutoff-reading tilt (crux rem:sign:loops; RO) and on W1 Step 10. No new tilt
  was computed.
- The f₂ normalisation is CCM's for three families of 16 with right-handed neutrinos, from memory. An O(1) change moves
  the R = 1 scale by its square root and does not affect the conclusion at the record's Λ (14 orders of magnitude).
- Unrefereed.
