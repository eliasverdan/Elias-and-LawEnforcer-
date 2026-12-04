# Seam O1: sub-case (g) of door H22† on K = S⁵/ℤ₃ (scoping, 3 November 2026)

*Scoping by argument. No code was run, nothing is pre-registered, and nothing is refereed. Nothing in the record is
edited, and nothing is committed. The record was checked first: no note computes this variant. It is listed as
untested in DN l.107, BP l.1138 and l.1193, CSP §7, and VBL O1.*
- *Aliases: CSP = `../door_h22_g_cs_parity_2026-10-15/NOTE.md`; DN = `../door_h22_sector_selection_2026-10/NOTE.md`;
  TS = `../../RESULTS_2026-09-30_testS_superselected_D5.md`; KKR = `../kk_repair_2026-09-27/SYNTHESIS.md`;
  O5 = `../o5_wb_stability_2026-11-03/NOTE.md`.*
- *Tags: [R] record, [A] argument here, [L] literature, [I] inference.*

> **Referee (3 Nov, `../state_rule_scoping_2026-11-03/working/referee.txt`: 2 MUST, 2 SHOULD, 4 MINOR; all
> accepted).** These override §0 and §1 below.
> - MUST, the boson step. Conjugation on ℂ³ sends the ℤ₃ generator to its inverse, so it maps each sector to its
>   conjugate (W_B → W̄_B), and it leaves the 4D ε untouched. It relates θ(ρ) to θ(ρ̄); it does not force zero.
>   - The correct reason: the bulk action has no ε structure. A reflection of M⁴ times the identity on K fixes every
>     sector, and the regulator must respect it.
>   - This holds equally on L(3,1), so "stronger than on L(3,1)" is withdrawn.
> - MUST: "door H22† has no open sub-case on either K" (§1) is withdrawn.
>   - Under CSP's KILL_TEST rule, where declared parity-even terms count (KILL_TEST.txt l.75), leg (ii) on S⁵/ℤ₃ is
>     uncomputed, so the residue is UNDECIDED, not only MODEL-BUILDING. It is likely to fail, since parity composed with
>     conjugation maps W_B off itself [I].
>   - DN is a screen, not an exhaustion.
> - SHOULD: Lichnerowicz is correct (flat twists; S⁵/ℤ₃ is spin, with a unique spin structure, since π₁ has odd order)
>   but beside the point. Induced CS terms come from massive fermions through η-invariants (CSP l.73–74), not from zero
>   modes. The bulk leg dies because the record's bulk content is bosonic.
> - MINOR: KKR vacuum referee l.26 states the 4-of-16 descent. |λ| = 5/(2R) is literature (the Friedrich bound).
> - **Grade:** CLOSED under the scoping's wording stands, on the corrected argument. Under the KILL_TEST rule the
>   residue's leg (ii) is UNDECIDED.

## 0. Result

**O1: CLOSED under the scoping's wording [A], by the content condition, with an argument that does not use chirality.
The residue is a declared, parity-even nine-dimensional CS term: MODEL-BUILDING, which does not move the input count.**

- **Why S⁵/ℤ₃ looked different.** CSP's main kill, condition (ii), rests on L(3,1) being chiral: every lift of parity
  reverses the seven-dimensional orientation, so it flips every CS term (CSP §0 item 1) [R]. S⁵/ℤ₃ is amphicheiral,
  since complex conjugation on ℂ³ reverses its orientation and normalises the ℤ₃ (CSP l.290, check T3) [R]. So on
  M⁴ × S⁵/ℤ₃, parity composed with conjugation preserves the nine-dimensional orientation, and a quintic CS term *can*
  be parity-even. Leg (ii) is therefore genuinely open there.
- **But the content leg fires before (ii) is reached** [A]. DN's kill test says (g) "dies if … the construction's
  content cannot induce such a term" (DN l.744). CSP's §0 item 3 argument carries over:
  - **Bulk bosons.** An induced CS coefficient is odd under orientation reversal. The bosonic bulk action is invariant
    under conjugation, an orientation-reversing isometry of S⁵/ℤ₃. So it induces no CS term at any order. This is
    stronger than on L(3,1), where the record needed a reflection of the bulk action rather than an isometry of K.
  - **Brane fields** are four-dimensional and induce only brane-localised terms [R, CSP].
  - **The spectral action** is a real trace invariant [R, CSP].
  - **Bulk families do not exist** [A + L]. Round S⁵/ℤ₃ has positive scalar curvature. By the Lichnerowicz formula,
    D² = ∇*∇ + R/4 (flat twists add no curvature term), so a Dirac operator twisted by any flat connection has no zero
    modes. A massless bulk spinor therefore has no four-dimensional zero mode in any sector, and with a constant mass
    the gap only grows. This generalises CSP's L(3,1) bound |λ| ≥ 3/(2R) to every positively curved K with a flat twist.
    KKR's Killing-spinor family is not a counterexample: Killing spinors on round S⁵ have |λ| = 5/(2R), not zero
    (KKR vacuum referee l.26, on the 4-of-16 descent) [R + L].
  So the construction's content induces no CS term on S⁵/ℤ₃, and (g) dies there as it did on L(3,1).
- **The residue** [A]. Under CSP's `KILL_TEST.txt` rule, which also counts terms "declared without breaking P" (CSP
  §0 item 3, referee F3), a parity-even CS₉ term is admissible on S⁵/ℤ₃, unlike on L(3,1). Then (ii) would need
  computing: the CS₅ invariants of the flat ℤ₃ sectors, and whether parity with conjugation forbids the fractional
  ones. The result would still be a declared construction: a new level (a constant), a declared term, and the Haar
  quench, three declared ingredients for one datum, as CSP said of the L(3,1) pair (S-iv). So at best MODEL-BUILDING.
- **Two further costs, from the record.**
  - Choosing K = S⁵/ℤ₃ with W_B is itself declared: "the ℤ₃ is not canonical" (KKR control referee l.81) [R].
  - O5's estimate carries over in form, with B independent of R.

## 1. What this does to the state-rule direction

- With O1 closed under the scoping's wording, door H22† has no open sub-case on either recorded K. So the state-rule
  direction through a D5-metastable sector (way out W3) is closed for the record's internal spaces.
- What stays:
  - (W1), relaxation of η: MODEL-BUILDING;
  - the residue above, if the author counts declared parity-even terms: MODEL-BUILDING;
  - a D5-metastable mechanism other than W_B, which the record does not have.
- No declared input moves.

## 2. Limits

- The content argument is [A], unrefereed. Its step "an induced CS coefficient is odd under an orientation-reversing
  symmetry of the bulk action" is standard for parity-invariant regularisations [L]. A regulator that breaks parity
  (as Pauli–Villars masses do in odd dimensions) could induce a term at the level of a declared counterterm, which is
  the residue's case.
- The residue's leg (ii) is not computed: the CS₅ values of the flat ℤ₃ sectors on S⁵/ℤ₃ and their parity images.
- Only the round metric is considered. A squashed S⁵/ℤ₃ (KKR's Hopf-squashing mode) keeps positive scalar curvature
  for small squashing, so the Lichnerowicz step survives there; large squashing is not covered.
