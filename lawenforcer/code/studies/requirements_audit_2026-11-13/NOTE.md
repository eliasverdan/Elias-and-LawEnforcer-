# Requirements audit: what an outside theory must supply, whether all of it is required, and where an input might go (13 November 2026)

*Written at the author's request of 13 Nov 2026: "lets check what extra things such an outside theory would need to
provide, compare them to our results and see if theres any clues as to where we might be able to eliminate some of
the inputs we currently have. lets also check if all these things that we require are indeed actually required,
perhaps we've actually made a mistake somewhere."*

- Brief, frozen before any agent read further: `BRIEF.txt`. It holds the protocol of the one new computation, Test II-3F
  (§3 there).
- Reports: `working/REPORT_A.txt` (Test II-3F), `working/REPORT_B.txt` (necessity grades), `working/REPORT_C.txt`
  (outside frameworks, the input graph, the clues).
- Referees: `working/REFEREE_BC.txt` (2 MUST, 15 SHOULD, all accepted) and `working/REFEREE_A.txt` (1 MUST,
  3 SHOULD, 6 MINOR, all accepted). `DISPOSITIONS.txt` takes precedence over the reports.
- §7 lists the record lines this note proposed. *14 Nov: applied at the author's instruction ("make the fixes") to
  BIG, SHORT, the restatement (both copies), SPEC, K3 and the outside-dynamics brief; §7 says where.*
- Labels: [R] the record (file and line); [C] computed in this audit (script named); [L] literature at source;
  [I] inference.

Paths: `BIG` = `big_paper/big.tex`; `RS` = `restatement_paper/restatement.tex`; `SPEC` =
`notes/dynamics_blueprint_2026-10/SPEC.md`; `DIP` = `RESULTS_2026-09-28_declared_input_predictions.md`; `K3` =
`notes/missing_ingredients_2026-09-22/working/K_krein_graph.md`; `P2` = the same folder's `working/P2_qft.md`.

## 0. Short answer

1. **No input drops out.** The three inputs the construction itself must declare (BIG Remark `led:rem:kinds`) all
   stand: (i), the Majorana vacuum; (ii), the doublet splitting; and (iv), the sign that lifts the (15,2,2). So does
   the rest of the ledger. No requirement on an outside theory turned out to be unnecessary in a way that would remove
   an input.
2. **But the record has made mistakes, in one reason and in several descriptions.**
   - **(ii) at three families: the record's sentence holds, but not for the reason it gives.** The new computation
     (Test II-3F, §2; refereed with independent code) is the first three-family computation of the doublet spectrum.
     RS l.2004-2005 says "remains an input in every case" without one.
     - Before (iv), the tree level does not decide (ii) robustly. The lightest top-coupled and bottom-coupled
       colour-singlet doublets are degenerate within one-loop size. The colour octets and the (3,2)_{7/6} leptoquarks
       sit with them.
     - In the inner-fluctuation span of the generic finite Dirac operator the degeneracy is exact, by an SU(2)_R that
       the Majorana vacuum does not break there.
     - In the declared content (one bidoublet and one (15,2,2)) the split is 5×10⁻⁹ to 6×10⁻⁵ of the box scale, and its
       sign depends on the neutrino Dirac texture. It is the record's sign in T0 and for generic Y_ν, and the right sign
       when the light Higgs has no Dirac neutrino coupling.
     - Once (iv) is imposed as a Pati–Salam-invariant (15,2,2) mass of at least 10⁻⁶ of the box scale, the record's
       obstruction holds in every case: a b–τ doublet is lightest, and the top doublet sits δ/4 above it.
     - So (ii) stays an input. The record's stated reason (the box makes the up-type doublet heavier by O(m_R²)) is
       right for T0 and once (iv) is in place, not before.
   - **(v) is described wrongly.** With Newton's constant taken from f₂Λ², every scalar's natural mass is
     g·M̄_Pl ≈ 1.3×10¹⁸ GeV, whatever Λ is. Reading N declares the masses anyway. The two hierarchies are tunings of
     about 10⁻⁹ and 4×10⁻³² in mass² against that scale. They are not "m_R/Λ and v/Λ", and "one coefficient sets
     both scales" is false.
   - **J6 ("the type-II term on which leptogenesis relies") holds only for texture T0.** The record itself says free
     textures allow thermal N₁ leptogenesis, but never tested it.
   - **θ̄ is not Standard Model data.** Under exact parity it is a condition on declared phases.
   - **The (iv)–orientation anti-correlation needs a common sign of the boundary mass².** Without it the gauge part
     orders both pairs correctly, but the portals to the carrier, which are larger, then decide.
   - **J4's boundary-scale windows need the (4̄,1,2) carrier,** which strict K2 excludes as a deconfined field.
   - Smaller items:
     - "(vi) implies (iii)" is shown on the linear arena only.
     - Strict K2 is the first screen for 10 of the 23 named frameworks, but decides alone for 5–6.
     - J6 and J7 are conditions the declared construction already meets, not jobs.
3. **What the outside frameworks failed on** (§4).
   - Strict K2 is the most productive filter. It is a reading, not a result. Every time the record costed relaxing it,
     the count did not fall (cone-K2 B: +2 to +5; Higgs Parity: 0 to +4).
   - Every mechanism that supplied the vacuum's direction then failed on the same requirement: a light up-type doublet
     at a stable D5.
   - The nearest miss is Higgs Parity. It is the one framework that removes both (ii) and (iv), but it breaks strict
     K2 and nets 0 to +4.
4. **Clues** (§6). All have low priors.
   - The best is a by-product of the new computation. At three families, before (iv), the light top doublet, its
     bottom partner, the colour octets and the (3,2)_{7/6} leptoquarks are degenerate within loop size. So the signs
     of (ii) and of that part of (iv) are set at one loop. The D5 sector, which breaks SU(2)_R, sets them, and they
     are computable from declared data.
   - *14 Nov: computed by Test BNL (`../box_null_loops_2026-11-14/NOTE.md`, refereed). In F the top doublet is never
     the lightest at one loop, so clue 1 is closed for F at one loop, and clue 2 is BOUND-ONLY (§6).*
   - The one tree-level case with the right sign for (ii) is a light Higgs with no Dirac neutrino coupling. It has no
     type-I seesaw term and no N-decay leptogenesis through the light Higgs.
5. **One structural reading** (§5) [I, from REPORT_A EX5 and the record's 18 Sep identity].
   - The Majorana–Dirac box is one term with three readings: the alignment of the Majorana line, the doublet
     splitting, and the type-I Dirac coupling of whichever doublet is light.
   - So (ii) is the construction's form of the seesaw's Higgs-naturalness problem. The doublet that couples ν_L to the
     heavy ν_R is the one the heavy masses push up.
   - A light doublet that escapes the push has no type-I seesaw term. It then meets a degeneracy within loop size and
     (iv).

## 1. What an outside theory must supply, and whether each item is required

Grades (REPORT_B, as corrected by REFEREE_BC):
- DATA: an observation forces it.
- CONSISTENCY: a theorem or health condition forces it.
- PREMISE / READING: a premise or a reading of the construction forces it.
- TEST-CONDITION: a choice made for a test.
- OVERSTATED: the justification does not support the item as worded.

"Supplied" means what the construction's own results already give.

**What an outside theory must keep (SPEC §1)**

| Item | Asks for | Required because | Already supplied | Audit |
|---|---|---|---|---|
| K1 | PS type and LR parity, as an elementary compact connection on a separate bundle | theorems (type, compact part, separate bundle) + CONSISTENCY (unitarity) + READING (vii) + PREMISES (fibre type = gauge algebra; full Diff) | all of its kinematics | none (K1's "elementary" clause is input (vii)) |
| K2 strict | (−1)^{2s}c = +1 on every state at every mass | theorem for the construction's own fermions and menu bosons; READING for every state of an outside theory | carried | not required by any result; kept as the only falsifier (premise audit l.30-32); decides alone for 5–6 of 23 named frameworks |
| K3 | one 16 per family, the menu, the KO-six algebra, the Lorentzian composition | DATA + theorems + kinematic premises | all | none |
| K4 | λ = −½ | PREMISE (closure); only λ < −¼ is operative | automatic for GR in the minimal gauge | none (already demoted by the record) |

**The jobs J1–J9 (SPEC §2; BIG l.4724-4731)**

| Job | Asks for (input it would remove) | Required because | Already supplied | Audit |
|---|---|---|---|---|
| J1 | gauge couplings and content ((vii)) | DATA + one step + the spectral gauge relation + exact parity + READING (vii) | the algebra, g_L = g_R, the single-trace normalisation, Test LR's values | none |
| J2 | breaking by the (10,1,3) or larger, parity above m_R, M_C ≥ m_R | DATA; the carrier by strict K2; the value by one step | available in 4D field theory | none (BIG's wording is right) |
| J3 | D5 a stable minimum, a light up-type doublet at a stable D5 ((i), (ii), (iv)) | DATA (the unbroken group, the top mass) + CONSISTENCY (a vacuum is not a saddle) | "one condition" (a theorem); the direction from gauge loops on the decuplet, given B1–B3; the orbit half from the su(8) exchange, in a band | not overstated. Declared by couplings, (i) costs two signs on the linear arena and one on the cone. At three families, before (iv), the light doublets are degenerate within loop size (§2) |
| J4 | the magnitudes ((v)) | the scales are DATA; that they need explaining is READING (naturalness) | the gauge data fix m_R (one step), Λ and g | the windows 10^15.3–10^17.8 GeV are OVERSTATED under strict K2: they need Test M's (4̄,1,2) carrier (Test Q-Λ, with the (10,1,3), is INCONSISTENT). (v) is misdescribed (§3) |
| J5 | flavour and N_gen ((vi)) | DATA | general Dirac family matrices; (vi) ⇒ (iii) | none; cannot lower the construction's own count |
| J6 | "the type-II term on which leptogenesis relies" | the asymmetry: DATA; leptogenesis: reading N; type II: only under T0 | exact parity brings type II | OVERSTATED (§3.2) |
| J7 | baryon number | DATA + reading N | reading N's exact B | a condition met, not a job |
| J8 | θ̄ | the bound is DATA; under exact parity θ̄ is a function of declared phases | θ_QCD = 0; Hermitian Yukawas | a tuning of declared phases (§3.3) |
| J9 | inflaton, dark matter, Λ | DATA + CONSISTENCY (monopoles force PS breaking before the end of inflation) | none | none |

**Rules and conditions**

- R1–R6:
  - R1 and R2 are theorems in their classes.
  - R3 and R4 are method.
  - R5 is the programme's goal.
  - R6 is a consistency condition, conditional on curvature-squared terms being treated as exact in the ultraviolet.
- BIG's conditions (i)–(iv):
  - (i) is bookkeeping.
  - (ii) restates K2.
  - (iii) is an inference from cases, except that its leg (c) is a theorem.
  - (iv) restates R5.
- N1–N8: as BP §9.2 corrects them; nothing new here.

**The ledger entries**

| Entry | Required because | Audit |
|---|---|---|
| (i) | DATA (the unbroken group is exactly the SM), given the carrier | unchanged. Its hard-constraint form is the arena question, already treated (cone-K2 scoping A; BIG Table `br:tab:arenas`) |
| (ii) | DATA (top mass) + CONSISTENCY | stands, and is now shown at three families at tree level (§2). The record's reason holds for T0 and once (iv) is imposed; before (iv) the tree level leaves a degeneracy within loop size |
| (iii) | one family: CONSISTENCY (no visible axion); three families: implied by (vi) | "(vi) ⇒ (iii)" is shown on the linear arena only. On the cone the bidoublet is quaternionic and the analogue is m_t = m_b, unexamined |
| (iv) | DATA (no light leptoquark), given the (15,2,2) | the anti-correlation needs a common boundary sign. At three families (iv) brings back (ii)'s obstruction (§2) |
| (v) | DATA (m_R under one step, v, M_Pl); tunings only under naturalness | misdescribed (§3.1) |
| (vi) | DATA | none |
| (vii) | READING, with a theorem behind it in the record's setting | none |
| θ̄ | DATA bound; a condition on declared phases | misclassified as SM data (§3.3) |

## 2. Test II-3F: input (ii) at three families with the Peccei–Quinn phase broken

*Refereed: `working/REFEREE_A.txt` (1 MUST, 3 SHOULD, 6 MINOR; all accepted, `DISPOSITIONS.txt` Part 2). The referee
rebuilt every decisive number with independent code. The text below is the refereed version.*

**Why it was asked.**
- RS `prop:doublet` proves (ii)'s wrong sign for one family, where a Peccei–Quinn phase is exact (RS l.1939-1990).
- With three generic families the Yukawas break that phase at order one (DIP S1(i)).
- RS l.2004-2005 nonetheless asserts "The splitting of the doublets remains an input in every case", with no
  three-family computation cited.
- GL-S lists this case as "not run" and calls its light Higgs "never a computed state" (GLS_REPORT l.224, l.246-247).
- Agent A searched the record and found no covering computation (REPORT_A §1).

**What was computed** [C: `working/A/`, rebuilt in `working/REF_A/`]. The tree-level kinetic form and the
Majorana–Dirac box at D5, in two arenas.
- **V, the inner-fluctuation span of the generic finite Dirac operator.**
  - V is the Dirac part of DIP's V2, reproduced to 2×10⁻¹¹ or better and closed under re-fluctuation.
  - V = Herm(4)⊗[ℍY₊′ + iℍY₋′] ⊕ 1₄⊗[ℍY₊ˡ + iℍY₋ˡ], with Y±′ built from (Y_u−Y_ν, Y_d−Y_e) and Y±ˡ from (Y_ν, Y_e).
  - That is 136 real dimensions: two (1,2,2) and one (15,2,2), where one (1,2,2) shares its family matrices with the
    (15,2,2).
- **F, the declared content of BIG's ledger.**
  - One bidoublet and one (15,2,2), with "one per channel and Higgs column" family matrices (BIG l.4318-4320,
    l.4444-4446).
  - F is a 128-dimensional subspace of V.
- Cases: 552 in V (8 neutrino-Yukawa textures × 23 Majorana matrices × 3 density treatments), and six textures in F.
- Controls reproduced first: `prop:doublet`'s c_up − c_dn; P2 A1's {4 ×16, 0 ×48}; DIP S1(i)'s PQ residuals.

**Result under the frozen rule: II-DEGENERATE**, confirmed by the referee. In T0 it reads STANDS on a
flavour-faithful reading.

**In V** (A, confirmed):
- The lowest colour-singlet level is the null space of the box, with gap exactly 0. It has 2 complex doublets for
  generic Y_ν and 3 for Y_ν ∝ Y_u or Y_ν = 0.
- It always contains the quark-only bidoublet diag(1,1,1,0)⊗[…]. Its two doublets are SU(2)_R images of each other:
  - a top doublet (y_tt = 0.624 in the CCM normalisation);
  - a bottom doublet (y_bb = 0.623).
- On that space the D5 vacuum decouples at every order of the tree density, so the degeneracy is exact.
  (iσ₂)_R⊗(iσ₂)_L maps one doublet onto the other.
- All 64 octet directions and the (3,2)_{7/6} leptoquarks are in the same null space. The quartic restricted to the
  colour-singlet doublets is minimised at m_t = m_b, which is P2's one-family k_u = k_d. On the full null space it is
  lower still at colour-breaking directions in the generic textures. So the tree level gives no SM-like vacuum here.

**In F** (the referee's computation; the MUST of REFEREE_A):
- There is no exact degeneracy, and the tree-level order depends on the texture.

| Neutrino Dirac texture | Lowest colour-singlet doublet | Next | Reading |
|---|---|---|---|
| T0 (Y_ν = Y_u) | down-type | top doublet at 1.4×10⁻³ of the box scale | the record's sign, for the record's reason (STANDS) |
| generic Y_ν (size of Y_e) | bottom doublet, at 4.7×10⁻⁹ | top doublet 2.6–5.6×10⁻⁵ above | the record's sign, suppressed by \|Y_ν\|²/\|Y_u\|² |
| Y_ν = rY_u, r < 1 | a unique top-coupled, box-null doublet | bottom doublet 4.6×10⁻⁹ above | the reverse of the record's sign |
| Y_ν = 0 | the SM direction itself | bottom doublet 4.8×10⁻⁹ above | the reverse of the record's sign |

- Every non-T0 splitting is far below one-loop size; the frozen band is 10⁻³. So the frozen label in F is also
  DEGENERATE.
- The right-sign cases survive a (iv) lift of the octets and leptoquarks up to 3×10⁻⁸ (r = 0.3) or 10⁻⁷ (r = 0.01,
  Y_ν = 0) of the box scale.

**With (iv) imposed** (A's EX2, recomputed in both arenas):
- A Pati–Salam-invariant (15,2,2) mass δ lifts the octets and the (3,2)_{7/6} pair to δ.
- It lifts the light top doublet by δ/4, since that doublet is 25 % (15,2,2). The lift saturates near 0.25 of the box
  scale, the box of the colour-universal up-type doublet and the one-family `prop:doublet` value.
- For δ of at least 10⁻⁶ of the box scale, the lightest colour-singlet doublet is a b–τ doublet in every texture and
  both arenas. The crossings lie between 3×10⁻⁸ and about 2×10⁻⁷.

**What it means.**
- (ii) stays an input. Its necessity was asserted at three families (RS l.2004-2005); it is now shown, at tree level.
- The record's stated reason is "the spectral potential makes the up-type doublet heavier by O(m_R²)". It is right for
  T0, and for the colour-universal up-type doublet. For the lightest top-coupled doublet it holds only once (iv) is in
  place.
- Before (iv) the tree level leaves the top doublet, its bottom partner, the octets and the (3,2)_{7/6} leptoquarks
  degenerate within loop size:
  - exactly in V;
  - split by 5×10⁻⁹ to 6×10⁻⁵ of the box scale in F, with a texture-dependent sign.
- (iv) does not merge with (ii). It makes (ii)'s obstruction return: the top doublet sits min(δ/4, about 1/4 of the
  box scale) above a b–τ doublet.
- The one right-sign tree case is a light Higgs with no Dirac neutrino coupling: F with Y_ν = 0, or the box-null
  doublet that Y_ν = rY_u leaves lowest.
  - Its margin is about 5×10⁻⁹ of the box scale.
  - It has no type-I seesaw term and no N-decay leptogenesis through the light Higgs.
  - It survives only (iv) lifts that are tiny against loop size.
- **Prior record.** The one-family version of the octet and leptoquark degeneracy is already in the refereed record:
  P4_referee.md l.66-70 and l.363-368 ("A (15,2,2) versus (1,2,2) PS mass split is required before anything else. Q7
  stays DEAD").
  - What is new is the three-family, PQ-broken statement.
  - It includes the arena dependence of the doublet degeneracy.
- **Not computed:** loops. In the full theory D5 breaks SU(2)_R. Loops of the ν_R-coupled heavy states set the
  splittings that the tree level leaves within loop size (§6, clue 1).

## 3. Misstatements found in the record

### 3.1 Input (v), "two tunings of f₂Λ²"

The record, in BIG Table `led:tab:inputs` (l.4600-4602), `num:rem:tunings` (l.4280-4286), `led:rem:kinds`
(l.4630-4631, l.4652), RS l.2539-2541, SPEC J4 l.357, and K3 l.296-305 with its table row l.373:
- "two tunings of f₂Λ², for m_R/Λ and v/Λ";
- "One coefficient sets both scales";
- "one structural node … tuned twice, as in every spectral model".

What holds:
- [L: CCM hep-th/0610241 eqs. (3.41), (3.46), (3.50), read through an extraction] The R coefficient is
  (96 f₂Λ² − f₀c)/(24π²). The |φ|² coefficient is (−2a f₂Λ² + e f₀)/π².
- With Newton's constant from this coefficient, f₂Λ² = π²M̄²_Pl/8 = 7.3×10³⁶ GeV², so f₂ ≈ 4×10⁶ at the gauge-fit Λ.
- With f₀ = π²/(2g²), the canonical a₂ mass of every scalar is g·M̄_Pl ≈ 1.3×10¹⁸ GeV, independent of Λ [C: REPORT_B
  `working/B/b_arith.py`; rerun identically by the referee].
- CCM cancel the Higgs mass term against the e-term, which needs M_N ~ 10¹⁸ GeV. Here M_N ≤ 1.9×10¹⁴ GeV, so the
  e-term reaches at most 4×10⁻⁸ of it.
- The record's own reading N declares the masses "rather than computed from f_0, f_2, f_4" (DIP l.249-250). It keeps
  only the gauge relation (DIP l.288) and makes the doublet light "by the declared tuning of the Tr(Φ†Φ) mass" (DIP
  l.297). No record fit uses the a₂ mass relation.

Correct statement (REFEREE_BC B1-c):
- (v) is the carrier's and the doublet's mass parameters, fixed by data (m_R under one step; v).
- If Newton's constant is taken from the spectral action, the a₂ term puts every scalar at g·M̄_Pl. Both masses are
  then tunings against it, of about 10⁻⁹ and 4×10⁻³² in mass².
- The spectral action cannot supply them at the construction's scales.
- "One node tuned twice" survives only as a naturalness statement about that common scale. Nothing merges through it.

The structural count is unchanged. What an outside theory must explain (J4) is two hierarchies against g·M̄_Pl, not
against Λ.

### 3.2 J6 holds only under texture T0

Lines that drop the condition:
- BIG l.4730 ("J6, the type-II term on which leptogenesis relies");
- BIG Table `decl:tab:consequences` l.4470 ("only with type II");
- ODB L1 (l.167-169, "a working type-II term").

Against them:
- BIG l.2672 keeps "for the texture and histories tested".
- DIP l.357-361: T0, Dirac neutrino masses equal to the up-quark masses at m_R, is "NOT forced".
- `notes/declared_predictions_2026-09-28/theory.txt` l.404-405: "With F free … thermal N1 leptogenesis is possible
  whenever the declared F has M_N1 ≳ 1e9 GeV … That is a fit".
- T0-I's THEORY-LIMITED in history H1 is not a certified failure (BAU l.606-610). Only H2's failure is certified.

The window is about 10⁹–10¹² GeV for M_1:
- Davidson–Ibarra bounds it below.
- Above, the reheating cap and the W_R decoupling bound it.
- Parity forces a type-II term, so "type I" means its declared coefficients small.

The gauge-loop window's neutrino results (GL-NR, GL-NT, GL-JN) also rest on T0 (GLNR_PROTOCOL l.89, l.118). They are
not shown to be artefacts of it: a free Y_ν there needs an up-column (15,2,2) Yukawa that the GL engine lacks.

Change: J6 should read "the baryon asymmetry (data) through leptogenesis (reading N); type II is needed only under T0".
No input moves.

### 3.3 θ̄ is a condition on declared phases, not Standard Model data

- With exact parity θ_QCD = 0 and the Dirac Yukawas are Hermitian (DIP l.501-504). θ̄ is then a function of the
  phases of declared couplings.
- Reading N's real coefficients would be "an extra input that reading N does not contain" (DIP l.524-525).
- [L: Maiezza–Nemevšek, arXiv:1407.3678] θ̄ is computable from the spontaneous phase.
- "Declared" is an acceptable shorthand. Only "Standard Model data" (BIG l.4629) misclassifies it.
- J8 should ask why the phases are small and stay small under running. The count is unchanged.

### 3.4 The (iv)–orientation anti-correlation needs a common boundary mass²

- The source states the condition (K3 l.311). BIG drops it in its conclusion (l.4619-4620) and in `led:rem:kinds`
  (l.4638-4640).
- In mass-independent running the Casimir shift is proportional to each multiplet's own boundary mass².
- With the Dirac-type multiplets non-tachyonic and the carrier tachyonic, the gauge part orders both pairs correctly
  [C: REPORT_B part (2)]. But the carrier portal moves the bidoublet by +0.44, against a Casimir split of 0.17
  [C: `working/REF_BC/ref_portal.py`].
- So with opposite-sign boundaries, the (15,2,2) and (1,2,2) portals to the carrier decide (iv). No record flow
  contains them.
- The record's only realisation of the opposite-sign pattern is the ghost-ridden Krein square (K3 l.291, l.303).
- No count change.

### 3.5 Smaller items

- **J4.** The windows need the (4̄,1,2) carrier (Test M-Σ l.19-24; BIG l.4299-4302). With the (10,1,3) the case is
  Test Q-Λ, which is INCONSISTENT (λ_s < 0). Under the confining-ℤ₂ (cone) reading they are untested.
- **(iii).** "(vi) ⇒ (iii)" is a linear-arena statement (DIP l.431-441; RS l.1992-2005).
- **Conditions (ii) and (iv) of BIG `sec:supply`** restate K2 and R5. They are not inferences from the routes.
- **The doors table.** Strict K2 decides alone for 5–6 of the 23 named frameworks: N = 1 SUSY, TAF, fixed-order
  asymptotic safety, IKKT's emergent metric, Higgs Parity, and gap 5 with its condition (R) and the cap. It is the
  first screen for 10 of them.

## 4. What the outside frameworks needed, and what they failed on (REPORT_C, as refereed)

REPORT_C §C1 tabulates 54 frameworks and mechanism families. Each row has:
- the job it was asked for;
- what it supplied;
- what it needed beyond that;
- its first failure, and the premise or theorem behind it.

Every verdict was read at source with its DISPOSITIONS file. The referee checked 18 rows.

**The pattern.**
- **UV completions and named frameworks** (23 rows).
  - Strict K2 is the first screen in 10 and decides alone in 5–6.
  - The kinematic layer kills 4: chirality, frame, centraliser, level parity.
  - The rest fail on data or scale, genericity, R1 or blindness, or a structural sign.
  - Where relaxing K2 was costed, the count did not fall: cone-K2 B, +2 to +5; Higgs Parity, 0 to +4.
  - So **K2 kills frameworks, but none of those it kills would have lowered the count.**
- **Mechanisms on the condensate** (29 rows). The first failures are spread:
  - relocation, a declared field or sector, in 9;
  - data or scale in 6;
  - the lock in 3;
  - blindness in 3;
  - a declared sign in 2;
  - depth or the light doublet in 2.
- **Where the direction was supplied** (the su(8) and su(16) exchanges, Q9, Li's declared regime, the gauge loops),
  the next failure is always J3's second half: **a light up-type doublet at a stable D5.** ODB L6 says the same: the
  direction is no longer the bottleneck.
- **Nearest misses.**
  - **The bidoublet tilt.** The right sign by principle, but 1–7 % of b.
  - **Higgs Parity.** The only framework that removes both (ii) and (iv). It breaks strict K2 and nets 0 to +4.
  - **The frontier survey's best candidate.** It needs one unprincipled coefficient.
  - **Q9 / su(16).** One sign does (i)'s ordering and (ii), but it fails on depth.
  - In each, dropping the failed requirement costs declared content.

## 5. The input graph, second edition (REPORT_C §C3, with corrections)

**New since 23 Sep** (K3 §K3 was the first edition):
- **(vi) ⇒ (iii)** on the linear arena (RS l.1992-2005). This reverses K3's "m_b independent".
- **The box has three readings.**
  - The 18 Sep identity says the Majorana-line alignment term is the doublet-splitting term
    (`RESULTS_2026-09-18_alignment_doublet_identity.md`); K3 omitted it.
  - Test II-3F adds that the box is the light doublet's type-I Dirac coupling, weighted by the heavy masses
    (REPORT_A EX5). A box-null light doublet has no type-I seesaw term.
  - So (ii) and J6's type-I branch trade against each other through one term [I].
- **(iv) ⇒ (ii)'s obstruction at three families** [C: REPORT_A EX2, recomputed in both arenas by REFEREE_A].
  - Status: outside the frozen rule.
  - A Pati–Salam-invariant (15,2,2) lift of at least 10⁻⁶ of the box scale makes a b–τ doublet the lightest. The top
    doublet sits δ/4 above it.
  - This is a dependence, not a merge: (ii) stays a separate input.
- **(ii) and (i) share a cause: the democracy of the fermion-induced quartic** [I].
  - On the colour-singlet doublets of the box-null space, the tree quartic is minimised at m_t = m_b. The Majorana
    lock picks the spread vacuum. Both are R2, Pauli democracy.
  - On the full null space the quartic goes further, to colour-breaking directions.
  - One Li-type sign on the whole finite functional (P2's Q9) addresses both. It is a declared sign, and it fails on
    depth (su16 NOTE l.358-364). This is a shared cause, not a merge.
- **θ̄ and the (15,2,2) admixture.**
  - θ̄ depends on F, the Yukawas and the carrier-mediated operators O₁ and O₂ (BIG l.4507-4516; TB scoping).
  - These operators couple Φ only to the (15,2,2)'s colour-singlet doublets. They do not split its coloured states
    (REFEREE_BC C-S3).
- **(i) moves with the arena and relocates into B1–B3, λ_N and Λ_b on the gauge-loop line.** The count is conserved
  across five arenas (cone-K2 SYNTHESIS l.37-40).
- **Replaced: "m_R, v and M_Pl share f₂Λ²" (K3 l.304, l.373).** f₂Λ² sets a common natural scale g·M̄_Pl, and nothing
  merges through it (§3.1).

**Pairs never examined for a common origin** (REPORT_C §C3.2; a negative search, so a miss is possible):
- orientation–N_gen, orientation–θ̄;
- (iii)–(v);
- (iv)–N_gen, (iv)–exact parity;
- (v)–θ̄;
- θ̄–one step.

The pairs (ii)–(iv) and (ii)–N_gen are now examined, by Test II-3F. Test BNL (14 Nov) examines (ii)–(iv) at one
loop. The two act along independent directions there, T3R and the (15,2,2) fraction, so they have no common origin
at that order. The pair (iv)–θ̄ is examined only as a
dependence.

**Reading [I].**
- The edges cluster in one block: (i), (ii), (iii), the doublet tuning, and D5's stability.
- Every merge proposed inside the block costs declared content or fails depth.
- The one merge that holds, (vi) ⇒ (iii), comes from outside the block.
- (iv) has no supplier of its own. θ̄ is the most connected node never examined as a common origin with a
  construction input.

## 6. Clues, ranked (all low prior; none run here)

1. **The one-loop spectrum of the box-null sector at D5.** CLOSED for F at one loop on 14 Nov by Test BNL (last item
   below); the clue was new from Test II-3F (REPORT_A §7, EX6; REFEREE_A §2-3).
   - Before (iv), the tree level leaves the light top doublet, its bottom partner, the colour octets and the
     (3,2)_{7/6} leptoquarks degenerate within one-loop size, in both arenas (§2). So the signs of (ii) and of this part
     of (iv) are set at one loop.
   - The D5 sector breaks SU(2)_R: W_R, Z′ and the box-coupled scalars. Its loops are computable from declared data
     (the gauge couplings, (vi), F).
   - It would remove an input only if all of these hold:
     - (a) the loops put the top doublet lowest;
     - (b) they lift the octets and the (3,2)_{7/6} pair above it, without a scheme-dependent sign of the kind that
       makes (iv) a reading at one loop (BIG l.4596-4598);
     - (c) the charged-lepton masses come from somewhere, since the null space has no lepton couplings in the generic
       case of V.
   - Against: P2's one-family loop table keeps the record's sign (P2 l.243-270), with the box present on the up
     doublet. The right-sign tree case in F (no Dirac neutrino coupling for the light Higgs) gives up the type-I
     seesaw and N-decay leptogenesis.
   - Prior that the count falls: about 2–3 % [I]. Cost: a one-loop computation on the three-family arena, in the
     declared content F.
   - **14 Nov: Test BNL** (`../box_null_loops_2026-11-14/NOTE.md` and `DISPOSITIONS.txt`, refereed, no MUST).
     - Verdict: BNL-UNCONTROLLED by the frozen letter, BNL-WRONG in substance. The count does not change.
     - In F the top doublet is never the lightest colour-singlet doublet at one loop: 18/18 cases, seven schemes,
       t_R = −2, −4 and −6.
     - The gauge loops and a PS-invariant (15,2,2) mass are affine in the (15,2,2) fraction, which is 1, ¼ (top) and 0
       on the box-null doublets. The scalar loop has no T3R-odd part there.
     - (a) fails, so (b) and (c) are not reached.
2. **(iv) as a bound rather than a free sign** (REFEREE_BC C-S3, the referee's sharpening of REPORT_C's clue 2).
   PARTIAL.
   - With the Φ–Σ₁₅ mixing generic in reading N (DIP l.514-518), the Σ₁₅ diagonal mass is at least about |ε|²/m².
   - So (iv) may reduce to a bound on the (15,2,2)'s internal splitting.
   - Against it: GL-S's running puts a (3,2)_{1/6}-type pair below the light doublet at all 90 frozen points
     (GLS_REPORT l.22-26). At best (iv) becomes a condition on declared couplings.
   - Prior about 3–5 %. Cost: paper algebra.
   - **14 Nov: BOUND-ONLY** (Test BNL, REPORT_B §4; the referee agrees).
     - No tachyon plus the Φ–Σ₁₅ mixing give S_kk ≥ |ε_k|²/A_kk.
     - A coloured state lies above the light doublet only if Δ_c > −S_kk. That is a condition on free Σ–Σ–carrier
       quartics.
     - GL-S's running and BNL's loops both violate it for the (3,2)_{1/6}.
3. **Type-I leptogenesis with a free neutrino Yukawa.** OPEN in the record.
   - It would remove J6 from an outside theory's list, not an input. At the gauge-loop window it needs an up-column
     (15,2,2) Yukawa, so a GL-engine run.
   - Test II-3F adds a tension: the light doublet that escapes (ii)'s box has no Dirac neutrino coupling at all.
4. **The radiative Q9 compression (the su(16) Gildener–Weinberg race).** PARTIAL.
   - Run 1 is INCOMPLETE, with no NOTE or referee. The tree-level version fails on depth.
   - Even a pass is a declared sign: on the linear arena the count does not move.
   - Prior about 3 %.
5. **The gauge-loop line's PQ-breaking quartics, generated by three-family Yukawas in the running.** OPEN.
   - GL-S left the PQ-broken Yukawas unrun (GLS_REPORT l.224).
   - It would lower the gauge-loop line's own added couplings, not the table.

Checked and closed (REPORT_C §C4 items 6–18, confirmed by the referee):
- θ̄ as a count route;
- a Pati–Salam axion;
- Higgs Parity;
- TAF in the product form;
- the window from above;
- the g_s cap;
- the (1,1,3) exchange on the cone;
- the N_gen routes;
- the arena as a way to drop the orientation;
- aligning fields;
- three-coupling unification in place of one step;
- entanglement principles for the bit.

Item 17, the three-family weak-sense lock as a route to (i), is closed for (i) only by inference. The record keeps the
general three-family form open (BIG l.4846-4848).

## 7. Record lines (proposed 13 Nov; applied 14 Nov at the author's instruction)

1. **(v):**
   - Reword BIG Table `led:tab:inputs` (l.4600-4602), `num:rem:tunings` (l.4280-4286), `led:rem:kinds`
     (l.4630-4631, l.4652), RS l.2539-2541, SPEC J4 (l.348-358) and K3's f₂Λ² edge (l.296-305, row l.373), as in
     §3.1.
   - SPEC J4 also loses the windows, or marks them as needing the (4̄,1,2) carrier.
2. **(ii):**
   - After RS l.2004 and at BIG's (ii) paragraph (l.4562-4571), add the referee's sentence, which is true in both
     arenas (REFEREE_A M1 (3)):

     > At three families, at tree level and before (iv), the lightest top-coupled and bottom-coupled colour-singlet
     > doublets are degenerate within one-loop size. They are exactly degenerate in the inner-fluctuation span. In the
     > declared one-bidoublet-plus-(15,2,2) content they are split by 5×10⁻⁹ to 6×10⁻⁵ of the box scale, with a
     > texture-dependent sign. The colour octets and the (3,2)_{7/6} leptoquarks are degenerate with them. With a
     > Pati–Salam-invariant (15,2,2) lift of 10⁻⁶ of the box scale or more, the lightest colour-singlet doublet is a
     > b–τ doublet in every texture tested, and the top doublet lies δ/4 (at most about 1/4 of the box scale) above
     > it. The splitting remains an input.

   - The first sentence of REPORT_A EX4 must not be used: it holds in the inner-fluctuation span only.
   - BIG's (iv) row could also name the octets (big.tex l.4596-4598).
   - P2's Q7 is "dead without I2 + I3". At three families I3 is supplied by (vi), but Q7 stays dead, as the refereed
     record already says (P4_referee.md l.363-368). Its top doublet escapes the box but is degenerate with its bottom
     partner and the octets, and (iv) restores the obstruction.
3. **(iv):** add K3's condition "with a common boundary mass²" at BIG l.4619-4620 and l.4638-4640.
4. **J6:** "type II needed only under texture T0" at BIG l.4730, l.4470 and ODB l.167-169, l.291-292.
5. **θ̄:** "a condition on declared phases" in place of "Standard Model data" at BIG l.4629. J8 should ask why the
   phases are small.
6. **(iii):** "on the linear arena" at BIG Table (iii) and `led:rem:kinds`.
7. **The C1 table:** if the author wants the outside-framework map in the record, REPORT_C §C1–C2 with REFEREE_BC's
   corrections.

**Applied, 14 Nov** (author: "make the fixes"). Nothing is committed.
- **BIG** (`big_paper/big.tex`; copy before in `big_paper/working/big_before_audit_fixes.tex`; log in
  `big_paper/README.md`): items 1–6.
  - The same (v) correction in §1's summary table and in the K row of the introduction's table.
  - The T0 qualifier also in the introduction's I4 row, in node I4 (§`br:sub:thermalverdict`) and in §`br:sub:seesaw`,
    which gains one sentence on type-I thermal leptogenesis with free textures (a fit, untested). J8 asks why the
    declared phases are small. The (iv) row names the colour-octet doublets.
  - The referee's (ii) sentence is used with the T0 exception made explicit. In F, T0 is the record's reason at
    1.4×10⁻³ of the box scale, not within loop size (REFEREE_A M1 (b), (e)), so the sentence of item 2 is not true of T0
    as quoted.
  - Table `led:tab:inputs` became `[tp]`: the longer table had been pushed to the last page. 115 pp, clean build.
- **SHORT** (`short_paper_2026-11/short.tex`): the same (v), (ii), (iv), θ̄ and (iii) wording; SOURCES.txt updated.
  16 pp, clean.
- **RS**, both copies (`restatement.tex`, `submission_draft_2026-10-22/restatement.tex`): items 1 and 2, the (iv)
  octets, and a bibitem `ReqAudit`. 44 pp each, clean. Logged in its README, CHANGES.md §10 and PAPERS.md.
- **SPEC**: J4's line reworded, with a dated note that also marks the windows as needing the (4̄,1,2) carrier; dated
  notes at J6 and J8. **K3**: the f₂Λ² bullet withdrawn by a dated note; its table row marked. **ODB**: L1 and
  question 6 carry the T0 qualifier.
- Not applied: item 7 (optional, not asked for). The crux (`crux_paper/crux.tex`), frozen at d1bffc9, keeps the old
  (v) wording. The applied text was not refereed again.

## 8. How this was done

- Agents and work:
  - Three agents worked in parallel from the frozen brief.
  - Agent A ran the one new computation: tree level, the record's linear arena, its own engine for the controls.
  - Agents B and C read the record against-first, with every cited verdict checked against its DISPOSITIONS file.
- Referees:
  - One referee checked B and C (`working/REFEREE_BC.txt`). It reran B's arithmetic, computed the portal shift, and
    read CCM at source.
  - A second referee re-derived A's decisive numbers with independent code (`working/REFEREE_A.txt`,
    `working/REF_A/`). It also computed the declared-content arena F, which A had not.
- Priors frozen for Test II-3F: II-STANDS 45 %, II-DEGENERATE 40 %, II-ABSORBED 15 %. The outcome is II-DEGENERATE in
  both arenas; T0 reads STANDS on a flavour-faithful reading.
- Tokens: about 2.7 M in the agents: A 0.75 M, B 0.43 M, C 0.52 M, referee BC 0.52 M, referee A 0.45 M.
