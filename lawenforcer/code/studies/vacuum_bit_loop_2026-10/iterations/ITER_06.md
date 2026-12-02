# Iteration 6 (18 October 2026)

*Exploratory, not pre-registered.*
- *The author's brief: "fresh cards aimed at the vacuum bit, using iteration 5's lessons (the exact window theorem, the
  indispensable (1,1,3), the H8 K-type towers not yet examined)".*
- *Record check: `working/I_record_check_iter06.txt`.*
- *An independent referee checked every verdict and recomputed the algebra (`working/referee_iter06.txt`, with scripts in
  `working/referee_iter06_checks/`). It found 2 MUST-FIX, 5 SHOULD-FIX and 7 MINOR items, all accepted (§7).*
- *Tags: [R] record, [C] computed here, [C, ref] computed by the referee, [A] short algebra, [I] inference.*
- *Paths are relative to the loop folder.*

## 0. Result

- **No survivor.** Six fresh cards: three CLOSED-BY-RECORD and three CLOSED-NEW.
- **I6-01, the H8 unitary towers: CLOSED-BY-RECORD.**
  - The K-types' masses are free (H8 Prop. 1), so every exchange coefficient μ²/(4m²) is free.
  - New [A]: for finite-dimensional H there is no G-invariant vertex linear in the tower (Schur).
- **I6-02, the gauge tilt at the degenerate U(8) point: CLOSED-BY-RECORD, on the record's evidence.**
  - It is P2's Q3, which the record lists as open with a decider, so C0 passes.
  - Its sign is regulator-dependent (RA sec7; P4 R2-Q3), a non-starter at C2′.
  - The tilt at the window's own U(8) point is uncomputed (S7-a).
- **I6-03, W_B-twisted bulk currents: CLOSED-BY-RECORD.**
  - R1 content cannot select W_B (DN; NGE), and inside W_B the record's projection already does the colour half.
  - New [I]: ℤ₃ character conservation keeps the twisted components out of the zero-mode quartic.
- **I6-04, the full even Clifford algebra: CLOSED-NEW.**
  - It drops the reconstruction premise that only compact bivectors are gauged (K1).
  - Its unitary group is a U(16), order zero fails, and the derived PS kinematics would be lost.
- **I6-05, a loop-induced (15,1,3): CLOSED-NEW.** The box is the running of the c₁c₃ term (F ≈ 5 ln(m/m_R)), not a
  (15,1,3), and no magnitude opens a γ = 0 window [C, ref; A].
- **I6-06, the widest-window principle: CLOSED-NEW.** Applied to both vacua it picks E: the widest windows (1/7) are
  attained only by E.
- **Where the line stands** [I].
  - No examined tie, principle or loop fixes η_eff. Its sign is the record's free "sign of the first-order shape
    function" near U(8) (PP l.186).
  - The open seeds are model-building, and a strategy review is suggested (§6).

## 1. The cards

Six fresh cards. Each takes one of iteration 5's lessons and asks whether something in the bundle, or a principle,
fixes the sign of η_eff or the couplings of the window theorem (ITER_05 §4: D5 wins iff 2c₁ + c₃ > 3c₁₃,
c₃ + 3c₁₃ > 4b and c₁ + c₁₃ > 2b; bounded iff 3c₁ + c₃ + 3c₁₃ + 8d < 8(b + γ)).

| ID | output | mechanism (at most three sentences) | door | lever | why it is not in CLOSED or the LEDGER |
|---|---|---|---|---|---|
| I6-01 | η_eff sign | Take the heavy fields to be K-types of one unitary irreducible representation of SO₀(6,4), as in door H8's towers. Inside one irrep the K-types' data are fixed by G, so their couplings to HH† might be tied. Compute η_eff from the tower. | H13 | the fibre group's unitary representations | ITER_05 named the H8 towers as unexamined; I2-04 used finite SO(6,4) Clebsches, not unitary towers |
| I6-02 | η_eff sign | At the U(8) point of the su(8)-current window, D5 and every rank-one point are exactly degenerate at tree level. Any U(8)-breaking correction then decides, however small, so the record's "12× short" objection to the gauge-loop split no longer applies. Ask for the sign of the one-loop gauge tilt there. | H13 (and H17) | none (gauge loops) | the record judged the gauge split against the spectral single trace, not at a degenerate point (overturned by the record check: P2 l.189-190, l.343-345) |
| I6-03 | η_eff sign | Put one bulk su(8)-current multiplet on L(3,1) with a uniform cubic coupling. Its KK masses then depend on the holonomy sector, which twists some components and leaves others untwisted. In W_B only the leptoquark components of the 15-valued fields are twisted, so the sector might fix η_eff > 0. | H22† | W_B, the spin-PS gluing | ITER_05 treated the couplings as constants; the sector dependence of exchange couplings is new |
| I6-04 | the three couplings | Replace the finite algebra Cl⁰(V₊) ⊕ Cl⁰(V₋) by the full even Clifford algebra Cl⁰(V), whose cross terms Λ²V₊ ⊗ Λ²V₋ contain the (15,1,3). Its inner fluctuations would supply all three su(8) fields, with ratios fixed by the spectral action. Integrate the heavy ones out at tree level. | H13 (spectral) | KO-6, the fibre's Clifford module | RA sec3_triple calls the direct sum "a framework input"; enlarging it is not in the record |
| I6-05 | c₁₃ | Generate the (15,1,3) channel at one loop from the two fibre-algebra currents alone, which are the bundle's natural fields. The induced coupling is then tied to c₁ and c₃. | H13 | none | ITER_05 asked for a tree-level (15,1,3) only |
| I6-06 | η_eff sign | A robustness principle: the couplings sit where the γ = 0 window is widest. By ITER_05's width formula this picks a definite point in coupling space. | none (principle) | none | the width formula is new (ITER_05 §4) |

## 2. Record check

*From `working/I_record_check_iter06.txt` (about 45 record files read). Each card's record entry is in §3.*
- I6-01, I6-02 and I6-03 are closed on the record's evidence. Respectively: H8's free K-type masses, P2's Q3 with
  P4 R2-Q3, and DN's R1 with W_B's projection.
- I6-04, I6-05 and I6-06 are not in the record. Short algebra or an estimate closes each.

## 3. Screening

### I6-01: the H8 unitary towers as the tie

- **Record** [R, I_record_check §I6-01; referee S1]. The record closes it through the masses.
  - "No symmetry of the setting fixes the mass of μ0" (H8 Prop. 1, l.441-442). Every exchange coefficient is
    c = μ²/(4m²) per K-type, so c₁ : c₃ : c₁₃ are free, whatever fixes the vertices.
  - H8 l.545 declares the couplings only in the fermion-tower construction. H8 l.143-145 leaves open "any G-invariant
    interactions one imposes", which is the card's question.
  - The record item nearest the card is X45 (MIS l.219), the card I2-04.
  - The (1,1,3) is absent from both principal series H8 computed (H8 principal output l.15). But a tower with a (1,1,3)
    lowest K-type exists, the theta lift of Sp(4,R)'s trivial representation (H8 l.350-351). The closure does not
    rest on the absence.
- **The Schur step** [A, confirmed by the referee]. It covers H in a finite-dimensional representation F of
  G = SO₀(6,4), with π an infinite-dimensional irreducible unitary representation.
  - A G-map F → π would have a finite-dimensional invariant image, so (π ⊗ F)^G = Hom_G(F*, π) = 0.
  - So there is no G-invariant vertex linear in the tower.
  - Its scope is limited. If H were itself a rung of a tower, or the tower condensed, G-fixed vertices could exist.
    The masses would still be free.
- **Verdict: CLOSED-BY-RECORD** (H8 Prop. 1; X45). The couplings stay free (C3).

### I6-04: the full even Clifford algebra as the finite algebra

- **Record** [R, I_record_check §I6-04]. Not examined. The direct sum is called an input (RA sec3_triple l.16-18; FST
  l.62).
  - The deciding facts nearby: the fluctuation menu Sym²(16) = 10 + 126 has no su(8) piece (TJ l.700-702; MR l.52).
    For three families MR l.54-56 adds a 120, which has none either.
  - The record also has its tree-exchange rule for heavy fields (P4 l.223-224; X12).
  - Its grand-algebra neighbours: P1N l.183-184 (Devastato–Lizzi–Martinetti), VTA l.17, ASA A6.
- **C1: FAIL (it drops thm:reconstruction's premise D4, i.e. K1)** [A; C, ref]. RS thm:reconstruction (l.997-1011)
  assumes "the real unital star envelope of the compact bivectors". Cl⁰(V) is generated by all 45 bivectors, the 24
  non-compact (6,2,2) included.
  - As a real algebra Cl⁰(V) = M₁₆(C). Its unitary group is one U(16), acting as u on the 16 and as ū on the 16′.
  - Its inner fluctuations would therefore be u(16) gauge fields: the su(8) pieces would arrive as gauge fields of that
    group, not as heavy scalars.
  - Order zero fails too, for every unital action of M₁₆(C) on the 32 with the KO-6 real structure: the left and right
    actions are both full matrix algebras on the 16 and cannot commute.
  - The derived Pati–Salam kinematics, which come from the direct sum M₄(C) ⊕ H_L ⊕ H_R, would be lost.
  - The spectral potential of the enlarged triple is still a fermion trace, so thm:lock applies to its quartic.
  - Two further points from the record check [I]:
    - inner fluctuations are odd operators, so they cannot carry the even su(8) pieces as scalars;
    - Cl⁰(V) contains the U(8) acting on C⁴ ⊗ C²_R. Gauging it makes every rank-one H gauge-equivalent, D5 and E
      included, so the bit would lose its meaning (and K1 would break).
- **Verdict: CLOSED-NEW.** It trades the kinematics the programme derives for a group the bundle does not have.

### I6-05: a loop-induced (15,1,3)

- **Record** [R, I_record_check §I6-05]. Not in the record as a loop-induced c₁₃.
  - TJ's κ_ATX tr(X†AXT) is a free, declared portal (TJ l.208-211; MMR l.153, l.181). Its (15,1,3) reading is the
    record check's [I].
  - For O(1) portals the record warns that loop contributions "are comparable to the lock itself" (MMR l.181, item 4).
- **C2″: FAIL (insufficient at any size)** [C, ref; A]. With only the two currents at tree level, the box with one heavy
  (15,1,1) and one heavy (1,1,3) line is, below the heavy mass m, the EFT running of the c₁c₃ cross term:
  δV₄ = −(L/16π²) c₁c₃ Tr[h₁₅h₃], with L = ln(m/m_R).
  - Its coefficient is not O(1). On the binding gap it acts like a (15,1,3) coupling of 5 per e-fold, so F ≈ 5L in the
    draft's notation (referee M2).
  - Its structure is not the (15,1,3) channel. It is not even a function of HH† alone, so the window theorem does not
    apply to it. It lowers Q(D5) faster than it raises the gaps to the S-invertible decuplet and to T.
  - **No magnitude opens a γ = 0 window.** For the box alone this is analytic: the two gaps and boundedness need
    c₁ < 0.8 + (2/15)c₃ and c₁ > 10/9 + (4/9)c₃ at once, which is impossible for c₃ ≥ 0.
  - With the whole leading-log one loop, a scan of 3.1 × 10⁶ points finds no window (best margin −0.059). As a
    control, the tree F2 window reappears at zero loop for r = 0.7–0.95.
  - Also C11, since the needed couplings would be large.
- **Verdict: CLOSED-NEW.** A loop-induced term fails in structure, not only in size.

### I6-06: the widest-window principle

- **Record** [R, I_record_check §I6-06]. Not in the record as a principle. "Widest window" appears only as Test M-J's
  declared reporting cell (TMJ l.820-821). The record's robustness-type principles fare no better:
  - technical naturalness is "equivalent" (RS l.2266);
  - stability over sectors selects against D5 (DN l.394-396).
- **C2″: FAIL ("selects against")** [A; C, ref, referee M1]. C2″ applies the principle to D5 and to its competitors.
  - **On the D5 side.** Write A = 2(c₃ + 3c₁₃), B = 4(c₁ + c₁₃) and D = 3c₁ + c₃ + 3c₁₃. The window in an overall
    scale has width + 1 = (1 + γ/b) min(A, B)/(D + 8d).
    - Under condition (i), η_eff ≥ 0, the factor min(A, B)/(D + 8d) is at most 8/7, since (5A + 9B)/14 = (8/7)D −
      (6/7)η_eff.
    - Equality holds only at the degenerate U(8) point, so 1/7 at γ = 0 is a supremum there and is never attained.
  - **On the E side.** The E windows reach the same width and attain it: c₁ = c₁₃, d = 0, 0 ≤ c₃ < c₁ gives
    (b, 8b/7), width exactly 1/7.
    - This holds for every γ, through the factor (1 + γ/b), and no E window is wider (2 × 10⁵ random couplings).
    - These E windows need no (1,1,3).
  - **A neutral max–min margin over the same competitor list also prefers E**: 0.0455 against 0.0400 for D5.
  - Restricted to D5's own windows, the principle presupposes D5 (C4, circular).
- **Verdict: CLOSED-NEW.** Applied to both vacua, robustness picks E, not D5.

### I6-02: the one-loop gauge tilt at the degenerate U(8) point

- **Record: the question is already there** [R, I_record_check §I6-02]. It is P2's Q3: "Either way the effect is a
  1-2% loop effect, relevant only once the Li sign is supplied (it then orients the vacuum among the 6 PGBs)"
  (P2 l.189-190, l.334).
  - So the record already treats the degenerate case, where any magnitude decides. "12× short" is not its only
    objection.
  - P4 referees it (R2-Q3): "DEAD on the linear arena under any cutoff reading" (l.303). The orientation "is still
    undecided" in a mass-independent scheme (l.277-278), where "the legs oppose the vector box" (l.299-302).
  - RA sec7 l.772-774 calls the sign "regulator-dependent". P2 l.42: "The sign is an irreducible input".
  - P2 l.343-345 states the card itself: "On the linear arena, Li selects the whole rank-one U(8) orbit. The
    orientation among its 6 PGBs is then set by gauge loops".
- **C0: passes** (referee S4). The record lists the question as open with a stated decider. P2's Q3 is "open, only after
  I1 is supplied" (P2 l.334; P4 l.186), and register O17 lists the criticality test as not run (PP l.414). The window
  supplies I1, the Li sign.
- **C2′: FAIL** (a non-starter of SCREENS' list, "scheme-dependent split"), on the record's evidence.
  - The sign is "regulator-dependent" (RA sec7 l.772-774; P2 l.181-185).
  - Under a cutoff the gauge term (Peskin–Preskill) prefers the entangled orientation, independently of the quartic
    (P4 l.300, l.303).
  - In a mass-independent scheme the record's numbers are marginal: vector box for, legs against. Those leg numbers
    were computed at the spectral quartic, not at the window's U(8) point.
- **What the record lacks** [I, record check 2.4]. Both would be computations in a declared model (MODEL-BUILDING),
  and their sign would carry the same regulator question [I]. They are:
  - the gauge-leg term at the window's own U(8) point, where the tree single trace has the Li sign rather than the
    spectral one;
  - the heavy multiplet's own PS-gauge loops, which split c₁, c₃ and c₁₃ (their Casimirs differ) and move η_eff off
    zero by themselves.
- **A record-internal tension**, for a later record turn [I, record check]. DIPT l.165 estimates that gauge loops lift
  the U(8) pseudo-Goldstone, while P2 l.176-177 finds the same six directions tachyonic with a cutoff.
- **Verdict: CLOSED-BY-RECORD, on the record's evidence** (first FAIL C2′; P2 Q3; P4 R2-Q3; RA sec7 l.772-774). The
  uncomputed parts are seed S7-a.

### I6-03: holonomy-twisted bulk currents

- **Record** [R, I_record_check §I6-03].
  - **Selection.** The multiplet has SU(4) content 1 + 15 and trivial SU(2) holonomies, so it obeys R1:
    t(W_B) = ¾ t(D) and F(W_B) = ¼F(A) + ¾F(D) (DN l.443-449).
    - NGE l.80-82 ("at most tie") assumes the spectral tree form. A heavy multiplet's tree exchange lies outside that
      form, so the selection step rests on other lines (referee S3).
    - For any gauge-invariant tree potential, A-I-I's minimum is at least as deep (NGE l.70-71, standard
      orientation).
    - In the flipped orientation B-ω-I lies below B-I-I "for every ... tree potential" (NGE l.61-62). The multiplet is
      SU(2)_L-trivial, so this extends to it.
    - The multiplet's own one loop is R1 content with the bosonic sign: twisting raises a boson tower's energy
      (NGE l.88-90). So it puts B-I-I above A-I-I.
    - So the multiplet cannot select W_B energetically.
  - **Inside W_B.** The colour half is already projected: "S keeps only the leptonic triplet (3 components); no
    leptoquark, sextet or quark-lepton Majorana component survives" (TOP l.165-166; TS l.729-731).
    - TS l.729-733 is TS's FULL reading, which TS l.736 excludes before the run; TOP l.165-166 and l.180 state the
      projection itself.
    - The sector is "a declared alternative" (RS l.2240-2242, l.2269), and "the input count does not fall"
      (TS l.733).
- **Why the twist does not tilt η_eff** [I, record check 3.5]. A cubic vertex between the exchanged field and two zero
  modes conserves the ℤ₃ character.
  - So only untwisted components of the multiplet reach the zero-mode quartic: the 8 + 1 of each 15, and all of the
    (1,1,3).
  - The twisted leptoquark components and their extra 3/R² never enter it. The draft card's hope, that the sector
    weakens exactly the couplings D5 does not use, has nothing to act on.
  - Of the untwisted components, only colour singlets couple to the leptonic zero modes: the B−L component of each 15,
    and the (1,1,3) [A, referee m5]. The 8 of each 15 does not.
  - On the linear arena the surviving zero modes are the leptonic triplet, with G = P₄ ⊗ g. Then
    |G_(1,3)|² = (p_B − 1/2)/4 and |G_(15,3)|² = (3/4)(p_B − 1/2). So the orientation is set by c₃ + 3c₁₃, the window
    theorem's condition (ii), not by c₃ alone.
- **Verdict: CLOSED-BY-RECORD** (DN R1 with NGE l.61-62, l.70-71 and l.88-90 for selection; TOP l.165-166, l.180 and RS
  rem:principles for the sector).

## 4. The cards, with verdicts

| ID | idea | door / lever | first FAIL | also fails | verdict |
|---|---|---|---|---|---|
| I6-01 | the heavy fields as K-types of one unitary irrep of SO₀(6,4) (H8 towers) tie the couplings | H13 / the fibre group's unitary representations | C0 (H8 Prop. 1, l.441-442: the K-type masses are free, so c = μ²/(4m²) is free; X45) | C2″ [A: no G-invariant vertex linear in the tower, for finite-dimensional H]; C3 | CLOSED-BY-RECORD |
| I6-02 | at the degenerate U(8) point the one-loop gauge tilt decides η_eff | H13 (and H17) / gauge loops | C2′ (scheme-dependent split: RA sec7 l.772-774, P2 l.181-185; C0 passes, the record lists it open with decider I1) | C5 | CLOSED-BY-RECORD (on the record's evidence) |
| I6-03 | a W_B-twisted bulk su(8)-current multiplet fixes η_eff | H22† / W_B | C0 (R1 content cannot select W_B: DN R1, NGE l.61-62, l.70-71, l.88-90; the sector is a declared alternative, RS) | C3 [I: ℤ₃ character conservation keeps the twisted components out of the zero-mode quartic] | CLOSED-BY-RECORD |
| I6-04 | the full even Clifford algebra Cl⁰(V) as the finite algebra supplies the su(8) fields | H13 (spectral) / KO-6, the Clifford module | C1 (drops thm:reconstruction's premise D4, i.e. K1: it gauges the non-compact bivectors) | order zero fails for every unital action [A]; C2″ (gauged U(8) makes D5 and E gauge-equivalent); thm:lock | CLOSED-NEW |
| I6-05 | a one-loop (15,1,3) induced by the two currents | H13 / none | C2″ (insufficient at any size: the box is the EFT running of the c₁c₃ term, not the (15,1,3) channel; no γ = 0 window) | C11 | CLOSED-NEW |
| I6-06 | the couplings sit where the γ = 0 window is widest | none / none | C2″ (selects against: the widest windows, width 1/7, are attained only by E) | C4 if restricted to D5's windows (circular) | CLOSED-NEW |

## 5. Lessons

1. **Every tie examined fails, in one of three ways.**
   - The group cannot act: no G-invariant coupling links an infinite-dimensional unitary tower to a finite-dimensional
     bilinear (Schur), and enlarging the finite algebra replaces PS by a group containing U(16).
   - A loop-induced term fails in structure, not only in size: the box is the running of the c₁c₃ term, not a
     (15,1,3), and no magnitude opens a γ = 0 window.
   - Robustness, applied to both vacua as C2″ requires, picks E: the widest windows (1/7) are attained only there.
2. **The degenerate U(8) point hands the bit to U(8)-breaking corrections, which the record has partly judged.**
   - Under a cutoff the gauge tilt has the wrong sign, independently of the quartic (P4 R2-Q3).
   - In a mass-independent scheme it is marginal at the spectral quartic, and uncomputed at the window's U(8) point
     (S7-a).
   - The free sign near U(8) is the record's "sign of the first-order shape function" (PP l.186). P2 l.42's
     "irreducible input" is its mass-term version [I].
3. **A sector cannot tilt couplings that the zero modes never see.** ℤ₃ character conservation keeps every twisted
   component out of the zero-mode quartic. W_B's effect is the projection the record already has, and the sector
   stays a declared alternative.
4. **Hygiene.**
   - The record check overturned two draft premises: I6-03's hope that the twist would weaken the couplings D5 does not
     use, and I6-02's novelty claim.
   - The referee caught a principle applied to D5 only (I6-06; C2″ needs every competitor). It also caught an "O(1)"
     loop factor that is really 5 ln(m/m_R) (I6-05).

## 6. Seeds for iteration 7

| seed | question | cost | kill condition |
|---|---|---|---|
| S7-a | The heavy su(8) multiplet's own one-loop PS-gauge splitting of c₁, c₃ and c₁₃ at the U(8) point (I6-02, the part the record lacks) | a day | its sign is regulator-dependent, as P2's is (expected), or the split is below the tree tuning |
| O14 | CSDR over N or N3 (ITER_05 §8) | days | unchanged |

- **S7-a is model-building** whatever its outcome: the multiplet is declared. Run it only if the author wants that
  model built.
- **Where the su(8)-current line stands** after iterations 4–6 [I]:
  - O13 gives a declared window;
  - iteration 5 found no bundle source for its couplings;
  - iteration 6 found no examined tie, principle or loop that fixes η_eff.

  What remains (S7-a, O14) is model-building. The free sign is the record's "sign of the first-order shape function"
  near U(8) (PP l.186).
- **For a later record turn** (not propagated here): DIPT l.165 against P2 l.176-177, on whether gauge loops lift the
  U(8) pseudo-Goldstones.
- **A suggestion** [I]. Six iterations have found no survivor, and every open seed is model-building. A strategy review
  of the loop may serve the author better than a seventh iteration of cards.

## 7. Referee and dispositions

Referee: `working/referee_iter06.txt` (18 Oct). Scripts and logs are in `working/referee_iter06_checks/`.
- It found 2 MUST-FIX, 5 SHOULD-FIX and 7 MINOR items. All were accepted.
- All six verdicts stand. Two reasons changed: I6-06 "selects against", and I6-05 fails in structure.

| item | disposition |
|---|---|
| M1, I6-06 applied to both vacua | Accepted. C2″ "selects against": the widest windows (1/7) are attained only by E; on the D5 side 1/7 is a supremum at the U(8) point; the cap is stated under (i); circular if restricted to D5 (C4). §0, §3, §4 and lesson 1 rewritten. |
| M2, I6-05's loop factor | Accepted. The box is the EFT running of the c₁c₃ term, F ≈ 5 ln(m/m_R), not the (15,1,3) channel; no γ = 0 window at any magnitude (analytic for the box; scan for the full one loop). The MMS l.38 benchmark is replaced by MMR l.181 item 4. |
| S1, I6-01's citations | Accepted. H8 Prop. 1 (free masses) and the c = μ²/(4m²) line are the record closure; l.545 is the fermion-tower case; X45 replaces I2-04; the Schur step is scoped to finite-dimensional H. |
| S2, I6-04's closure | Accepted. First FAIL C1 (drops D4 / K1); one U(16); order zero fails; the grand-algebra neighbours are cited. |
| S3, NGE's premise | Accepted. The selection step cites NGE l.61-62, l.70-71 and l.88-90; l.80-82 is kept for the spectral tree form. |
| S4, I6-02's first screen | Accepted. C0 passes (open with decider I1); first FAIL C2′ on the record's evidence; P2 l.343-345 cited; lesson 2 scoped. |
| S5, framing | Accepted. PP l.186 is cited for the free sign; P2 l.42 is its mass-term version [I]; "closed at the record's level" replaced. |
| m1 | Accepted. MR l.54-56's 120 added (no su(8) piece). |
| m2 | Accepted. TS's FULL reading named; TOP l.165-166 and l.180 cited for the projection. |
| m3 | Accepted. The theta-lift tower with a (1,1,3) lowest K-type is noted; the closure does not rest on the absence. |
| m4 | Accepted. κ_ATX's (15,1,3) reading tagged [I]. |
| m5 | Accepted. Only colour singlets couple to the leptonic zero modes; the orientation is set by c₃ + 3c₁₃. |
| m6 | Accepted. X45 cited (with S1). |
| m7 | Accepted. I6-02's novelty column marked as overturned by the record check. |
