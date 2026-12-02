# Iteration 2 (17 October 2026)

*Exploratory, not pre-registered.*
- *The author's brief: start with O15's quick magnitude estimate, then fresh ideas aimed at a bundle lever that splits
  the 126's sextet from its decuplet.*
- *Record checks: `CLOSED.md`, `working/B_closed_register.txt` and the targeted check `working/E_record_check_iter02.txt`.*
- *Scoping scripts in `working/`:*
  - *`o15_magnitude.py`: exact spectra, numerical CW. Run 2 passes 8/8. Run 1's C6 used a bound guessed before running
    and failed; its log is kept.*
  - *`r1_twist_counts.py`: exact Schur characters. Run 2 passes 4/4; run 1 crashed on a format error.*
  - *`michel_fibre_group.py`: exact ranks. Run 2 passes 6/6.*
- *An independent referee reran all three and checked every number (`working/referee_iter02.txt`); the dispositions are
  in §6.*
- *Tags: [R] record, [C] computed here, [C, ref] computed by the referee, [A] short algebra, [I] inference.*
- *Paths are relative to the loop folder.*

## 0. Result

- **No OPEN-SPECIFIC.** Of the nine cards:
  - two are already in the record (O15 among them);
  - three are new and die on a screen;
  - three are model-building;
  - one is a reformulation close to the record's.
- **O15 is closed.** Inside the W_B sector the gauge box does favour the charge-preserving orientation. That is the
  record's own sign (MM), recomputed here in closed form on the lepton row.
  - It loses to the Majorana box at the record's own W_B carriers, where Σf⁴ ≈ 57–64 g_R⁴ against a threshold of
    ≈ 30–32 g_R⁴. It loses even from a shape-blind boundary.
  - It also loses to the spectral tree term, by 2–4×.
  - ITER_01's kill condition is met.
- **Two computed results that are new to the record**, both scoping:
  1. **A twist-count table for 14 SU(4) irreps, with their statistics under strict K2.** The 36 and the 60 were absent
     from the record. In NGE's standard orientation every bosonic R1-violator computed makes W_B worse. In the flipped
     orientation, which the record treats as an input (X28), the same bosons carry the window's sign.
  2. **Stabilisers of 126 representatives under SO(6,4).** D5's is su(3,2) (24), against the real sextet's 20 and the
     other decuplet competitors' 12 or less. Compact SO(10) gives the same numbers, so this is the SU(5)-singlet form
     of X123, a reformulation.

     The comparison holds only among the closed orbits compared. Non-closed orbits in the null cone reach 29 (referee).
- **The lever inventory (§3).** None of the levers listed supplies the heavier-sextet sign with the right sign without
  a declared input. Three items are open: the exchange atlas (O13), KK content on N beyond C₃, and a bounded,
  orbit-selecting SO(6,4) quartic on the 126.

## 1. O15: gauge alignment inside the W_B sector (charge half)

**Set-up** [R]. In the W_B sector the zero-mode Majorana arena is the lepton row: one SU(2)_R triplet S with
(B−L)/2 = 1 (DN §1.1). The charge half is S's orientation: a null triplet (charge-preserving) against a non-null one
(charge-breaking).
- The leptoquarks are twisted and sit at the KK scale.
- With Y = T3R + (B−L)/2, the neutral null state is |−1⟩. The script labels it |+1⟩; the spectra are mirror-identical,
  so only the label differs.
- TOP §6.10 lists gauge alignment "after a topological reduction" as live.

**Computed** [C, confirmed by the referee].
- **Quadratic term.** Σm_V² = 4g_R² + 2g′² on every orientation, so the quadratic functional is blind.
- **Spectra.**
  - Null: {0, g_R², g_R², 2(g_R² + g′²)}.
  - Non-null: {0, 2g_R², 2g_R², 2g′²}.
- **Quartic term.** Σm_V⁴(null) − Σm_V⁴(non-null) = 2g_R²(4g′² − g_R²). That is 10 g_R⁴ at g′² = (3/2)g₄² with
  g₄ = g_R, and 10.5–10.9 g_R⁴ at the carriers' g₄ ≠ g_R (referee m6).
- **Majorana box.** f⁴/2 per family.
- **Flat-start leading log.** Gauge beats the Majorana box iff Σf⁴ < 30 g_R⁴ (32 g_R⁴ at the carriers). That is
  f ≲ 1.19–1.34 for one family. In the numerical CW scan, f ∈ {0.1, 0.4, 0.7, 1.0, 1.5}, the total turns
  charge-breaking only at f = 1.5.

**Record cross-check** [R].
- **MM's raw results.** They hold the sign and the comparison already:
  - "Gauge loops therefore PREFER the SM orbit";
  - "Sum M_V^4 = 3.21 against 2.25 and 2.04" (the closed form gives 0.94 against MM's 0.96, per the referee);
  - "Radiative alignment from a flat start fails at the data's r" (MM raw_agent_results.json l.10, l.205, l.215; MM
    SYNTHESIS §1 item 6, r > 2.41).
- **The record's carriers.**
  - The W_B package fixes the Majorana Yukawas through the link L1: "M_WR = g_R h and M_Ni = y_Mi h … with
    sum y_M^2 = 8 g^2" (TS §1.3(a)).
  - With NGE's decisive carriers (ρ = 0.1252–0.1405), that gives Σf⁴ = 8g_R⁴/ρ ≈ 57–64 g_R⁴, about twice the
    threshold (referee M1).
  - o15's own CW formula with these inputs favours charge breaking at every Λ/v from 3 to 10⁴.
- **The spectral tree term.** At the record's own λ = 8g²ρ ≈ 0.30–0.33 (TS §1.2), it beats the gauge part by 3.8–4.3×
  at Λ/v = 100, and by 1.8–2.1× at 10⁴ (referee S1). The run-2 check C6 is post hoc.
  - Above the twisted KK level, at Λ/v ≈ 1–8 for the carriers, the orientation terms are KK sums. NGE §0 item 7 finds
    that the vev-dependent KK terms exceed |V₁| at 30 of 42 carriers.
- **β_H.** ITER_01 §4 compared with β_H; that comparison is withdrawn. 0.14 is VA's β_X of the precursor X, and 1.95
  is TJ's spectral-strength lock; neither was computed with gauge boxes on H (E Q1; referee S11).

**Verdict: CLOSED-BY-RECORD.**
- **First FAIL: C0.** MM's flat-start balance already settles it.
- **ITER_01's kill condition is met.** The kill was "the estimate falls short, or the sign is wrong"; the estimate falls
  short.
- **What would revive it.** Only a declared shape-blind boundary together with dropping L1, which voids the TSN/TST
  carriers the W_B package rests on.
- **What is new here.** The closed form on W_B's lepton row, as a check of MM.

## 2. The cards

| ID | idea | door / lever | first FAIL | also fails | verdict |
|---|---|---|---|---|---|
| I2-00 | O15: gauge alignment inside W_B fixes the charge half | H13 / W_B sector | C0 (MM's flat-start balance; L1 carriers have Σf⁴ ≈ 2× the threshold) | C3, C5 | CLOSED-BY-RECORD |
| I2-01 | LR parity as spacetime parity: the decuplet's partner is (10̄,3,1), the sextet's is a copy of itself | H13 / LR parity | C2″ (P-even S_L†S_R mixing gives m² ± \|μ²\|: one sextet lighter, no sign) | C3 (declared, PS-generic DIP content) | CLOSED-NEW |
| I2-02 | KK on N splits sextet and decuplet: the ℤ₂ projection, then the KK levels | H11† / N | C0 (for C₃'s harmonics the (6,1,1) at 5/a² lies below the (10,1,3) at 9/a² + 4/b², for any radii; the ℤ₂ is the central −1) | C8 (Test KS) | CLOSED-BY-RECORD (for C₃) |
| I2-03 | Michel on the fibre group: isotropy of 126 orbits under SO(6,4) | H13 / fibre group | C3 (an SO(6,4)-symmetric potential with PS-only kinetic terms is unprotected; H9N §5(c)) | — | REFORMULATION (the SU(5)-singlet form; X123) |
| I2-04 | H8 fermion towers with SO(6,4)-fixed Clebsches to the 126 induce the split | H13 / H8 towers | C3 (couplings declared; X45) | — (C2 rests on the unrefereed partner-slope lemma) | MODEL-BUILDING |
| I2-05 | Massive (6,2,2) coset vectors load the sextet more than the decuplet | H13 / the coset | C3 (needs g_p > g_k, a free and regulator-dependent ratio) | — (C2″ fails only at g_p ≤ g_k) | MODEL-BUILDING |
| I2-06 | A ℤ₄ grading i^q on V₋ index counts separates q = 0, 4 from q = 2 | H13 / fibre | C2″ (no source within O(6,4)) | C7 | CLOSED-NEW |
| I2-07 | W_B splits them; reopen its energetics with R1-violating bulk content | H22† (energetic, NG-V5†) / W_B | C2 (energy-based; fails DN S-ii, which the NG-V5† framing waives) | C2′ (S-v for bulk 6/10), C3 | MODEL-BUILDING (qualified, §2) |
| I2-08 | An internal SU(2)_R self-dual background is felt by the decuplet (a triplet), not the sextet | H13 / BPST-type evasion | C2″ (the Landau shift raises the decuplet, and an SU(2)_R flux lifts the Higgs zero mode; X58) | C7 (the spin-connection version is Euclidean only and invisible to Lorentz scalars unless graviweak) | CLOSED-NEW |

### Reasons where the record did not decide outright

- **I2-01** [I]. E Q2 says this is "NOT IN RECORD as a parity argument for the sextet's mass or orientation".
  - LR parity maps (10,1,3) to (10̄,3,1) but the (6,1,1) to a copy of itself. So it splits the two structurally, and
    allows a P-even mixing S_L†S_R.
  - That mixing splits the sextet pair to m² ± |μ²|, so one combination gets lighter, and no sign for η follows.
  - ITER_01 cited TD's "cannot choose between D5's shapes" here. That sentence concerns the arrow of time with parity
    imposed, so the citation is withdrawn (referee M3).
- **I2-03** [C; C, ref].
  - **Stabiliser dimensions** (real; "5-plane alone" is not in the 126 and is shown only as a control; referee m9):

    | representative | so(6)+so(4) | so(6,4) | so(10) (ref) |
    |---|---|---|---|
    | D5, the (5,0)-form of a type-(3,2) complex structure | 12 | 24 (su(3,2)) | 24 |
    | the real sextet, either self-dual completion | 16 | 20 (so(5) ⊕ so(1,4)) | 20 |
    | the decuplet with S invertible | 12 | 12 | 12 |
    | colour rank 2, null S / real S (ref) | 8 / 8 | 12 / 8 | — |
    | colour rank 4, null S / real S (ref) | 9 / 10 | 9 / 10 | — |
    | the null sextet (ref) | — | 12 | — |

  - **What it shows.** Among these closed-orbit representatives, D5 has the largest stabiliser under the fibre group.
    The PS-level Michel comparison is the record's 16 against 12, in the sextet's favour.
  - **What it does not show.**
    - The same 24 / 20 / 12 arises for compact SO(10). The reversal is the enlargement from PS to SO(10), and D5 is the
      SU(5)-singlet direction: X123's EQUIVALENT form. D5's stabiliser is already recorded ("with stabiliser U(3,2)",
      E_equivalences.md l.278).
    - Under SO(6,4), pure 5-forms whose isotropic 5-plane contains a real null 4-plane have stabiliser 29 (24 with a
      null 2-plane). They lie in the real null cone, where every continuous invariant takes its value at 0. Michel-type
      reasoning for SO(6,4) is therefore restricted to closed orbits [C, ref; I].
    - The entangled cone point (PS 9 in the record's stage-4 Michel output) is uncomputed.
  - **On potentials.**
    - Bounded, renormalisable SO(6,4)-invariant potentials do exist, for example λ(Q₂ − v²)², with Q₂ the η-induced
      Hermitian form. On the arena, though, Q₂ is the PS norm (every arena component has even V₋ degree), so they are
      shape-blind.
    - Whether an orbit-selecting, bounded invariant quartic exists on the 126 is not checked. ITER_02's first draft
      read P3 C2 as excluding all bounded potentials; that reading is withdrawn (referee M4).
  - **The |I|² seed.** Bounded, orbit-sensitive invariants start at |I(Δ)|², degree 8, for holomorphic SO(10,C)
    invariants I.
    - The quartic holomorphic invariant I₄ vanishes on D5, the S-invertible decuplet, the null sextet and the pure k = 4
      form. It equals 10 on the real sextet.
    - So such terms could at most penalise the real sextet (a partial η). They cannot touch the charge-breaking
      competitor [C, ref].
    - The first draft's reason, that a reductive stabiliser implies a closed orbit, is wrong. The right reason for the
      sextet is a vanishing moment map (Kempf–Ness), plus I₄ ≠ 0 [I, ref].
    - Such terms are as unprotected under PS loops as the mechanism itself (H9N §5(c)).
- **I2-05** [I, E Q6]. On the 126, the coset-vector Casimir is 6 on the decuplet and 10 on the sextet.
  - At equal coupling, k + p is the same on every component, so massive healthy (6,2,2) vectors give no split above
    their mass.
  - Below their mass only PS loops act. PS gauge alignment there is the wrong-sign MAC (X7); the mass split itself is
    scheme-dependent and 12× short in MS-bar (X3).
- **I2-06** [I].
  - i^q is the action of i·1 on V₋. That rescales η on V₋ by −1, which is the Weyl map between SO(6,4) and SO(10), not
    an element of O(6,4).
  - It does not even preserve the 126: it sends the (15,2,2) block into the 126̄ (referee).
  - Its signature-change reading is closed (X143).
- **I2-07** [C for the table; I for its use].

  | SU(4) rep | t(A), t(B), t(C), t(D) | R1 | strict-K2 statistics |
  |---|---|---|---|
  | 4, 15, 20, 20″ | — | holds | fermion (4, 20, 20″); boson (15) |
  | 6 | 0, 6, 4, 2 | fails | boson |
  | 10 | 0, 9, 6, 6 | fails | boson |
  | 20′ | 0, 12, 14, 10 | fails | boson |
  | 45 = [2,1,0], 50, 64, 70, 84 | (in the log) | fails | boson |
  | 36 | 0, 27, 24, 24 | fails | fermion |
  | 60 | 0, 42, 40, 44 | fails | fermion |

  - **What the table shows.** In every R1-violating row computed, 4t(B) − 3t(D) > 0: W_B twists more than ¾ of D. So
    whether such content helps or hurts W_B depends only on the sign of the per-component twist coefficient Δ, not on
    the representation [C, ref].
  - **Standard orientation** (Δ > 0 for bosons; DN, NGE). Strict-K2 bosons in the 6, 10, 20′ and so on make W_B
    worse. So NGE's bulk-6/10 window, which needs "the sign that makes twisting lower the energy", is shut for the
    flat one-loop functional.
    - NGE §3 notes that under strict K2 these are the linear arena's fields (scalars), without drawing the sign
      consequence.
  - **Flipped orientation**, which the record keeps as an input (X28; NGE §0 item 1, §1.3: the flip "is not a choice
    of statistics"). Here strict-K2 bosons carry the window's sign, and DN §3.4 finds B-I-I "the minimum for Δ_S < 0"
    with bulk (10,1,3) + (10̄,3,1) + (6,1,1).
    - NGE's flipped-orientation obstacle is B-ω-I below B-I-I.
    - A bulk (10̄,3,1) twists 27 of its 30 components in B-I-I and only 20 in B-ω-I, which tilts the flip toward B-I-I
      [C, ref; I]. That is a seed (§5).
  - **The fermion direction is uncomputed.** It assumes that twisting lowers a spin-½ tower's energy on L(3,1), which
    the record has not computed (TOP §4: on S¹ "antiperiodic fermions act like bosons").
  - **The record's only R1-violating bulk fermions**, the monolith's "2×45 adjoint fermions", carry SO(10)'s adjoint
    (not the SU(4) irrep [2,1,0]). Their PS parts all have c = +1, so they are inadmissible under strict K2.
- **I2-08** [I + R].
  - An internal SU(2)_R background lifts the decuplet (a Landau-type shift |qF|), which selects against D5. It also
    lifts the Higgs zero mode (prop:chargebit; X58).
  - The self-dual spin-connection version is Euclidean only (TD row 1). It is invisible to Lorentz scalars unless
    SU(2)_R is identified with SU(2)_+ (graviweak, C7).

## 3. The lever inventory: does a lever split the 126's sextet from its decuplet?

| lever | acts on (6,1,1) vs (10,1,3) | sign | source |
|---|---|---|---|
| the (6,4) sign, θ, G | uniformly (even V₋ degree) | none | H9N §6; ITER_01 L1 |
| c, z (Spin-ℤ₄), the ℤ₂ of N (= −1 ∈ SO(6,4)) | uniformly (central) | none | E Q3; [A] |
| Krein forms, γ_F, J (KO-6, Majorana–Weyl) | uniformly on C⁸; only Mᵀ = M | none | D Q1 |
| one 16 per family (the Majorana menu) | equal Yukawas: an accidental U(8) | none | P2 headline 2 |
| PS gauge interactions | split them | MAC wrong (X7); mass split scheme-dependent, 12× short in MS-bar (X3) | RS prop:dressing |
| the fibre's own 10 (heavy exchange) | the purity violation sits in the V₊ sextet channel | anti-aligns | X14 (BS §4.4) |
| the 10/126 multiplet signs (σ₁₀, σ₁₂₆) | act on the RR sextet (an equal mix of the 10's and the 126's), not on the decuplet | declared per multiplet | H9N §6; E Q2 (c) [I] |
| LR parity as spacetime parity | split them (partner vs self-map) | none: the mixing makes one sextet lighter | I2-01 |
| KK levels on N (C₃ harmonics) | split them | wrong, for any radii | E Q3; hybrid_kk_finite (iv) |
| massive coset vectors | split them | none at equal coupling | I2-05 |
| the soldering 54 | second order only | free | I1-10 |
| the W_B sector | split them (no sextet zero mode) | — (a declared sector) | DN §1.1 |
| the fibre group's isotropy (SO(6,4) or SO(10)) | split them in D5's favour (closed orbits compared) | right, but unprotected under PS loops; the bounded renormalisable invariants found are shape-blind | I2-03 |

**Reading.** None of the levers listed supplies η's right sign without a declared input: a sector, a multiplet sign,
a coupling ratio or an enhanced symmetry. This agrees with the record's "the sign is an irreducible input" (A2W F7).

**Open, not checked:**
- the exchange-sign atlas (O13);
- KK content on N beyond C₃ (C₅ and 126-valued harmonics; E Q3 (c));
- a bounded, orbit-selecting SO(6,4) quartic on the 126.

## 4. Lessons

1. **On the sextet–decuplet split.** The levers that split the two parts do so with the wrong sign, with no sign, or
   through a declared input. The one with the right sign, the fibre group's isotropy, is the SU(5)-singlet
   reformulation, valid among closed orbits. Its natural realisation, an SO(6,4)-symmetric potential, is unprotected
   once only PS is gauged.
2. **On the charge half inside W_B.** The gauge box has the right sign (MM's, recomputed in closed form here). It
   loses to the Majorana box at the record's own carriers, where Σf⁴ ≈ 57–64 g_R⁴ against a threshold of ≈ 30, even
   from a shape-blind boundary. Dropping the link L1 is the only escape, and that voids the carriers.
3. **On W_B's energetics.** Strict K2 fixes the statistics of R1-violating content. Whether that content helps W_B
   then turns on the orientation input (X28): it hurts in the standard orientation, and carries the window's sign in
   the flipped one.

## 5. Seeds for iteration 3

| seed | question | cost | kill condition |
|---|---|---|---|
| S3-a | Classify the closed orbits of the 126 under SO(6,4) or SO(10). Does a bounded, orbit-selecting invariant quartic beyond Q₂ exist? Compute the entangled cone point's stabiliser. (The \|I\|² route reaches at most part of η.) | hours to a day, exact | no orbit-selecting bounded quartic, or D5 not the closed-orbit maximum |
| S3-b | First the spin-½ twist coefficient on L(3,1) (NGE's method, one tower). Then H8 towers × R1: are there light rungs in 36- or 60-type content? | hours | the fermion sign is the bosonic one, or no such light rungs |
| S3-d | Flipped orientation with bulk (10̄,3,1) content: does it put B-I-I below B-ω-I, NGE's flipped-orientation obstacle? Or say why the flip is excluded | hours | B-ω-I stays lower |
| O13 | the exchange-sign atlas | about a day | unchanged |
| O14 | CSDR over N; KK content beyond C₃ (C₅, 126-valued harmonics) | days | weaker after E Q3 for C₃ |

S3-c is retired: its first question is answered (no) at the record's carriers.

## 6. Referee and dispositions

Referee: `working/referee_iter02.txt` (17 Oct). It found 7 MUST-FIX, 11 SHOULD-FIX and 12 MINOR items, and confirmed
every computation.

| item | disposition |
|---|---|
| M1, O15 fails at the record's carriers | Accepted. Relabelled CLOSED-BY-RECORD (C0: MM's flat-start balance; L1 gives Σf⁴ ≈ 57–64 g_R⁴); S3-c retired. |
| M2, novelty overstated | Accepted. O15 is now a check of MM. ITER_01's heavy (1,1,3) exchange was already a right-sign (declared) source. |
| M3, I2-01's quote misattributed | Accepted. Now CLOSED-NEW at C2″, also C3. |
| M4, P3 C2 misread | Accepted. Bounded invariant potentials exist (λ(Q₂ − v²)²) but are shape-blind on the arena; first FAIL is C3. |
| M5, the reversal unscoped | Accepted. Scoped to closed orbits among the representatives; the referee's rows added; X123 and E3 l.278 cited; the 29-dimensional null-cone stabilisers recorded; the \|I\|² seed limited to a partial η; O17 left open (it concerns the 16). |
| M6, orientation and fermion sign | Accepted. The O2 claim is qualified to the standard orientation and the flat functional; the flipped orientation stated; the fermion sign made a prerequisite of S3-b; seed S3-d added. |
| M7, the inventory | Accepted. Rows added (the 10, the 10/126 signs, the 54); the reading is limited to the levers listed; open items named. |
| S1, S11 | Accepted. The comparison is quoted at λ = 8g²ρ; C6 labelled post hoc; the KK caveat added; the β_H comparison withdrawn. |
| S2, screen order | Accepted. Rows reordered, with reasons. |
| S3, KK claim scoped to C₃ | Accepted. |
| S4 | Accepted. |
| S5 | Accepted. The referee's representatives were added; the entangled cone point is listed as open. |
| S6, S7 | Accepted. Reasons corrected and retagged. |
| S8 | Accepted. I2-07's first FAIL is C2 (S-ii waived by the NG-V5† framing); C2′ (S-v) added. |
| S9, S10 | Accepted. |
| m1–m12 | Applied: paraphrases unquoted (m1); tags (m2); the LEDGER table rewritten with D/E Qn (m3); "exact spectra, numerical CW" (m4); the \|−1⟩ label noted (m5); g₄ ≠ g_R noted (m6); the scanned f noted (m7); I2-08 names its SU(2) (m8); the "5-plane alone" control noted (m9); LEDGER text scoped (m10); README updated (m11). m12 (the BOM) is harmless and left. |
