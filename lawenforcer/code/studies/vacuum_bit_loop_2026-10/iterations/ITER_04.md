# Iteration 4 (17 October 2026)

*Exploratory, not pre-registered.*
- *The author's brief: "fresh cards aimed at the vacuum bit, using iteration 3's lessons; take up O13 if nothing
  survives". No card survived, so O13 was taken up (§3).*
- *Record check: `working/F_record_check_iter04.txt` (cards) and `working/G_o13_groundwork.txt` (O13's conventions).*
- *Scoping scripts in `working/` (run logs kept, failures included):*
  - *`s4_perturbative_content.py`: an integer program over bulk K-types. Run 4 passes 9/9 (§2, I4-04).*
  - *`o13_atlas_lib.py` and `o13_atlas.py`: the channel atlas. Run 4 passes 10/10 (§3).*
  - *`o13_magnitude.py`: the (35,1,5)'s magnitude. Run 1 passes 3/3.*
  - *`o13_tilt_check.py` (added after the referee): which coupling combination decides product against entangled.
    Run 1 passes 5/5.*
- *An independent referee recomputed every number by other methods (`working/referee_iter04.txt`, with scripts in
  `working/referee_iter04_checks/`). It found 5 MUST-FIX, 8 SHOULD-FIX and 10 MINOR items, all accepted (§7). Its
  corrections changed three of the draft's conclusions: O13's magnitude (a combination does give a window at γ = 0),
  I4-04's perturbativity, and the scope of I4-04's robustness.*
- *Tags: [R] record, [C] computed here, [C, ref] computed by the referee, [A] short algebra, [I] inference.*
- *Paths are relative to the loop folder.*

## 0. Result

- **No OPEN-SPECIFIC.** Four fresh cards give one CLOSED-NEW, one REFORMULATION and two MODEL-BUILDING. O13, taken up
  as the brief asked, is MODEL-BUILDING.
- **I4-01, "unbroken gauge group compact" on the 126: CLOSED-NEW.**
  - Read literally, the rule excludes nothing.
  - Read strictly, for the 126 alone breaking a gauged SO(6,4), it excludes D5, whose stabiliser su(3,2) is
    non-compact. That setting lies inside NG-G3.
  - In P3's own sequence (54′ then 126) it is vacuous.
- **I4-02, the index-character sector weight T_I: REFORMULATION** of DN §1.1's fact.
  - T_I is 972 in B-I-I, −1944 in A-I-ω and A-ω-I, and 0 elsewhere [C; C, ref, two methods].
  - It picks B-I-I only with a declared global orientation of S±.
- **I4-04, the least non-perturbative content that selects W_B: MODEL-BUILDING, still non-perturbative.**
  - At one loop in NGE's functional, one bulk fermion in (36,1,2) or (36,2,1) (sometimes both, sometimes with
    4-plets), plus 4–12 SU(2)-charged bulk scalars, makes B-I-I the minimum by 3 |V₁| in all 248 cases. The level-0 β
    is 52–128.
  - Over the KK tower the couplings reach a one-loop pole at 3.4–4.7/R [C, ref]. Iteration 3's content reached one at
    1.6–2.5/R.
  - NGE's own control rule flags 190 of the 248 cases as out of control. In the 58 controlled cases the content needs
    β ≥ 68.
- **I4-03, ³He-A-type feedback: MODEL-BUILDING** (first FAIL C3). Its distinctive near-critical part is untested.
- **O13, the exchange atlas on H: MODEL-BUILDING.** The kill condition is not met, in magnitude as well as in sign.
  - **Sign** [C]. This is the first exchange-sign atlas on the elementary H. Several channels have D5 as a local
    maximum of their norm on every test direction.
  - **Single channels fail in magnitude** [C; C, ref].
    - The (35,1,5) alone needs a declared double trace γ > c₄.
    - At γ = 0 no dynamics of the (35,1,5) channel can lift the quark-sextet tachyons. This is exact.
    - Test J's pair (1,1,3) + (15,1,1) needs γ > c₄/2.
  - **Three heavy bosons give a tree-level window at γ = 0** [C, ref; A; C]. They couple to the su(8)-adjoint parts of
    G = HH†: (15,1,1) + (1,1,3) + (15,1,3).
    - With equal couplings their exchange is −c(q − t²/8). That is the single-trace sign plus a positive double trace,
      a window about 14 % wide. It is degenerate along the rank-one U(8) orbit.
    - The degeneracy is lifted by the sign of η_eff = c_(15,1,1) + c_(1,1,3)/2 − (3/2) c_(15,1,3). A positive sign
      selects D5's orbit; a negative one selects the maximally entangled point.
  - **So the bit is relocated, not derived.** It becomes the sign of a declared U(8)-breaking combination of couplings.
    - Two of the three fields are fibre-algebra currents, but their couplings are free (TJ J.3, EXTENSION).
    - The (15,1,3) lies in the 210.

## 1. The cards

Four fresh cards, each drawn from one of iteration 3's lessons.

| ID | output | mechanism (at most three sentences) | door | lever | why it is not in CLOSED or the LEDGER |
|---|---|---|---|---|---|
| I4-01 | product orbit | Iteration 3: every bounded SO(6,4)-invariant quartic on the 126 is λQ₂², so an SO(6,4)-symmetric 126 has the whole level set {Q₂ = v²} as its vacuum manifold. P3 C2 item 4 selected PS among degenerate 54′ vacua by "unbroken gauge group compact". Apply that rule to the 126's level set. | none dropped (works under H21; premises H0a, H2) | the (6,4) sign | P3 C2 applied the rule to the 54′ only; the 126's degenerate manifold is new (I3-03) |
| I4-02 | B-I-I | Weight the 16 sectors by the twist count of the Dirac index I(16), T_I(s) = −(2/3) Re[χ₁₆ (χ_S⁺ − χ_S⁻)](g_s). It is non-energetic and SM-free, and positive only in B-I-I (iteration 3). | H22† | p = (6,2,2), the fibre group's noncompact part | the count is new (ITER_03 §2.3); the seam O4 asks for exactly such a weight |
| I4-03 | product orbit (both halves) | In superfluid ³He the weak-coupling (fermion-loop) Ginzburg–Landau coefficients favour the isotropic B phase, the analogue of Trap 2's spread vacuum. Spin-fluctuation (paramagnon) feedback stabilises the A phase, whose order parameter d_μ(m + in)_i is a rank-one product, like D5. Here: exchange of a near-critical particle–hole fluctuation channel shifts the condensate's quartics toward the product orbit. | H13 | none intrinsic (unless the bundle supplies the channel) | the record's exchanges (X11, X12, X14, Test J) are single channels; the ³He logic and a full atlas, particle–hole channels included, are O13, unrun |
| I4-04 | B-I-I | Iteration 3's B-unique fermions select W_B but are non-perturbative. Ask for the least non-perturbative bulk content, any combination of fermionic and bosonic K-types, that makes B-I-I the global minimum at NGE's carriers: an integer program with the first-KK-level β coefficients as the objective. | H22† kept (NG-V5†) | strict K2's statistics | iteration 3 tested single K-types only (I3-02; referee M2) |

## 2. Screening

### I4-01: unitarity on the shape-blind manifold

- **Record** [R, F_record_check_iter04.txt].
  - The rule "Unbroken gauge group compact" is applied only to the 54′ polarisation orbits (P3 l.63-71, l.190-191),
    where it is "the definition of 'maximal compact'". The record then restates it as the type rule (RS mt:type;
    prop:unitary, l.886-892).
  - Both premises of this card are on record:
    - D5's fibre-group stabiliser is U(3,2), whose maximal compact subgroup is U(3) × U(2) (RS prop:32, l.1030-1031).
    - One competitor the rule keeps is RS's own commutant-23 vacuum, which breaks hypercharge (RS l.2256).
  - It is not in the record as a rule on the 126.
- **Door.** The card drops no door [I, after the record check].
  - The rule is SO(6,4)-invariant and uses G alone, so it keeps H21. It lies outside the reach of the NG-V4 theorem.
  - It rests on the standing premises H0a (unitary gauge action) and H2 (compact type).
  - It is a rem:principles-type candidate, like Michel isotropy (X119).
- **Applied to the 126** [C, iteration 3's stabilisers; A; C, ref]. The stabiliser dimensions below are given as
  (dimension in so(6,4)) / (dimension in its compact part k). There are three settings.
  - **Literal: the unbroken gauge group is compact.** Only PS is gauged in the separated reading (RS l.886-892), so
    every 126 vacuum leaves a compact stab ∩ PS. The rule excludes nothing: it is insufficient.
  - **P3's own sequence, 54′ then 126.** P3 C2 applies the rule to the 54′ breaking gauged SO(6,4) (P3 l.47-49,
    l.63-71). The unbroken algebra after the second step is stab(54′) ∩ stab(126). That lies in PS, so it is compact for
    every 126 vev. The rule is again vacuous.
  - **Strict: the 126 alone breaks a gauged SO(6,4), and the whole stabiliser must be compact.**
    - It excludes:
      - D5 (su(3,2), 24/12, Killing (+12, −12));
      - the entangled cone point (so(4,3), 21/9);
      - the real sextet (so(5) ⊕ so(1,4), 20/16).
    - It keeps:
      - the S-invertible decuplet (12/12, so the stabiliser lies in k);
      - colour rank 2 with real S;
      - colour rank 4;
      - generic points.
    - Undetermined: colour rank 2 with null S (12/8; its compactness is not established).

    So it selects against D5, toward the compact-stabiliser competitors. And it applies only with SO(6,4) gauged, which
    lies inside the NG-G3 theorem: the indefinite kinetic form makes the 24 non-compact vectors tachyonic ghosts (P3 C1,
    FAIL).
- **What it shows.** Where the 126 alone breaks a gauged SO(6,4), the principle the record uses to select PS from the
  54′ excludes the Standard-Model orbit.
  - D5's stabiliser is non-compact because of the (6,4) sign; in SO(10) it would be su(5).
  - This is not a general pattern of the fibre group's principles. Under SO(6,4), Michel's isotropy favours D5, whose
    stabiliser is strictly the largest (I2-03; `michel_fibre_group` run 2, M6).
- **Verdict: CLOSED-NEW.** First FAIL: C2″. The rule is insufficient in the literal reading and in P3's sequence, and
  selects against D5 in the strict one.
  - Also fails C8 (NG-G3). Only the strict reading needs SO(6,4) gauged, which puts the (6,4) form into a gauge kinetic
    term. That is C8's question (Trap 1).
  - The same point could be filed under C1, since that case lies inside NG-G3's THEOREM part. It is placed at C8
    because the literal reading, which needs no gauged SO(6,4), already fails at C2″.

### I4-02: the index-character sector weight

- **Record** [R, F_record_check_iter04.txt]. Not in the record.
  - No record item weights sectors by a Dirac index, a character or any equivariant-index quantity. I(16) appears only
    in H8's tower-index condition (Prop. 4).
  - The nearest items are X69 (CLOSED-BY-RECORD), DN §1.1's fact, X94-X96 (counts, R1), X104 and X107 (filters), X131
    (APS η, dead), and the open seam O4.
- **What T_I is** [I + C; C, ref].
  - T_I(s) = −dim I(16)^{g_s}, minus the virtual dimension of the part of the index that the holonomy fixes.
  - The values are 972 in B-I-I, −1944 in A-I-ω and A-ω-I, and 0 in the other thirteen sectors.
    - The record check computed them from H8's signed list, using Weyl-formula twist counts.
    - The referee confirmed them from the product formula for χ_S⁺ − χ_S⁻, which is independent of the representative
      to 1e-11 (`ref_i402` run 2).
    - H8's halves are 5600 and 5600, so dim I(16) = 0.
  - T_I can be non-zero only where the holonomy fixes no vector of p = (6,2,2), that is in A-I-ω, A-ω-I and B-I-I
    (`s3b_p_fixed_vectors.py`).
- **Where it fails: C3.** B-I-I comes out only with three choices made together:
  - the signed reading;
  - H8's S± orientation (`h8_dirac.py` l.52);
  - "maximise".

  Reverse the orientation, or minimise, or maximise |T_I|, and the pair A-I-ω, A-ω-I wins: |T_I| = 1944 > 972.
  - Only the global orientation is free [C, ref]. K = SU(4) × SU(2) × SU(2) is simply connected and S(p) is a genuine
    K-module, so the relative sign of B-I-I against the A pair is fixed.
  - The orientation is therefore a declared binary datum, B-I-I against the A pair, and C3 is the cleaner first FAIL.
  - Left undeclared, the same failure reads as C2′ (S-i): the rule does not single out a sector.
- **With the orientation declared**, the weight meets (S-ii), (S-iii) and (S-v).
  - Its support and sign then encode DN §1.1's fact, "B-I-I is the only sector that is free on V₊ and trivial on V₋":
    X69's V₊ condition plus trivial SU(2) holonomies.
  - (S-iv) is met only by declaring the weight in place of the sector.
- **Also fails: C5.** T_I uses only K acting on p and on 16|_K. These K-modules are the same for compact SO(10) ⊃ PS, so
  the weight is generic as the (6,2,2), and the (6,4) sign does not enter.
- **Verdict: REFORMULATION.** First FAIL C3 (a declared orientation); also fails C5.

### I4-04: the least non-perturbative content that selects W_B energetically [C; C, ref]

- **Script.** `s4_perturbative_content.py`, run 4, passes 9/9.
  - Run 1 passed 6/6.
  - Run 2 overflowed in the pole formula; its log is kept.
  - Run 3 added the R1 diagnostics and the margin scan.
  - Run 4 verifies the M = 3 content in all 248 cases.
- **Set-up.** Iteration 3's machinery, unchanged:
  - NGE's sector table, standard orientation, 62 carriers × κ_L × bidoublet (248 cases);
  - Δ_F(0) for massless 7D Dirac fermions;
  - Δ_S(1) for bosonic helpers given a bulk mass a = 1 (no 4D zero modes);
  - tableau twist counts.
- **The program.** An integer program minimises the worst first-KK-level β coefficient (SU(3), SU(2)_L, SU(2)_R in
  B-I-I). The constraint is that B-I-I lies below all 15 other sectors by a margin M |V₁|.
  - It ranges over 288 fermionic and 29 bosonic K-types, up to 20 copies each.
  - Control: the iteration-3 referee's SU(2)_R indices (675, 360) are reproduced.
  - The referee recomputed the twist counts by the Weyl character formula and the level-0 indices by character
    derivatives, for all 317 K-types. Both agree exactly. It also re-solved every program to proved optimality.
- **NGE's R1 defect, and why tiny content works without a margin** (M → 0).
  - NGE §2.4 (NOTE l.330-338) already reports the defect δ = E(B-I-I) − ¼E(A-I-I) − ¾E(D-I-I) [R].
    - With T1, "the tree and the flat one loop cancel in it" (l.331), so δ is built entirely from NGE's vev-dependent
      one-loop terms.
    - It ranges over [−9.10, +2.02] |V₁| across the T1 variants with κ_L ≤ 2.
    - NGE also finds 18 flipped cases with B-I-I below both A-I-I and D-I-I.
  - Over the 248 cases here δ is negative in 242. Its median is −0.365 |V₁|, its minimum −9.103 and its maximum
    +0.003. |δ| exceeds 1 |V₁| in 66 cases and 3 |V₁| in 20 [C; C, ref].
  - NGE calls these terms "the only R1-breaking pieces", and finds them "small against the margins where first order
    controls them" (NGE §3, l.401).
    - First order does not control them at 30 of TSN's 42 carriers (NGE §0 item 7).
    - By NGE's own decision rule (PLAN §3), a window counts only when every sector's vev-dependent one-loop terms are
      below |V₁|; otherwise it is OUT-OF-CONTROL. That flags 190 of the 248 cases [C, ref]. The ratio ctl (the largest
      such term over |V₁|) has median 3.59 and maximum 62.7.
  - **R1-obeying content can open only δ-sized windows.**
    - Added R1-obeying content can close the gap between A-I-I and D-I-I, and δ < 0 then puts B-I-I lowest. Such
      content includes bulk 16s, bidoublets and adjoints, with β as low as 7.
    - Check K8's bound is an identity [A]. With R1, E(B) = ¼E(A) + ¾E(D) + δ, so B can lie at most |δ| below
      min(E(A), E(D)).
  - So X32 ("Bulk fermions in R1-obeying representations ... do not open one") stands within NGE's uncertainty. The
    only windows R1-obeying content opens are δ-sized, and δ is made of the uncontrolled terms.
- **With a margin M = 3 |V₁|**, which exceeds |δ| in 228 of the 248 cases.
  - **Feasible in every case**: 248/248 [C; C, ref].
    - Verified by direct recomputation of all 16 sectors: margins +3.001 |V₁| or more (draft), +3.002 to +971 (referee).
  - **The content** [C, ref, all 248 cases; the draft's summary rested on the eight most frequent contents printed, 47
    cases].
    - There are 164 distinct minimax-optimal contents.
    - The fermion part is one (36,1,2) in 85 cases and one (36,2,1) in 80. The rest add 4-plets ((4,2,1), (4,1,2),
      (4,1,4), (4,4,1), (4,2,3), (4,3,2)) or a second 36; 32 cases have both 36s.
    - The scalar count, 4–84, is arbitrary under the minimax objective. With a secondary objective (fewest multiplets
      at the optimal β) it is 4–12, mostly (1,3,3) helpers. For example 1×(36,1,2) + 7×(1,3,3) is optimal in 37 cases.
  - **The worst-factor level-0 β is 52–128.**
    - In 78 cases a content with β ≤ 53.34 is proved not to exist.
    - There the least β is 54.7–68 in 22 cases (σ 2.94–5.25), and 116–128 in 56 cases (σ 2.14–2.62), with two 36s and
      4-plets.
- **Perturbativity over the KK tower** [C, ref].
  - On L(3,1) the multiplicities grow with the level, so b grows threshold by threshold. This is the power-law running
    that H8 NOTE l.549-551 warns of.
  - The draft's pole formula, (1.5/R) exp(2π/(α t)), kept b at its first-level value. Over all 248 contents it gives
    11–203/R; the draft's 166–196/R came from the printed subset.
  - One (36,1,2):
    - the cumulative SU(3) b is 52, 248, 580, 1160 and 2080 at the thresholds 1.5, 2.5, 3.5, 4.5 and 5.5/R;
    - the SU(3) pole is at 4.45/R from matter alone, and at 4.72/R with the 7D PS gauge KK modes and the 4D zero modes;
    - the SU(2)_R pole is at 5.5/R (5.76/R with the gauge fields).
  - Over all 248 optimal contents the earliest pole is at 3.40–4.50/R (median 4.47) from matter alone. With the gauge
    fields it is at 3.52–4.74/R (median 4.72).
  - I3-02's content, by the same tower method, reaches its pole at 1.6–2.5/R.
  - So the content is less non-perturbative than I3-02's (b₀ = 52 against 480–7140; pole near 4/R against 2/R). It is
    still outside control at the KK scale.
- **Robustness against NGE's own uncertainty** [C, ref]. This test holds the content fixed (the secondary-objective
  content) and reverses NGE's U2 brackets: B-I-I at its upper end, the competitors at their lower ends.
  - B-I-I stays the minimum in 247/248 cases at ±100 % and in 241/248 at ±200 % (margins −4.17 to +697.6 |V₁|).
  - NGE's U1 resummed model keeps it in 247/248.
  - All 58 in-control cases survive ±200 %.
  - But those 58 cases (σ 2.14–2.94) are exactly where the least content needs β ≥ 68, mostly 116–128. The β ≈ 52
    contents exist only where NGE's one loop is out of control.
- **Left–right parity** [C, ref]. The record keeps it (H8 NOTE l.138).
  - The LR-symmetric programme is feasible in 248/248 cases, but its worst β is 104–128.
  - The content is (36̄,1,2) + (36,2,1), plus either 20 (1,3,3) or 11–20 each of (1,1,3) and (1,3,1).
  - The cap of 20 copies binds in at least 73 cases. So pairing doubles β₃.
- **How it works** [A; C, ref].
  - The fermion is R1-violating. The (36,1,2) has twist counts 54 (B-I-I), 0 (A-I-I), 48 (D-I-I) and 72 (A-I-ω). R1
    would give 36 in B-I-I. With Δ_F < 0, the extra twist lowers B-I-I below A-I-I and D-I-I.
  - Its doublet is fully twisted in A-I-ω or A-ω-I (iteration 3's doublet lemma), so it lowers that sector more.
  - The bosonic helpers are untwisted in every X-I-I sector and twisted wherever an SU(2) holonomy is ω. So they raise
    exactly the competitors the doublet favours.
- **What it corrects.** Iteration 3's lesson 2 said B-I-I needs "genuine fermions in R1-violating K-types with both
  SU(2)s non-trivial", and "That content makes the theory non-perturbative within the first KK interval".
  - The first clause is refuted. The (36,1,2) has SU(2)_L trivial, and the bosonic helpers compensate its doublet.
  - The second is softened (pole near 4/R rather than 2/R), not refuted.
- **Verdict: MODEL-BUILDING.**
  - First FAIL: C2. It is energy-based, failing S-ii, which the NG-V5† framing waives (as for I2-07 and I3-02).
  - Also fails:
    - C3: the content and its multiplicities are declared;
    - C5: the mechanism is generic Pati–Salam on L(3,1);
    - C11: one-loop poles at 3.4–4.7/R over the KK tower, and NGE's one loop is out of control in 190/248 cases.
  - **Unchecked:**
    - the carriers' self-consistency: the running moves g₄ over the KK levels, and the radion potential changes;
    - condensate-dependent masses of the added fields;
    - the parity anomaly of a single 7D Dirac fermion in a complex representation;
    - X28 (which functional governs the sectors).
  - **Base content.** NGE's base content keeps X_R as a dynamical bulk (4̄,1,2) scalar, which strict K2 excludes as an
    elementary field (SPEC K2; TCS Prop. S3). The strict-K2 check therefore covers the added content only, as for
    I3-02.
- **What it means.** The energetic route to W_B is one-loop model-building with declared content.
  - The content is lighter than iteration 3's, but still non-perturbative at the KK scale.
  - Where NGE's one loop is in control, the content is heavier.
  - It does not derive the bit: the content is chosen because it gives W_B.

(I4-03: §3, with O13.)

## 3. O13: the exchange-sign atlas

**What the record has** [R, G_o13_groundwork.txt].
- **The X precursor** (TJ D1; S5 block D), which strict K2 excludes as an elementary field, has five channels signed:
  - (1,1,3): r = 2, a window at both locks;
  - (15,1,1): r = 4/3, no window ("The (15,1,1) alone never aligns", TJ l.670; lock-dependent, since it needs
    α ≤ −β/4);
  - (10,1,3): r = 1/2;
  - (15,1,3) and (6,1,1): both anti-align.
- **The cone**, with the two current channels (TJ D2): CONE-NO-GO at γ = 0. An independent positive double trace is
  needed.
- **The linear arena H ∈ (10,1,3) ⊕ (6,1,1)**, which strict K2 admits:
  - only argued, never computed: the (1,1,3) "fixes charge but is colour-blind ... Colour needs an adjoint row split or
    D5" (MM l.37-40);
  - the 10 channel anti-aligns (MM);
  - the 126 channel is dead by a Fierz bound (X20);
  - "No record file computes a tree exchange on the elementary H". The 13 phase-neutral H quartics are organised by
    the channels of Sym²[(10,3) + (6,1)] (RA l.311-320).
- **The accidental U(8)** (P2 headline 2; TARGET l.71).
  - The U(8)-invariant quartics on Sym²(C⁸) are only the single and double traces.
  - "The U(8) orbit type (rank one vs spread) is set by a (the single-trace sign) alone." The six accidental flat
    directions at D5 "are exactly the product → entangled deformations" (P2 l.106-110).
  - So RA's κ sign is a U(8) statement. Its η sign, product against entangled inside the rank-one U(8) orbit, needs a
    term that breaks U(8) to PS.
- **"Orients"** in record usage (G B.7) means three things jointly: D5 is the fixed-norm minimum; the theory stays
  bounded along the SM ray; and the tachyons at D5 are lifted.

**Computed: the sign atlas** [C] (`o13_atlas_lib.py`, `o13_atlas.py`; run 4 passes 10/10).
- **Runs.**
  - Run 1 had the wrong sign in the conjugate representation's action and was stopped.
  - Run 2 lumped the 45 with the 45̄ and was stopped.
  - Run 3 passed 7/7, with the cone and charge tests only.
  - Run 4 adds the linear arena's two colour signs.
- **Channels.** Casimir decomposition of the pp space Sym²(arena) (666) and the ph space arena ⊗ arena* (1296):
  - pp: (1,1,1), (15,1,3), (20′,1,1)×2, (20′,1,5), (45,1,3)×2, (35,1,1), (35,1,5). This matches RA l.316-320.
  - ph: (1,1,1)×2, (1,1,3), (1,1,5), (15,1,1)×2, (15,1,3)×3, (15,1,5), (20′,1,1), (45,1,3), (45̄,1,3), (84,1,1),
    (84,1,3), (84,1,5).
  - The referee rebuilt both by other constructions [C, ref]: Schur–Weyl projectors for pp, and adjoint Casimirs
    inside the four (10,3)/(6,1) blocks for ph. Its projectors commute with finite PS elements.
  - Repeated channels are split into irreducible copies by highest-weight vectors grouped by weight. Rank-one
    couplings μ ∈ C^m are scanned (120 per channel).
  - Every channel is an admissible boson under strict K2 (c = +1).
  - The labels "35b" and "45b" in the logs are a tie-break artefact. A representation and its conjugate share Casimir
    and dimension, and SU4_TABLE lists (0,0,4) first.
- **The test.** Exchange of a heavy field gives −(|μ|²/M²) F_R, with F_R the channel norm. A channel **aligns in sign**
  on a direction at D5 if F_R/|H|⁴ has a strict local maximum along it. There are four tests:
  - the cone's six colour-triplet directions;
  - the linear arena's rank-two-T directions (RA's κ sign);
  - its sextet directions (RA's η sign);
  - the charge direction e_R e_R.
- **What the test covers.**
  - It is a sign test only. The record's "orients" also needs magnitude (below).
  - Only directions transverse to the PS orbit are used (G pitfall 14). The draft's check A6 asserted this rather than
    computing it. The referee computed it: the largest component along the orbit tangent and the radial direction is
    4e-16.
  - The table also gives the referee's exact Hessian on all 62 transverse directions [C, ref].
- **Control.** The ph (1,1,3) aligns the charge half and is blind on the κ directions: the record's "colour-blind"
  (check C1). It also aligns the η directions and the cone's colour directions.

| channel | F₀ = F/‖H‖⁴ at D5 | all 62 transverse (align / blind / anti) | cone colour | κ | η | charge |
|---|---|---|---|---|---|---|
| pp (35,1,5), the Cartan channel of Sym²(10,1,3) | 1 | 62/0/0 | aligns | aligns | aligns (exactly marginal in magnitude) | aligns |
| ph (15,1,3)×3, best coupling found | 0.25 | 62/0/0 for some coupling (best all-62 score +0.32) | aligns | aligns | aligns | aligns |
| ph (15,1,1)×2: the current K_c (one coupling) | 0.15 | 60/2/0 | aligns | aligns | aligns | blind |
| ph (15,1,5) | 0.083 | 48/0/14 | aligns | aligns | aligns | anti |
| ph (1,1,3) (TJ, MM) | 0.05 | 50/12/0 | aligns | blind | aligns | aligns |
| ph (1,1,5) | 0.017 | 30/30/2 | aligns | blind | aligns | anti |
| ph (1,1,1)×2, the (10,3) block | 0.033 | 12/50/0 | aligns | blind | aligns | blind |
| ph (84,1,1) | 0.13 | 48/2/12 | aligns | anti | aligns | blind |
| ph (84,1,3) | 0.20 | 32/0/30 | aligns | anti | aligns | aligns |
| ph (84,1,5) | 0.067 | 12/0/50 | anti | anti | aligns | anti |
| ph (45,1,3), (45̄,1,3) | 0 | 0/50/12 | anti | blind | anti | blind |
| ph (20′,1,1) | 0 | 0/62/0 | blind | blind | blind | blind |
| pp (20′,1,5) | 0 | 0/26/36 | blind | anti | blind | blind |
| pp (45,1,3)×2 | 0 | 0/14/48 | anti | blind | anti | blind |
| pp (15,1,3) | 0 | 0/56/6 | blind | blind | mixed | blind |
| pp (35,1,1) | 0 | 0/42/20 | blind | blind | blind | anti |
| pp (20′,1,1)×2 | 0 | 0/50/12 | blind | blind | blind | blind |
| pp (1,1,1) | 0 | 0/62/0 | blind | blind | blind | blind |

- **Notes on the table.**
  - **ph (20′,1,1).** The draft's "anti" (cone colour +6.7e-07, η +1.1e-05 in run 4) is a finite-difference artefact.
    The channel lives in the S–S block, so F = O(|S|⁴) and its Hessian at D5 vanishes on all 62 directions. The
    tolerance 1e-7 × scale let the t⁴ term divided by t² through.
  - **Best-coupling entries depend on the sample.** For the (15,1,3) family the best per-direction score was +1.10
    with the draft's 120 couplings and +1.316 with the referee's 400. It is +0.844 on the spans of the test directions,
    and +0.322 on all 62. The per-direction criterion is weaker than definiteness on a span, and much weaker than
    definiteness on all 62.
  - **The (15,1,1) row.** The draft's log held per-test maxima over different couplings. A single coupling aligns all
    three colour tests (the referee's +0.889, and the natural current), so the row stands.
  - **ph (1,1,1)×2.** It aligns cone colour and η for some couplings, through the singlet weighting of |Δ|² against
    |S|².
- **What the (35,1,5) is** [A; R; C, ref].
  - On pure points F_(35,5) = |H|⁴ exactly. This is Kostant's characterisation of the highest-weight orbit, which the
    record has: "the highest-weight orbit of (10,1,3): w wᵀ with w = c ⊗ r, which is the minimal orbit"
    (O_otherside l.123).
  - D5 is its global maximum. The draft's check C2 tested only F(D5) = 1. The referee checked 20 random pure points; the
    maxima over random and over entangled rank-one points are 0.329 and 0.766.
  - It is the PS-invariant analogue of S3-a's selection by J_2772 on the 126 (ITER_03 §3; the (35,1,5) sits in the
    2772). PS invariance evades the SO(6,4) unboundedness, but the term is declared.
- **Signs, summarised.** In sign, heavy tree exchange can orient the colour half on the strict-K2 linear arena.
  - The (35,1,5) alone, the (15,1,3) family with a suitable coupling, and the (15,1,1) current for colour only all
    align.
  - The ph channels are Fierz-related to the pp ones (G pitfall 9), so they are not independent levers.

**Computed: the magnitude** [C] (`o13_magnitude.py`, run 1, 3/3) and [C, ref] (LP and global minimisation).
- **Set-up.** Fix t = 1. The spectral single trace 2c₄q, an optional positive double trace γ and the exchange combine
  to v(H) = 2c₄q + γ − Σ κ_R F_R.
  - Alignment needs D5 to be the fixed-norm minimum, with its tachyons lifted.
  - Boundedness along the SM ray needs v(D5) > 0.
- **The (35,1,5) alone: no window at γ = 0.**
  - Alignment needs κ ≥ 2c₄ρ, with ρ = sup (1 − q)/(1 − F) = 3/2.
    - The representatives, the local curvature ratios at D5 and a global search give the same value.
    - The referee reproduced it as a generalised eigenvalue and by a global search with analytic gradients.
  - The binding competitors are the S-invertible decuplet, the rank-two colour T and the colour-rank-4 decuplet.
    Locally the binding directions are κ and charge (3/2 each). The cone's colour directions need 4/3; the sextet span
    needs exactly 1.
    - The draft's κ set had 6 directions against the atlas's 12. The off-diagonal ones also give 3/2.
  - Boundedness needs κ < 2c₄ + γ. So the tree-level EFT window needs a declared double trace γ > c₄, as RA Thm 10.2's
    λ_H supplies.
- **At γ = 0 no dynamics of the (35,1,5) channel lifts the quark-sextet tachyons** [A; C, ref].
  - F_(35,5) depends on H only through Δ, its (10,1,3) part. Along a pure sextet direction z it sees only a rescaling
    of the D5 ray: P_(35,5)((D5 + tz) ⊗ (D5 + tz)) = D5 ⊗ D5 for all 12 sextet directions and every t (9.6e-15).
  - Take any term W that depends on H only through Δ. That covers every function of the (35,5) channel, the full
    tree-level (35,1,5) theory with any self-couplings, and every ph channel of the Δ–Δ block. With
    V = −2c₂t + 2c₄q + γt² + W, the curvature along the normalised quark-sextet path z = (e_c ∧ e_d) ⊗ ε/2 is
    4s*(γs* − c₂) at the ray's stationary point s*, whatever W is.
    - At γ = 0 it is −4c₂s* < 0 for every W. With W = 0 it is RA prop:spectral-saddle's −2c₂ε²|Z|².
    - The referee integrated out a (35,1,5) of mass M, coupling μ and quartic λ exactly, at five parameter sets. The
      curvature matches 4s*(γs* − c₂) in each, and is negative in every case at γ = 0.
  - So the η sign of RA needs a term that sees S. Every channel built from Δ alone is exactly marginal on the sextet
    span: (35,1,5), (1,1,3), (1,1,5), (15,1,5), (84,1,1), (84,1,3), (84,1,5).
- **Other single sets** [C, ref; global LP by cutting planes over every copy and the K ≥ 0 couplings of the repeated ph
  channels]. Every LP is a relaxation, so an optimum ≥ 1 certifies that there is no window.

| channels | least Σ κ F₀ (units 2c₄; a window at γ = 0 iff < 1) | double trace needed |
|---|---|---|
| every channel | 7/8 | none (window) |
| the su(8) pieces (1,1,3) + (15,1,1) + (15,1,3), strict | 0.895 | none (window) |
| (35,1,5) alone | 3/2 | γ > c₄ |
| Test J's pair (1,1,3) + (15,1,1) | 5/4 | γ > c₄/2 |
| (15,1,3) family alone | ≥ 3.75 | γ > 5.5 c₄ |
| (15,1,3) family + (35,1,5) | ≥ 1.18 | γ > 0.36 c₄ |

- TJ D2 is reproduced on the cone's colour span [C, ref]: ρ_eff is exactly 1 for the (1,1,3) (marginal at γ = 0) and
  3/2 for the (15,1,1) current.

**The su(8)-current window at γ = 0** [C, ref; A; C].
- **What the 7/8 optimum is.** It is the exchange of the whole traceless part of G = HH† [A; C, ref; C, `o13_tilt_check`
  T1].
  - Under SU(4) × SU(2)_R that part is the su(8) adjoint, 63 = (15,1,1) + (1,1,3) + (15,1,3), and |G₀|² = q − t²/8.
  - With one coupling c the exchange is −c(q − t²/8). That is a U(8)-invariant negative single trace plus a positive
    double trace, both supplied by the exchange: "the exchange of an adjoint has the Li sign automatically" (TJ D1,
    l.194).
  - The window is b < c < 8b/7 with b = 2c₄, about 14 % wide. It lies in RS prop:shapes' Li regime: the induced
    double trace, c/8, exceeds the net negative single trace, c − b.
  - At this U(8) point the minimum is the whole rank-one U(8) orbit. Product (D5) and entangled rank-one points are
    degenerate: the six accidental flat directions of P2.
- **What lifts the degeneracy** [A; C, `o13_tilt_check.py` run 1, 5/5].
  - Let the three fields couple with c₁, c₃ and c₁₃ to the (15,1,1), (1,1,3) and (15,1,3) parts of G. Take a rank-one
    point H = hhᵀ with |h| = 1 and Schmidt values (x, y), and write δ = x²y².
    - |G_(15,1)|² = (3/4 − 2δ)/2, |G_(1,3)|² = (1/2 − 2δ)/4 and |G_(15,3)|² = 3/8 + (3/2)δ.
    - The sextet norm is ‖S‖² = ‖P_(6,1,1)H‖² = δ.
  - So on the rank-one orbit the exchange is a constant plus η_eff‖S‖², with η_eff = c₁ + c₃/2 − (3/2)c₁₃. This is
    RA's η, carried by the couplings.
  - Global minimisation at c = 1.07 × 2c₄ with couplings c(1 + e, 1 + e, 1 − e), e = ±0.005 and ±0.02, 40 starts each:
    - every global minimum lies on D5's orbit for η_eff > 0;
    - every one lies at the maximally entangled point (δ = 1/4) for η_eff < 0;
    - all are at the predicted depths −c₂²/v.
  - If the two fibre-algebra currents share one coupling c_curr, then η_eff = (3/2)(c_curr − c₁₃) [A]. D5 is selected
    if and only if the currents couple more strongly than the (15,1,3).
- **The referee's strict windows** [C, ref]. Both have every global minimum on D5's orbit, and a Hessian at D5 that is
  positive semi-definite with exactly 9 zero modes, the broken PS generators.
  - (a) With a small (35,1,5) at c = 1.07 × 2c₄ and ε = 0.05: 200 of 200 starts. The depth is −72.727 = −c₂²/Q(D5).
  - (b) Without any (35,1,5), unequal su(8) couplings at cost 0.895: 300 of 300 starts. The depth is −9.5236, and the
    smallest positive Hessian eigenvalue is 0.433.
    - The couplings, in units of 2c₄ on |G_R|², are about 1.08 (1,1,3), 1.00 (15,1,1) and 0.995 (15,1,3).
    - The (15,1,3) copy is slightly tilted from HH†'s: components |(0.787, 0.437, 0.437)| against
      (0.775, 0.447, 0.447).
    - With these couplings η_eff ≈ +0.05 > 0 [A].
- **The cone** [C, ref; A].
  - On composite(X), G = XX† ⊗ XᵀX̄. That gives |G_(15,1)|² = (3/4 − 2δ)/2 and |G_(1,3)|² = (1/2 − 2δ)/4, which are
    TJ's |C₀|²/2 and |B₀|²/4, and |G_(15,3)|² = 3/8 − (5/2)δ + 4δ².
  - With the spectral single trace b(1 − 2δ)²:
    - the (15,1,3) piece alone has the cone window 2b < c < 8b/3 at γ = 0;
    - the whole su(8) adjoint has b < c < 8b/7.
  - So TJ D2's CONE-NO-GO ("the two conditions are incompatible", l.231) is specific to the two current channels.
    Propagating that scope to the record is for a later turn; it is not done here.
- **What the fields are** [R; A].
  - The (15,1,1) and (1,1,3) carry the representations of the compact part of the fibre-algebra adjoint. In TJ J.3
    (EXTENSION), "the multiplet is the compact part of the fibre-algebra adjoint, whose couplings cannot be
    SO(6,4)-invariant and are therefore free". They are the record's admissible declared extensions
    (RS prop:spinps-fields; SPEC l.150-151).
  - The (15,1,3) is outside the fibre algebra: it sits in the 210 = Λ⁴ of the fibre vector.
  - The su(8) itself is the algebra of the arena's C⁸, the right-handed half of the 16 (RA's Majorana block), whose
    accidental U(8) the spectral single trace already has.

**Verdict on O13: MODEL-BUILDING.**
- **The kill condition is not met, in magnitude as well.** ITER_01's kill was "no admissible field orients the colour
  half".
  - A strict tree-level EFT window at γ = 0 on the strict-K2 linear arena exists. It uses three declared heavy bosons,
    (15,1,1) + (1,1,3) + (15,1,3), coupled to the su(8)-adjoint parts of HH† with couplings near 2c₄. No declared
    double trace is needed.
  - The single-set failures are the (35,1,5) (exactly, at γ = 0) and Test J's pair.
- **C3: the input count does not fall.**
  - The fields and couplings are declared. "A positive result is still MODEL-BUILDING (a declared heavy field) unless
    the bundle supplies the field" (ITER_01).
  - The bit is relocated into the sign of η_eff, a U(8)-breaking combination of couplings. That meets TARGET's
    requirement, "break the accidental U(8)", by declaration.
  - The window's magnitude is tuned: about 14 % wide at the U(8) point.
- **C5: generic** [I]. The fields are PS representations with free couplings, and they sit in compact so(6) ⊕ so(4)
  and the 210 just as they do inside SO(10). Generic left–right Pati–Salam with the same fields gives the same answer,
  and the (6,4) sign does not enter.
- **Door.** H13: a bosonic tree-level term that the fermions do not induce.
  - The U(8)-breaking tilt is a non-gauge interaction that breaks U(8). So it also drops H17's clause "every
    interaction apart from the gauge couplings is U(8)-invariant" (BP l.209-210; F_record_check_iter04.txt l.409-410).

### I4-03, screened with O13

- **Record** [R]. Not in the record as stated: there is no ³He, paramagnon or feedback item. Its spin channel is Test
  J's (1,1,3) current channel (X11; BS l.159-161).
- **What O13 says about it.**
  - In magnitude, the γ = 0 window comes only from particle–hole current channels: the su(8) adjoint of HH†. The
    (35,1,5) pairing channel alone has none.
  - The spin-fluctuation analogue, ph (1,1,3), is one of the three pieces. Alone it is blind on κ, and with Test J's
    (15,1,1) it still needs γ > c₄/2.
  - So the card's analogy points to the right channel type [I]. But the tree-level window needs all three su(8)
    pieces, with couplings tuned within about 14 % and a declared sign of η_eff.
- **Not tested.** O13's tree-level atlas does not test the card's distinctive part: a near-critical mediator, a
  condensate-dependent propagator, a channel generated by the fermions.
- **The record's expectation runs against it:**
  - fermion-generated strong coupling gives Pauli democracy, the spread vacuum (MM SYN l.194, l.196);
  - non-perturbative effects are expected to have the wrong sign (X57, O8).
- **Verdict: MODEL-BUILDING.** First FAIL: C3. The near-critical channel must be supplied, and the record has no
  source: "The fields {g, C2, C3, C4} contain no physical (1,1,3) scalar" (SYN l.51). C2 is at risk, not failed.

## 4. The cards, with verdicts

| ID | idea | door / lever | first FAIL | also fails | verdict |
|---|---|---|---|---|---|
| I4-01 | unitarity ("unbroken gauge group compact") on the 126's shape-blind manifold | none dropped (H0a, H2) / the (6,4) sign | C2″ (insufficient literally and in P3's sequence; selects against D5 when the 126 alone breaks gauged SO(6,4)) | C8 (NG-G3) | CLOSED-NEW |
| I4-02 | the index-character sector weight T_I | H22† / p = (6,2,2) | C3 (the global S± orientation is a declared binary datum: B-I-I against the A pair) | C5 | REFORMULATION (of DN §1.1's fact) |
| I4-03 | ³He-A feedback: a near-critical particle–hole channel orients the product orbit | H13 (and H17) / none | C3 (the channel must be supplied; no source) | C2 at risk (record expects democracy) | MODEL-BUILDING |
| I4-04 | the least non-perturbative bulk content that selects W_B energetically | H22† kept (NG-V5†) / strict K2's statistics | C2 (energy-based; S-ii) | C3, C5, C11 (poles at 3.4–4.7/R over the KK tower; NGE's one loop out of control in 190/248) | MODEL-BUILDING (feasible at one loop; non-perturbative at the KK scale) |
| O13 | the exchange atlas on the linear arena and the cone | H13 (and H17's U(8) clause) / declared heavy fields | C3 (declared fields; the bit relocated into the sign of η_eff) | C5 | MODEL-BUILDING (kill not met, in magnitude: the su(8)-current window at γ = 0) |

## 5. Lessons

1. **Heavy tree exchange can orient the vacuum bit on the strict-K2 linear arena at γ = 0, but only by relocating it.**
   - The su(8)-adjoint parts of HH† are the fibre-algebra currents (15,1,1) and (1,1,3), plus a (15,1,3) from the 210.
     Exchanged with equal couplings they give −c(q − t²/8): the single-trace (κ) sign plus a positive double trace,
     with a window about 14 % wide.
   - Their U(8)-breaking combination η_eff = c₁ + c₃/2 − (3/2)c₁₃ is RA's η. Its sign picks D5's orbit or the
     maximally entangled point. The vacuum bit becomes the sign of a declared combination of couplings.
   - Single channels fail in magnitude. The (35,1,5) alone needs γ > c₄, and at γ = 0 no dynamics of that channel
     lifts the quark-sextet tachyons (exact). Test J's pair needs γ > c₄/2.
   - The sign atlas alone overstated what single channels do. Magnitude decides.
   - The record's "Colour needs an adjoint row split or D5" (MM) was an argument, never a computation. On H, the window
     needs the (15,1,3) as well as the two currents.
2. **The energetic route to W_B needs lighter content than iteration 3 found, but stays non-perturbative at the KK
   scale.**
   - One exotic bulk fermion ((36,1,2) or (36,2,1)) plus 4–12 SU(2)-charged bulk scalars selects W_B at NGE's carriers
     by 3 |V₁| in all 248 cases, with level-0 β 52–128.
   - Over the KK tower its couplings reach a one-loop pole at 3.4–4.7/R. Iteration 3's content reached one at 1.6–2.5/R.
   - In the 58 cases where NGE's one loop is in control, the content needs β ≥ 68.
   - Iteration 3's lesson 2 is corrected only in its clause "both SU(2)s non-trivial".
3. **NGE's R1 defect δ (NGE §2.4) is made of its uncontrolled terms.** δ < 0 in 242 of 248 cases. R1-obeying content
   can open only δ-sized windows (an identity), so X32 stands within NGE's uncertainty.
4. **The fibre group's principles do not uniformly work against D5.** Unitarity excludes D5 when the 126 alone breaks a
   gauged SO(6,4), because su(3,2) is non-compact; in P3's own sequence (54′ then 126) the rule is vacuous. Michel's
   isotropy under SO(6,4) favours D5 (I2-03).
5. **An index-theoretic sector weight needs a declared orientation.** T_I picks B-I-I or the A-I-ω, A-ω-I pair according
   to the global S± orientation. The relative signs are fixed, so the orientation is one declared bit.
6. **Hygiene.**
   - A conjugate-representation sign and a conjugate-pair lumping were each caught before any result was used (atlas
     runs 1 and 2). A pole formula overflowed (I4-04 run 2). Every log is kept.
   - The record check's prediction that I4-04 was infeasible was refuted by computation. It had left out the bosonic
     helpers.
   - Three of the draft's conclusions rested on partial evidence, and the referee's recomputations caught all three:
     - I4-04's summaries came from the eight most frequent contents printed (47 of 248 cases);
     - its perturbativity came from the first KK level only;
     - O13's magnitude was computed for one channel and then generalised to all.
   - Two checks were weaker than their labels: A6 (asserted, not computed) and C2 (F(D5) = 1 only).
   - A finite-difference tolerance let a t⁴ term through (ph (20′,1,1), exactly blind).
   - The scripts were not edited after their runs; the corrections are in this text and the referee's checks.

## 6. Seeds for iteration 5

| seed | question | cost | kill condition |
|---|---|---|---|
| S5-a′ | The su(8)-current window. (i) The feasible region of (c_(1,1,3), c_(15,1,1), c_(15,1,3)) and its width, which is the tuning. (ii) Beyond the tree-level EFT, with the heavy fields' own quartics. (iii) Loop stability. (iv) The LR completion: (15,1,1) + (1,3,1) + (15,3,1) on the left block, with Test LR's one-sidedness condition. | a day | no window survives the full tree level, or its width is below a few per cent |
| S5-b | Does the bundle supply a (15,1,3) that couples as strongly as the fibre-algebra currents, and a reason for the sign of η_eff? With one current coupling, η_eff = (3/2)(c_curr − c_(15,1,3)). Candidates: KK harmonics on N in the 210, the fibre's tensor fields, or a larger current algebra on the 16 that contains both the 45 and the 210 (u(16) = 1 + 45 + 210). | hours (group theory) | no natural source, or the sign of η_eff stays free |
| O14 | CSDR over N; KK content beyond C₃ | days | unchanged |

- **Retired:** S5-a (the (35,1,5) beyond the tree-level EFT). The referee answered it: at γ = 0 no dynamics of that
  channel lifts the quark-sextet tachyons (exact).
- **Not recommended: S5-c** (I4-04's content at the carriers). Perturbativity over the KK tower fails first, as it did
  for S4-a. It would in any case complete a declared-content model.
- S5-a′ and S5-b continue O13's one positive line. Both stay model-building unless S5-b finds a natural source that
  also fixes the sign of η_eff.

## 7. Referee and dispositions

Referee: `working/referee_iter04.txt` (17 Oct). Scripts and logs are in `working/referee_iter04_checks/`.
- It recomputed every number by other methods: Schur–Weyl and block projectors in a randomly rotated basis, exact
  Hessians on the 62-dimensional normal space, LPs over channel combinations, direct global minimisation, Weyl-character
  twist counts and proved integer-program optima.
- It found 5 MUST-FIX, 8 SHOULD-FIX and 10 MINOR items. All were accepted.
- One check was added after it: `o13_tilt_check.py`, run 1, 5/5 (§3).

| item | disposition |
|---|---|
| M1, "orients" is a sign test | Accepted. The atlas columns are now sign tests, and the record's three-part "orients" is stated (§3). The (35,1,5)'s exact γ = 0 statement is added: no dynamics of that channel lifts the quark-sextet tachyons (curvature 4s*(γs* − c₂)). The draft's "for both of RA's signs" and lesson 1's first bullet are replaced. S5-a is retired. |
| M2, combinations | Accepted. The LP table and the su(8)-current window at γ = 0 are reported (§3), with TJ D1's "Li sign automatically" and the cone result. The kill condition is restated as "not met, in magnitude as well". The verdict stays MODEL-BUILDING (C3, C5). TJ D2's scope is noted for a later record turn, not propagated. Added after the referee: the degeneracy is lifted by the sign of η_eff = c₁ + c₃/2 − (3/2)c₁₃ (`o13_tilt_check.py`). |
| M3, perturbativity over the tower | Accepted. The tower estimate (3.4–4.7/R) replaces the first-level formula. C11 is added to I4-04. Lesson 2 now reads "less non-perturbative than I3-02, still outside control at the KK scale". S5-c is not recommended. |
| M4, extrapolated summaries | Accepted. The full distribution over 248 cases, the 78 proved cases (β 54.7–128), the secondary objective (4–12 scalars) and the fermion parts are reported. "9–20 scalars", "β 52 (53.3)" and "166–196/R" are dropped as general statements. |
| M5, robustness | Accepted. NGE's control flag (58 in control, 190 OUT-OF-CONTROL) and the reversed-bracket test (241/248 at ±200 %, U1 247/248) replace the U2 sentence. The in-control windows need the heavier content. |
| S1, I4-01's scope | Accepted. P3's own sequence (vacuous) is added, and "What it shows" and lesson 4 are scoped to the 126 alone breaking gauged SO(6,4). "Consistently ... wherever" is dropped, with I2-03 as the opposite case. Colour rank 2 with null S is listed as undetermined. The verdict is unaffected. |
| S2, the fibre's fields | Accepted. The (15,1,1) and (1,1,3) are fibre-algebra currents (TJ J.3, EXTENSION); only the (15,1,3) is outside, in the 210. S5-b now points at the (15,1,3) and the couplings. |
| S3, best couplings | Accepted. The sample dependence, the span and all-62 results, and the (15,1,3)'s magnitude are stated. |
| S4, NGE §2.4 | Accepted. NGE §2.4 is cited for δ. "X32 stands within NGE's uncertainty" replaces the draft's wording. K8 is tagged [A]. |
| S5, I3-02's lesson 2 | Accepted. The refuted clause is named. The LR numbers and the parity anomaly are added to I4-04, with the base-content caveat. |
| S6, the (35,1,5)'s precedents | Accepted. The property is tagged [A], with O_otherside l.123 and ITER_03 S3-a cited, and the J_2772 analogy stated. |
| S7, I4-03's "cleanest channel" | Accepted. Rewritten: in magnitude the window comes from ph current channels. The verdict is unaffected. |
| S8, seeds | Accepted. S5-a is retired, S5-a′ added, S5-b re-pointed and S5-c not recommended. |
| m1, ph (20′,1,1) | Accepted. Now blind (exactly), with the reason. |
| m2, check A6 | Accepted. Noted as asserted; the referee's N2 computes it. The script is not edited after the run. |
| m3, check C2 | Accepted. The global statement is [A], with the referee's random-point check. |
| m4, table omissions | Accepted. ph (1,1,1)×2, pp (1,1,1) and pp (15,1,3) are added, and every row now carries its full entries. |
| m5, "35b"/"45b" labels | Accepted. Explained once (§3). |
| m6, the κ set in o13_magnitude | Accepted. Noted; it gives the same 3/2. |
| m7, "toward a hypercharge-breaking vacuum" | Accepted. Now "toward the compact-stabiliser competitors". |
| m8, I4-02's first FAIL | Accepted. First FAIL is now C3 (a declared orientation), with the C2′ reading noted. "Arbitrary chamber" is corrected: only the global orientation is free. |
| m9, I4-01's C8 | Accepted. The reason for C8 over C1 is stated. |
| m10, hygiene | Accepted. Lesson 6 now lists the conclusions read off partial evidence. |
