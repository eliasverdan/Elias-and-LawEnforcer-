# Type 0′ Pati–Salam brane kill test (12 Oct 2026)

*A structural kill test, time-boxed to about a day. It was run on the user's instruction "run the type 0′ test" (12 Oct), which
followed the global-form screen of 11 Oct (`../k2_uv_screen_2026-10-11/NOTE.md`, §6 and §8). Sections 0 and 1 were
written before any search was run. Before writing them I had done three things:
- read the model-building rules of Blumenhagen–Körs–Lüst hep-th/0202024 (BKL);
- checked by hand that their tadpoles and Table 3 follow from their wrapping numbers;
- checked by hand that the open-string mass formula of §1 reproduces two entries of their Table 4.

Scripts and their `*_run1_output.txt` logs sit next to this note. Nothing here edits a paper, canon/, START_HERE.md or
PAPERS.md, and nothing is committed.*

Tags:
- **[C]** computed here; the script is named.
- **[A]** short algebra done here.
- **[R]** from a committed record.
- **[L]** literature.
- **[I]** inference.

## 0. The question

**KILL TEST.** Take a tachyon-free type 0′ orientifold: type 0A on T⁶ = (T²)³ with Ω′R, where Ω′ = Ω(−1)^{F_R},
carrying intersecting D6-branes. Can it realise a three-family U(4)_a × U(2)_b × U(2)_c Pati–Salam model that
satisfies all of the following?
- It carries the bundle's global form in the K2′ sense of the screen.
- It has a (4̄,1,2) Higgs that can break PS → SM.
- It has a bidoublet Higgs.
- It has g_L = g_R.
- It is free of open-string and closed-string tachyons at some point in moduli space.

**Why this case.** The screen found that type 0′ is the one string class in which the bundle's global form, in the
form (−1)^F = c·h, coexists with a PS-breaking boson. That boson is the (4̄,1,2) from a same-type a–c intersection,
and it has h = −1. No type 0′ Pati–Salam model has been built.

**Rules used** [L: BKL §§2–5].
- **Wrapping numbers and tori.**
  - Each stack x wraps (n_x^I, m̄_x^I) on torus I, with m̄ = m + b_I n.
  - b_I = 0 is a rectangular torus and b_I = ½ a tilted one, where m̄ is a half-integer exactly when n is odd.
  - Each (n, m) pair is coprime.
- **Images.** The image x′ wraps (n_x^I, −m̄_x^I). D-branes and their D′ images carry one U(N_x).
- **Tadpoles** (BKL eq. 22):
  - Σ_x N_x Πn_x = 32;
  - Σ N_x Πm̄_x = 0;
  - Σ N_x n n m̄ = 0, for each of the three placements of m̄;
  - Σ N_x n m̄ m̄ = 0, for each of the three placements of n.
- **Intersection numbers** (BKL eq. 27):
  - I_xy = Π_I (n_y m̄_x − n_x m̄_y);
  - I_xy′ = Π_I (n_y m̄_x + n_x m̄_y);
  - I_xx′ = Π_I (2 n_x m̄_x);
  - I^R_xx′ = Π_I (2 m̄_x).
- **Fermions** (BKL Table 1). Fermions arise only at x–y′ and x–x′ intersections:
  - I_xy′ copies of (N_x, N_y)_L, or the conjugate when I_xy′ is negative;
  - I^R_xx′ copies of the antisymmetric A_x;
  - ½(I_xx′ − I^R_xx′) copies of A_x ⊕ S_x.
- **Bosons.** These arise only at same-type x–y intersections: complex scalars in (N_x, N̄_y). They never come in
  symmetric or antisymmetric representations.
- **Global form.** (−1)^F = Π_x exp(iπQ_x/2) on every open string [screen §6, via LIT_B]. So for Pati–Salam,
  (−1)^F = c·h with h = exp(iπ(−Q_a + Q_b + Q_c + Σ_d Q_d)/2).

**Grades.** Each criterion is applied to every configuration in the search range (§1). A configuration passes only if
it meets all of them.
- **P1 (tadpoles and families).**
  - The tadpoles cancel.
  - I_ab′ = 3 and I_ac′ = −3 (fixing the overall image convention).
  - There are no symmetric U(4) fermions: I_aa′ = I^R_aa′.

  [A] With P1 the rest of the exotic fermion spectrum is vector-like under the SM after PS → SM:
  - the net SU(4)-charged exotics vanish, by the U(4) anomaly that tadpoles guarantee;
  - (1,2,2) fermions give (1,2)_{±1/2} pairs;
  - (1,2,1) and (1,1,2) fermions have Y = 0 or ±½ pairs;
  - S_b and S_c are real.
- **P1b (global SU(2) anomalies).** The total numbers of SU(2)_L doublets and of SU(2)_R doublets are even.
- **P2 (Higgs sectors).** PS → SM breaking runs through the h = −1 (4̄,1,2) of the a–c sector, by condensation,
  i.e. brane recombination. P2 holds if that boson can be made massless within the closure of the region where P4 and
  P5 hold:
  - either a ∥ c on some torus, so that separating them tunes the mass;
  - or the minimum of E₀(a,c) over the feasible grid is ≤ 0.01.

  The b–c bidoublet sector is checked the same way and reported. Electroweak-scale tuning is out of scope.
  *(Refined before any search was run: the first draft only asked that the sectors exist. Open strings between any
  two stacks always exist, so that was vacuous.)*
- **P3 (g_L = g_R).** Vol(Π_b) = Vol(Π_c) at every point of moduli space, i.e. |n_b^I| = |n_c^I| and
  |m̄_b^I| = |m̄_c^I| on each torus. This is the geometric form of left–right parity. Equal volumes at one special
  point only would be a weaker variant; it is not searched.
- **P4 (open-string tachyons).** There is a point u = (u₁, u₂, u₃), with u_I = R₁^I/R₂^I (BKL's U₂^I), at which every
  same-type pair x ≠ y that intersects on all three tori (I_xy ≠ 0) has E₀ ≥ 0, where
  E₀ = min{½(−x₁+x₂+x₃), ½(x₁−x₂+x₃), ½(x₁+x₂−x₃), 1 − ½(x₁+x₂+x₃)}.
  - Here x_I = |ϑ_I|, with ϑ_I = (φ_y − φ_x)/π reduced to (−1, 1], and φ = atan2(m̄, n u_I).
  - This is the standard lightest-NS-state formula for same-type branes at angles. It reproduces BKL Table 4 (§1, C1).
  - Pairs that are parallel on some torus can be separated, so they are not tachyonic and are not constrained.
- **P5 (closed-string tachyons)** [A; derived here, not in BKL]. The KK and winding modes of the type 0A bulk tachyon
  that Ω′R does not fix survive as T_p − T_{Rp}.
  - Rectangular torus: the lightest are p_y = 1/R₂ and w_x = R₁, so tachyon-freedom needs R₂ ≤ 1/√2 and R₁ ≥ √2
    (α′ = 1), i.e. **u ≥ 2**.
  - Tilted torus: |p|² = 1/(4R₁²) + 1/R₂² and |w|² = R₁² + R₂²/4, so tachyon-freedom needs
    **u ≥ 1 + √3/2 ≈ 1.866 or u ≤ 1 − √3/2 ≈ 0.134**.
  - These windows are necessary, not sufficient. A pass therefore also needs the radii to be chosen inside them,
    which is always possible once u is in the window.
- **P6 (global form)** [reported, not a criterion]. The h-value of every state class. The families and the bidoublet
  should have h = +1, and the (4̄,1,2) Higgs h = −1. This follows from P1–P2, and is listed for the record.

**Verdicts.**
- **PASS-CANDIDATE:** an explicit configuration (lattice, wrapping numbers, hidden stacks, moduli point) that meets
  P1–P5.
- **KILLED-BY-Pn (within range):** no configuration in the search range passes Pn. The counts at each stage are given.
- **SEARCH-LIMITED:** survivors exist up to some stage, but a later stage was truncated.
- **Variant V-noP5** (reported; it does not change the verdict): the same search with P5 dropped. Its purpose is to
  show whether my closed-string condition is what decides.

**Expectation, written before computing.**
- P1–P3 survive: 90 %. Non-supersymmetric tadpoles are easy to satisfy.
- P4 survives without P5: 60 %.
- P4 and P5 together: 30 %. The closed windows push u large, which makes the branes nearly parallel to the O-plane.
- Overall PASS-CANDIDATE: 25 %.

## 1. Method

**Controls** [C: `t0p_controls.py`].
- **C0.** BKL's model (§5 of hep-th/0202024; b = ½ on all tori; stacks
  (3; (2,0)(1,−½)(4,1)), (2; (1,½)(1,3/2)(1,½)), (2; (1,−½)(1,3/2)(1,½)), (1; (2,0)(1,7/2)(1,−½)),
  (1; (2,0)(1,−½)(1,−7/2))):
  - all eight tadpoles vanish;
  - the chiral spectrum reproduces their Table 3, every multiplicity 3, U(1) charges included;
  - the U(N) "formal cubic anomaly" (BKL eq. 28) vanishes for every stack, U(1) and U(2) included.
- **C1.** At BKL's U₂ = (0.086, 1.045, 0.486), the P4 formula reproduces their Table 4 to ±0.01:
  (12) 0.05, (13) 0.05, (24) 0.02, (34) 0.02, (25) 0.09, (35) 0.09.
- **C2.** The P5 windows applied to BKL's point (reported).
- **C3.** Anomaly identities hold on random tadpole-free configurations from the search (a code check).

**Search** [C: `t0p_search.py`].
- **Range.** Per torus, |n| ≤ 3 and |m̄| ≤ 3, coprime (n, m). Cycles are taken up to orientation-preserving sign flips
  of pairs of tori. Lattice classes are (0,0,0), (0,0,½), (0,½,½) and (½,½,½); the other assignments are torus
  permutations of these.
- **Stage A** (visible stacks, exact).
  - Enumerate a with no symmetric fermions.
  - For each a, find every b with I_ab′ = 3 and every c with I_ac′ = −3 such that |n_c| = |n_b| and |m̄_c| = |m̄_b| on
    each torus (P3).
  - Record the visible tadpole contribution and the remainder.
- **Stage B** (hidden stacks, exact).
  - Solve remainder = Σ_d N_d v_d with at most two general hidden stacks (N_d ≤ 8, same wrapping range) plus at most
    one filler stack (m̄ = 0 on every torus; N_f ≤ 32).
  - Keep up to 50 hidden solutions per visible triple, simplest first.
  - Check P1b, then P2.
- **Stage C** (moduli).
  - For each surviving configuration, scan u on a grid of 48 log-spaced points per torus inside the P5 windows:
    rectangular [2, 60]; tilted [1.866, 60] ∪ [1/60, 0.134].
  - Look for a point where P4 holds for every same-type pair: visible, hidden and filler.
  - Variant V-noP5 scans [1/60, 60] on every torus.
  - A grid miss is reported together with the smallest violation found, so a near-miss is visible.
- **If a candidate passes:**
  - report its spectrum and the P6 h-table;
  - compute which U(1) combinations stay massless (BKL eq. 34 couplings);
  - check whether h lies in an unbroken continuous or discrete gauge subgroup.

  This stage-2 check is reported only; it does not change the verdict.

**Deviation (12 Oct, after timing stage A on samples, before any stage B or C run).**
- **Why.** Stage A gives 1.75 × 10⁶ visible triples; the torus-permutation reduction keeps about a quarter. In samples
  of 40 U(4) stacks, stage A' kept 98 % of triples in the tilted class and 54 % in the rectangular class. A full
  two-stack hidden search on ~10⁵ survivors per class would take days, beyond the time box.
- **Tiers in stage B.**
  - **Tier 1** covers every stage-A' survivor: no hidden stack, one general stack, one filler, or one general stack
    plus one filler.
  - **Tier 2** (two general stacks, with or without a filler) runs only on a random sample of 3000 survivors per class
    and per mode (seed 20261012), and only if tier 1 finds no candidate in that class and mode.
- **Consequence for the verdict.** A KILLED verdict can then only read "KILLED within tier 1, tier-2 sample clean",
  which the verdict labels as SEARCH-LIMITED for tier 2.
- **Unchanged.** The grid, the windows, the criteria and the grades.

**Second deviation (12 Oct, after timing tier 2 on a 200-triple smoke sample, before run 1).**
- **Smoke sample.** Class (½,½,½), closed windows, the first 15 U(4) stacks (not run 1, and not counted in the
  verdict).
  - Tier 1 gave 408 hidden options out of 3000 triples. None survived full P4: in 404 of them the filler made b–f and
    c–f tachyonic everywhere on the grid.
  - Tier 2 ran at about 2.5 s per triple. It found 32 triples that pass P1–P5 on the grid out of 200 tried, 103 of which
    had a two-stack hidden solution.
- **Change.** The tier-2 sample is cut from 3000 to 1000 triples per class and mode, with the same seed, to keep run 1
  within a few hours.
- **Also before run 1:** tier 2 now uses an exact vectorised membership test (a hash, then an exact comparison). It
  was checked against the slow loop on 5 triples, with identical pair sets.

**Post-hoc variant V-noBB (12 Oct, decided after run 1 and before run 2).**
- **What run 1 showed.** Every candidate inspected in stage 2 is a brane–antibrane construction:
  - c is b with the orientation of one torus reversed, i.e. c = −b as a 3-cycle;
  - the hidden sector holds an anti-U(4), d = −a, plus filler branes along the O6-plane;
  - the families and tadpoles then cancel automatically.
- **Why that matters.** The pre-registered P4 counts parallel sectors as separable. Brane–antibrane pairs nevertheless
  attract and annihilate, so these candidates are dynamically unstable.
- **The variant.** Exclude every configuration in which two same-type stacks are anti-parallel 3-cycles (y = −x):
  - in stage A: b = −a, c = −a and c = −b;
  - in the hidden options: any d = −x.
- **Run 2.** Everything else (code, grid, tiers) is as in run 1.
- **Status.** Reported as a variant. The pre-registered verdict comes from run 1.

## 2. Results

**Verdict, up front.**
- **Pre-registered (run 1): PASS-CANDIDATE.**
- **The post-hoc variant V-noBB, which excludes brane–antibrane pairs (run 2), also gives PASS-CANDIDATE.**
- The type 0′ route is **not killed** at this level. There are tachyon-free three-family Pati–Salam configurations that
  carry the bundle's global form as K2′ and have an admissible PS → SM Higgs. In the best of them, g₄ = g_L can be
  reached at the string scale.
- They do not yet supply numbers (§2.5).

### 2.1 Controls [C: `t0p_controls.py`, run 1]

- **C0 PASS.** BKL's model has all eight tadpoles zero. Its chiral spectrum equals their Table 3, U(1) charges
  included. BKL eq. (28) vanishes for all five stacks.
- **C1 PASS.** All six Table 4 entries are reproduced: (12) 0.0504, (13) 0.0504, (24) 0.0190, (34) 0.0190,
  (25) 0.0918, (35) 0.0918.
- **C2.** At BKL's U₂ = (0.086, 1.045, 0.486), the P5 windows hold on torus 1 but fail on tori 2 and 3. Even with the
  best choice of area, the lightest surviving closed-tachyon mode there has α′M² = −0.72 and −1.00.
  - **Side result [A]:** if P5 is right, BKL's published point carries closed-string Kaluza–Klein and winding tachyons.
    BKL do not analyse the closed sector after compactification.
- **C3 PASS.** The helpers are exact: canonical forms, the vectorised I_xy′, and integer intersection factors on all
  four lattice classes.

### 2.2 Run 1, as pre-registered [C: `t0p_search.py --run 1`, 12 Oct 12:03–12:36; log `t0p_search_run1_output.txt`]

| lattice class 2b | stage A triples (reduced) | A′ closed | A′ V-noP5 | tier 1, closed: hidden → parity → full P4 → P2 | tier 1, V-noP5 |
|---|---|---|---|---|---|
| (0,0,0) | 627,720 (140,104) | 55,126 | 138,352 | 3,315 → 3,315 → 603 → ≥500 | 1,525 → 1,525 → 506 → ≥500 |
| (0,0,1) | 480,932 (265,612) | 166,344 | 263,268 | 2,322 → 2,328 → 835 → ≥500 | 1,162 → 1,162 → 516 → ≥500 |
| (0,1,1) | 365,040 (199,212) | 165,828 | 197,556 | 1,402 → 1,409 → 595 → ≥500 | 1,167 → 1,167 → 516 → ≥500 |
| (1,1,1) | 274,176 (58,896) | 54,884 | 58,296 | 1,235 → 1,235 → 549 → ≥500 | 1,100 → 1,100 → 516 → ≥500 |

- In every class and mode the loop stopped at the 500-candidate cap. The later-stage counts are therefore counts up to
  that point, not totals.
- Tier 2 was skipped everywhere, by the frozen rule, because tier 1 had found candidates.
- **V-noP5 changes nothing qualitative.** My closed-string condition is not what decides.

**Stage 2 on run 1** [C: `t0p_candidates.py --run 1`; log `t0p_candidates_run1_output.txt`; post hoc, reported only].
- The smallest exotic load, counting visible-charged exotic fermion components, is 48 in every class.
- Every candidate inspected is a brane–antibrane construction:
  - U(2)_R is the U(2)_L brane with one torus reversed, c = −b;
  - the hidden sector is an anti-U(4), d = −a, plus O-plane fillers;
  - the exotics are 3 × (1,2,1; 4̄_d) + 3 × (1,1,2; 4_d).
- **This motivated V-noBB:** the pre-registered rule counts such pairs as "separable", but physically they attract
  and annihilate.

### 2.3 Run 2, the post-hoc variant V-noBB [C: `t0p_search.py --run 2 --noBB`, 12:38–12:51; log `t0p_search_run2_output.txt`]

| lattice class 2b | stage A triples (reduced) | A′ closed | tier 1, closed: hidden → parity → full P4 → P2 | excluded brane–antibrane hidden options |
|---|---|---|---|---|
| (0,0,0) | 379,752 (88,832) | 41,052 | 1,551 → 1,508 → 526 → ≥500 | 43 |
| (0,0,1) | 288,600 (161,992) | 117,262 | 2,021 → 2,027 → 778 → ≥500 | 74 |
| (0,1,1) | 216,560 (119,160) | 111,052 | 1,117 → 1,100 → 889 → ≥500 | 44 |
| (1,1,1) | 159,936 (34,872) | 34,272 | 538 → 514 → 500 → ≥500 | 24 |

V-noP5 inside run 2 also reaches the cap in every class. (`t0p_search.py` gained the `--noBB` flag after run 1; with the flag off it behaves exactly as it did for run 1. The per-class progress logs `t0p_search_run*_class*.log` are ignored by git, and their summary lines are repeated in the run outputs.)

### 2.4 The best V-noBB candidates [C: `t0p_candidates.py --run 2`; log `t0p_candidates_run2_output.txt`; post hoc]

The minimum exotic load is again 48 in every class. Medians: 240, 168, 156 and 126 across the four classes.

**Example 1: class (0,0,0) (all tori rectangular), candidate #460.** Wrapping numbers (n, m̄):

| stack | N | torus 1 | torus 2 | torus 3 |
|---|---|---|---|---|
| a | 4 | (1, −1) | (1, 0) | (3, −1) |
| b | 2 | (1, 0) | (1, −1) | (3, 2) |
| c | 2 | (1, 0) | (1, 1) | (3, 2) |
| d₁ | 4 | (1, 1) | (1, 0) | (3, −1) |
| d₂ | 4 | (1, 0) | (1, 0) | (−1, 0) |

- **Geometry.** c is b reflected on torus 2, as with BKL's stacks 2 and 3. d₁ is a reflected on torus 1: a hidden
  "mirror" U(4)′. d₂ is four O-plane fillers.
- **V1.** Every exact check passes: tadpoles, I_ab′ = 3, I_ac′ = −3, no U(4) symmetric fermions, BKL eq. (28) on every
  stack, valid wrapping numbers.
- **Chiral fermions.** Three families, (4,2,1) + (4̄,1,2), with h = +1. The exotics are 3 × (1,2,1; 4̄′) and
  3 × (1,1,2; 4′), each with c = +1 and h = −1 (K2′ ok, strict K2 violated). Under the SM they are vector-like after
  PS → SM. Nothing else carries SU(4).
- **Bosons.** The bidoublet comes from b–c, which are parallel on tori 1 and 3, so separation tunes it; its h is +1.
  The (4̄,1,2) Higgs comes from a–c, with I_ac = −9 and h = −1.
- **V4 (stability).**
  - The most stable point is u* = (2.00, 2.00, 2.11), with smallest open-string E₀ = 0.074. It sits on the boundary
    of the closed windows on tori 1 and 2 (margin 0) and 5 % inside on torus 3.
  - Grid points that satisfy P4 and P5 together: 29,807.
  - The a–c (4̄,1,2) can be made massless inside the region (E₀(a,c) → 3 × 10⁻⁶), so P2 holds.
- **V6.** Vol_a/Vol_b ranges over [0.86, 1.08] across the region found, so **g₄ = g_L (= g_R) can be reached at the
  string scale.**
- **V5.** 3 of the 5 U(1)s are anomaly-free: Q_a + Q_d₁, Q_d₂ and Q_b + Q_c. Q_tot = ΣQ_x is anomaly-free.
  Stückelberg masses were not computed.

**Example 2: class (½,½,½) (all tori tilted), candidate #424.**
- **Stacks:**
  - a: N = 4, (1,−3/2)(1,−½)(−2,0)
  - b: N = 2, (1,−3/2)(2,0)(1,−½)
  - c: N = 2, (1,−3/2)(2,0)(1,½)
  - d₁: N = 2, (1,−3/2)(0,1)(−2,0)
  - fillers: N = 4, (2,0)³
- **Spectrum.** Three families plus 6 × (1,2,1; 2̄′) and 6 × (1,1,2; 2′).
- **Moduli.** a ∥ c and b ∥ c on some torus, so both Higgs sectors are separation-tunable. The feasible region fills
  the whole grid, out to the edge u = 1/60, i.e. extreme anisotropy.
- **Couplings.** Vol_a/Vol_b = 1.000 at u*. The range over the region is [0.13, 7.8].

### 2.5 What the pass does and does not establish

- **Established, on the grid and within the stated range.**
  - Type 0′ intersecting-D6 Pati–Salam configurations exist. They satisfy the tadpoles, give exactly three
    families, and have no chiral exotics under the SM.
  - They are free of open-string tachyons at every intersecting same-type sector. They also satisfy my closed-string
    windows.
  - They carry (−1)^F = c·h exactly. The families and the bidoublet have h = +1, and the (4̄,1,2) Higgs h = −1.
  - That Higgs can be made massless, so PS → SM can proceed by brane recombination.
  - This holds without brane–antibrane pairs, and in the best cases with g₄ = g_L = g_R reachable at the string scale.
- **Not established.**
  - **No static vacuum.** The dilaton (NS–NS) tadpole is uncancelled, which is generic to type 0′. The moduli (u,
    areas, brane positions) are not stabilised, and the good points sit at the edge of my closed window or of the
    grid.
  - **P5 is my own derivation.** It is not in BKL or any source read, and it is necessary rather than sufficient
    (§0).
  - **K2′, not strict K2.** The bundle's strict global form holds only on hidden-neutral states. The PS-breaking
    Higgs and the exotics have h = −1.
  - **Extra content:**
    - a mirror-like hidden sector, U(4)′ or U(2)′, sharing SU(2)_L × SU(2)_R;
    - extra U(1)s, whose Stückelberg masses were not computed;
    - non-chiral states at the parallel sectors.
  - **No numbers yet.** Couplings follow from volumes, and Yukawas from worldsheet instantons, but both depend on
    moduli that nothing here fixes.
  - The search used tier 1 only (no tier-2 statistics were needed).
- **What it means for the outer-theory search** (screen §8).
  - Option (b), a type 0′ Pati–Salam model with an h = −1 breaking boson, is **viable at the structural level**.
  - The next test is no longer a kill test but model building on candidate #460 or a sibling:
    - moduli stabilisation along BKL's disc-level potential, checking whether it lands inside the windows;
    - Yukawa couplings from worldsheet instantons on the a–b′–c triangles;
    - the Stückelberg U(1) masses;
    - a literature check of P5.

  Each is a separate piece of work.

## 3. Moduli stabilisation for candidate #460 (12 Oct)

*Requested by the user ("commit them, then do moduli stabilisation for #460"). §3.0 and §3.1 were written before
any computation. The script is `t0p_moduli.py`, with its run-1 log beside it.*

### 3.0 Question, criteria, expectation

**Question.** Does the leading-order (disc-level) potential fix the complex-structure moduli of #460 at a point that
keeps the configuration perturbatively stable?
- #460 is the best V-noBB candidate of §2.4: rectangular tori, with stacks
  a (1,−1)(1,0)(3,−1), b (1,0)(1,−1)(3,2), c (1,0)(1,1)(3,2), d₁ 4 × (1,1)(1,0)(3,−1) and
  d₂ 4 × (1,0)(1,0)(−1,0).
- "Perturbatively stable" means: no open-string tachyon (P4), no closed-string tachyon (P5), and a usable PS Higgs.

**The potential** [L: BKL eq. (37), §4.3]:
V(φ₄, U₂) = T₆ e^{−φ₄} Σ_x 2N_x Π_I √((n_x^I)² U₂^I + (m̄_x^I)²/U₂^I), with U₂^I = u_I = R₁/R₂.
- The O-plane tension does not enter, because Klein bottle and Möbius have no NS–NS tadpole in type 0′.
- V does not depend on the Kähler moduli.
- The dilaton runs to weak coupling (V ∝ e^{−φ₄} with a positive coefficient). This is not addressed here: BKL
  minimise over the U₂ at fixed φ₄, and so does this section.
- [A] Each term is log-convex in t_I = log u_I, since n²e^t + m̄²e^{−t} is log-convex, and a sum of log-convex
  functions is log-convex. So V has at most one minimum in t. A minimum exists when, on every torus, some stack has
  n ≠ 0 and some stack has m̄ ≠ 0, which is true for #460.

**Outcome labels** for the minimum u_min:
- STABILISED-CLEAN: P4 and P5 both hold at u_min.
- STABILISED-OPEN-ONLY: P4 holds and P5 fails (closed KK or winding tachyons, by the §0 windows).
- STABILISED-BREAKING: the only tachyonic open-string sector at u_min is a–c, the h = −1 (4̄,1,2). The disc potential
  then drives PS → SM by condensation, at the string scale. It is reported with P5's status.
- STABILISED-TACHYONIC: an open-string sector other than a–c (or b–c) is tachyonic at u_min.

**Also reported:**
- the Hessian of log V at the minimum (all eigenvalues should be positive);
- E₀ in the a–c sector and in every other intersecting sector;
- Vol_a/Vol_b, i.e. g_L²/g₄² at the string scale.

**Control M0.** The same code applied to BKL's model must reproduce their minimum (eq. 40),
U₂ = (0.086, 1.045, 0.486), to within ±0.005 on each torus.

**Secondary scan S1** (pre-registered here, reported, does not change #460's label). The same analysis over all 2000
run-2 candidates from the closed-window mode (500 per class): how many have a disc-level minimum that is
STABILISED-CLEAN or STABILISED-BREAKING.

**Expectation, written before computing.**
- STABILISED-OPEN-ONLY or STABILISED-TACHYONIC for #460: 75 %. The stacks with m̄ = 0, including the four fillers,
  pull u towards 0 on every torus, while P5 needs u ≥ 2 on rectangular tori.
- STABILISED-CLEAN: 10 %.
- S1: a few per cent of the candidates CLEAN, mostly in the tilted classes, where small u is allowed (u ≤ 0.134).

### 3.1 Method

- Minimise log V over t = log u with a Newton iteration in 3D; log-convexity makes it globally convergent. Also run a
  coarse grid search over t ∈ [log(1/100), log 100]³ as a cross-check. Report u_min to 4 figures.
- At u_min:
  - E₀ for every same-type pair that intersects on all three tori (the formula of §0, P4);
  - the closed-window check P5;
  - the ratio Vol_a/Vol_b;
  - the Hessian of log V.
- S1: the same for every candidate in `t0p_search_run2.json` (closed mode), labelled as above.

### 3.2 Results [C: `t0p_moduli.py`, runs 1 and 2; `t0p_moduli_detail.py`, run 1]

**Verdict, up front.**
- **#460: RUNAWAY.** The disc-level potential has no minimum.
- **Secondary scan S1: none of the 2000 candidates is stabilised cleanly.** No minimum is free of both open- and
  closed-string tachyons.
- At disc level, therefore, the type 0′ candidates in this range do not reach a perturbatively stable vacuum.

**A correction to §3.0, disclosed.**
- The pre-registered existence claim ("a minimum exists when, on every torus, some stack has n ≠ 0 and some has
  m̄ ≠ 0") is wrong. V is a sum of products, so it can stay bounded along a direction in t that moves several tori
  together.
- Run 1 lacked a runaway test. Its #460 and S1 labels are invalid: Newton drifted to u → 0 or u → 10⁶, and the
  "CLEAN" cases were runaways. The run-1 log is kept as the record.
- Run 2 adds an exact test, computed on rational numbers:
  - along t = r·s, each factor grows like exp(r c |s_I|/2), with c = +1 for a generic (n, m̄), sign(s_I) when m̄ = 0,
    and −sign(s_I) when n = 0;
  - V is bounded along s iff every stack has Σ_I c|s_I| ≤ 0;
  - this is solved exactly in each sign orthant.
- The label RUNAWAY is added by this correction. The other labels are unchanged.
- **A file slip.** Run 2 wrote its JSON under the run-1 name, overwriting run 1's. The file is renamed
  `t0p_moduli_run2.json`, and the script now names it by run. Run 1 is recorded by its log alone.

**M0 PASS.** BKL's minimum is reproduced at (0.0856, 1.0462, 0.4864) against their (0.086, 1.045, 0.486), with
log V Hessian eigenvalues (0.23, 0.44, 0.47).
- At that point P4 holds, reproducing Table 4 again.
- P5 fails on tori 2 and 3. BKL's own stabilised point is OPEN-ONLY.

**#460.**
- **RUNAWAY** along t ∝ (−1, −1, 0), i.e. u₁ = u₂ → 0. V tends to a constant: the infimum is at infinity.
- **Mechanism:**
  - on tori 1 and 2, stack a's factor goes as 1/√u₁ × √u₂, and b's and c's as √u₁ × 1/√u₂, so they stay finite along
    u₁ = u₂ → 0;
  - the fillers' factor √u₁√u₂√u₃ vanishes there.
- So the complex-structure moduli of #460 are not fixed at disc level. The dilaton runs away as well, as in every
  type 0′ model.

**S1 (2000 candidates of run 2, closed-window mode, 500 per class).**

| class 2b | RUNAWAY | TACHYONIC | OPEN-ONLY | BREAKING | CLEAN |
|---|---|---|---|---|---|
| (0,0,0) | 279 | 89 | 132 | 0 | 0 |
| (0,0,1) | 232 | 42 | 226 | 0 | 0 |
| (0,1,1) | 192 | 187 | 121 | 0 | 0 |
| (1,1,1) | 166 | 204 | 130 | 0 | 0 |
| **total** | **869** | **522** | **609** | **0** | **0** |

**The OPEN-ONLY minima against the closed windows** [post hoc; `t0p_moduli_detail_run1_output.txt`].
- How far each minimum sits outside the window, on its worst torus: at best a factor 1.18 in u, with a median factor
  3.2.
- The closest case is class (0,½,½) #477: u_min = (1.695, 1.657, 0.072), a factor 1.18 short on torus 1 and 1.13 short
  on torus 2. Its smallest open-string E₀ is 0.050, and Vol_a/Vol_b = 0.35.
- At such a point the lightest surviving closed-tachyon mode has, for the best choice of area, α′M² ≈ −0.3.
- No candidate's minimum lies inside the windows.

**P5 is supported by the literature** [L: Dudas–Mourad hep-th/0010179, §5, p. 22, read in full there].
- In their words, "A generic compactification of 0′B leads to the reappearance of tachyons".
- The states |T, m, n⟩ − |T, m, −n⟩ survive Ω′ and are "tachyonic for small radius". This is the T-dual form of the
  §0 windows.
- They also remove the tachyon for all radii by a freely acting orbifold, (−1)^{F_L} × a half shift, in 9D (§5.1).
- The same paper (§3, eqs. 13–15) realises spacetime fermion number on the Chan–Paton factors as
  (−1)^{G_cp}(λ) = σ₉λσ₉⁻¹, with fermions odd and bosons even. That is the screen's type 0′ K2-type structure,
  stated in the literature; see the screen note's addendum.

### 3.3 Reading

- **The type 0′ route fails its first vacuum step at disc level, within the search range.**
  - Where the complex structure is fixed, either closed-string Kaluza–Klein or winding tachyons survive (609, by a
    mechanism now supported by the literature), or open-string tachyons appear (522).
  - Otherwise the moduli run away (869, #460 among them).
  - This is the same situation as BKL's published model, which this analysis puts in the OPEN-ONLY class.
- **What could change this.** Each of these is new model-building, not a check:
  - a freely acting orbifold that removes the closed tachyon for all radii (Dudas–Mourad's mechanism). It would
    change the closed sector: there would be fermions with half-integer winding, i.e. K2′ with a Kaluza–Klein
    factor. The tadpoles would change too.
  - corrections beyond the disc (one-loop potential, Kähler moduli);
  - fluxes;
  - a larger wrapping range.
- **What it means for the outer-theory search.** All three string options of the screen now stall:
  - (a) S̃ heterotic: PS breaks at the string scale;
  - (b) type 0′: no perturbatively stable disc-level vacuum in range;
  - (c) higher-level heterotic: nothing has been built.

  The global-form filter result (screen §8) stands. What fails is turning any surviving class into a stable numbers
  layer at this level of analysis.
