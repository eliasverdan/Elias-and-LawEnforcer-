# The full-density exchange test: the su(8) exchange on the whole right-handed density

*20–21 Oct 2026. Brief (the parent session, relaying the author's approval: "Yes: send the full-density exchange test
to the bidoublet session. Tree-level ratio check first, then case (a) and the tuned-up-doublet case, frozen before any
run, in a new folder, uncommitted, no record files touched."): couple the exchange of the e2e, GW and bidoublet tests,
which sees only the Majorana density HH†, to the full right-handed density J = (D_F²)_RR = HH† + M_D M_D†. Step 1:
the tree-level doublet ratio at D5. Step 2: case (a), no tree mass for H or φ. Step 3: the top's doublet tuned
massless at D5's GW point by a declared negative mass.*

**Status: step 1 and the tree-level vacuum check are frozen, run and refereed. The referee found 3 MUST-FIX,
6 SHOULD-FIX and 12 MINOR items, all accepted and applied (§9); both frozen labels stand. Steps 2 and 3 are frozen but
not run: their run 1 was stopped in validation by the author's redirect, and the author then decided not to run them.
Uncommitted, by the author's instruction (N1 of each protocol).**

- **Files** (all in `working/`).
  - **Frozen protocols:**
    - `S1_FROZEN.txt` (step 1). The prefix's sha256 is 5c07ed97…3362; witness 23:47:31 on 20 Oct.
    - `S23_FROZEN.txt` (steps 2 and 3). The prefix's sha256 is c28d9d13…75a6; witness 00:08:38 on 21 Oct. Its run 1
      was stopped at 00:12:42, before any grid task (N2); the stopped run's files say so in their names.
    - `TV_FROZEN.txt` (the tree-level vacuum check of the author's redirect). The prefix's sha256 is efe0d3a2…03a1;
      witness 00:52:05 on 21 Oct. Run 1 from 00:53 to 03:56; post-run notes N1–N4 (N4 after the referee).
    - None is committed, by the author's instruction. Post-run notes go below each prefix.
  - **Code** (new files only; the record's modules and the bidoublet test's `bd_common.py` are imported unchanged):
    - `fd_common.py`: the blocks of M†M, the full-density exchange tensor lam_XF, the portals at D5 (step 1).
    - `fd_step1.py`: step 1's run.
    - `fd23_common.py`: the T2 flow with the full 80 × 80 mass matrix, the extended start sets, case (a), and the
      tuning (steps 2 and 3). `fd23_task.py` runs one κ; `fd23_run.py` is the driver.
    - `tv_check.py` (parts K, A, B, C of the tree-level check) and its driver `tv_run_all.sh`.
    - `fd_note_tables.py` and `tv_tables.py`: this NOTE's tables, printed from the result files
      (`fd_note_tables_output.txt`, `tv_tables_output.txt`). These two printers are in no freeze hash file:
      `fd_note_tables.py` was written after the S23 freeze, `tv_tables.py` during the check's run 1. `tv_tables.py`
      was changed after the referee (m10: blank H columns where H = 0, and a renamed column), with its earlier
      version and the diff in `dev/` (referee m6).
    - `dev/`: the pre-freeze tests (`fd_unit.py` on random Yukawas; `fd23_smoke.py` and `tv_smoke.py` on synthetic
      planes and the record model's saved states, with each failed smoke run kept under a name that says so), the
      code at each freeze and its hashes.
  - **Runs:**
    - step 1: `fd_step1_run1_output.txt` and `.json`;
    - steps 2–3: `fd23_run1_STOPPED_by_redirect_output.txt` and `.json` (stopped in validation);
    - the tree-level check: `tv_{K,A,B}_run1_output.txt`, `tv_C_<model>_<κ>_run1_output.txt`, the matching `.json`
      files and `tv_run_all_run1_output.txt`. The flows' node states are in the session scratchpad
      (`fd_tensors/tv_nodes/`).
  - **Referee:** `referee.txt`, with its checks r0–r5 and its own potential (`rcommon.py`) in `referee_checks/`; runs
    spoiled by a referee bug are kept and say so in their names.
- **Tags:** [R] record, [C] computed here, [C, ref] computed by the referee, [A] derived, [I] inference.

## 0. Result

**Step 1, the tree-level doublet ratio. Frozen label: FLIP-ABOVE-WINDOW** [C, A]. The flip lands at κ = 2, outside
the window 1 < κ < 8/7, so the bottom's doublet stays the lighter one at every κ in the window. It is no longer
massless, though.

- **The record's spectral quartic is the full trace, not the R-block single trace.** It is b Tr(M†M)² over the 16
  Weyl fermions (check K1). The record's own 32 × 32 D_E gives Tr D_E⁴ = 2 Tr(M†M)² exactly, so the full trace is the
  spectral action's own structure, not only the engine's [C, ref]. Its Dirac–Majorana cross term is 4 Tr(B†B A†A),
  with B the Majorana block and A the Dirac block:
  - 2 from Tr J², the term the brief assumed;
  - 2 more from 2 Tr(OO†), where O = (M†M)_{L,R^c} joins the left-handed fields to the conjugates of the right-handed
    ones;
  - 0 from Tr J_L².
  - So c_cross = 4.000000000000 in units of 1/(8b) at unit T, not 2.
- **The portals at D5** (unit T, Pot80). The exchange on J adds −1/(8b) per unit κ to the up-type portal and +1/(8b)
  to the down-type one. So k_u = (4 − κ)/(8b) and k_d = κ/(8b).
  - k_d/k_u = κ/(4 − κ): 0.333 at κ = 1, 0.365 at κ_ref = 1.07 and 0.400 at 8/7.
  - The bottom's doublet now has k_d = κ g² = 0.306 per unit T at κ_ref; in the record's model it is exactly 0.
  - In the bidoublet-tilt lemma's form, k₀ = κ/(8b) and k₁ = (4 − 2κ)/(8b), positive in the window.
  - Under the brief's assumption the ratio would be (2 − κ) : κ, with the flip at κ = 1.
- **The brief's other checks hold.** The up–down mixing at D5 is exactly zero; the φ = 0 slice is unchanged (7 × 10⁻¹⁷);
  the bidoublet's own quartic is positive, with minimum g²/8 = 0.0358 on the unit sphere at Φ ∝ a unitary for every κ,
  and (g²/16)(4 − κ) along either doublet alone.
- **For step 2, at μ₀.** The (D5, light doublet) plane quartic is positive definite (k > 0). On the full 80-sphere the
  tree minimum is the pure bidoublet (Φ ∝ a unitary, R = g²/8) for κ ≤ 1.07 (at κ_ref R(D5) = 0.0365). From 1.10 it
  is a rank-one H direction degenerate with D5 (referee m2).
- **Novelty.** No earlier coupling of the exchange to the Dirac block was found in the record (the vacuum-bit loop's
  ITER_01–06, LEDGER and CLOSED, and the tilt, e2e and GW notes).

**The tree-level vacuum check (the author's redirect; `TV_FROZEN.txt`): DOUBLET-DEEPER everywhere** [C]. In both
models, with and without a tree H mass, a top doublet tuned massless at D5 has its own vacuum below D5's, and the
tuning turns D5 into a saddle.
- **With a tree H mass**, the depth ratio is k_u²/(16Qd) = (4 − κ)/(8 − 7κ) (full density) and 4/(8 − 7κ) (H-only):
  at least 3 and 4, and 5.75 and 7.84 at κ_ref. D5 is a saddle along its radial valley and along its SU(2)_R orbit,
  for any added bidoublet quartic [A; C, ref].
- **Without one (the GW case)**, the doublet's vacuum is 69 to 171 times deeper than D5's GW depth at its own scale at
  κ = 1.07 and 1.10. It is at least 45 times deeper at every scale between μ* and μ₀ where it has a tree vacuum,
  κ = 1.00 included [C; C, ref]. The induced H mass removes D5's GW point in every case.
- **So** the exchange route cannot supply TARGET §4's light up-type doublet by tuning its mass, and within that class
  it fails §4 (§6, in the referee's wording).
- Details in §3.

**Steps 2 and 3: frozen, not run**, by the author's decision after the vacuum check (21 Oct; S23 N3). Their
frozen text and the stopped run 1 are kept (§4).

## 1. What was frozen

- **Step 1** (`S1_FROZEN.txt`): the blocks of M†M (F1, F2), the record's spectral tensor and its pieces (F3), the
  full-density exchange W_F = −b[Tr J² − (Tr J)²/8] per unit κ (F4), the portals at D5 (F5), the cross-term
  coefficient (F6), the flip and its labels (F7), the bidoublet's own quartic (F8), the φ = 0 slice (F9), and
  information for step 2 (F10). Checks K1–K5. The expectation recorded before the run: c_cross = 4, κ_flip = 2,
  FLIP-ABOVE-WINDOW, every number above.
- **Steps 2 and 3** (`S23_FROZEN.txt`; held, not run):
  - step 2 is case (a) with bd_common's FIRST/GW/GLOBAL criteria and far starts from the outset;
  - step 3 tunes the up-type doublet massless at D5's self-consistent point, with the full 80 × 80 mass matrix run in
    T2;
  - both use a 16-point κ grid with every label transition bisected.
- **The tree-level check** (`TV_FROZEN.txt`):
  - A: the (D5, up-type doublet) plane at μ₀ with a tree H mass and the up-type mass tuned massless at D5, 16 κ, both
    models;
  - B: the 80-field tree multi-start with those masses;
  - C: the GW case, D5's T2 GW depth against the doublet-only vacuum at its own scale, at κ = 1.00, 1.07 and 1.10,
    with a one-scale 80-field multi-start at μ*;
  - checks KT1–KT4.
  - The expectation recorded before the run: the closed forms for A's ratio, DOUBLET-DEEPER in A and C, and B's minima
    as found. Its remark that the H-only rotated state breaks electromagnetism was wrong; TV N4 corrects it (§3).

## 2. Step 1: the tree-level doublet ratio [C]

The portals at D5 (unit T, Pot80):

| κ | k_u | k_d | 8b k_u | 8b k_d | k_d/k_u | up-down mixing |
|---|---|---|---|---|---|---|
| 1.000 | 0.859092 | 0.286364 | 3.000000 | 1.000000 | 0.333333 | 0.0e+0 |
| 1.010 | 0.856229 | 0.289228 | 2.990000 | 1.010000 | 0.337793 | 0.0e+0 |
| 1.020 | 0.853365 | 0.292091 | 2.980000 | 1.020000 | 0.342282 | 0.0e+0 |
| 1.030 | 0.850501 | 0.294955 | 2.970000 | 1.030000 | 0.346801 | 0.0e+0 |
| 1.050 | 0.844774 | 0.300682 | 2.950000 | 1.050000 | 0.355932 | 0.0e+0 |
| 1.070 | 0.839047 | 0.306410 | 2.930000 | 1.070000 | 0.365188 | 0.0e+0 |
| 1.100 | 0.830456 | 0.315001 | 2.900000 | 1.100000 | 0.379310 | 0.0e+0 |
| 1.130 | 0.821865 | 0.323591 | 2.870000 | 1.130000 | 0.393728 | 0.0e+0 |
| 1.1425 | 0.818285 | 0.327171 | 2.857500 | 1.142500 | 0.399825 | 0.0e+0 |
| 1.142857 | 0.818183 | 0.327273 | 2.857143 | 1.142857 | 0.400000 | 0.0e+0 |

The spectral cross term by piece (8b k at unit T):

| piece | 8b k_u | 8b k_d |
|---|---|---|
| Tr J^2 | 2.000000000000 | 0.000000000000 |
| Tr J_L^2 | 0.000000000000 | 0.000000000000 |
| 2 Tr O O^dag | 2.000000000000 | 0.000000000000 |
| total (lam_spec) | 4.000000000000 | 0.000000000000 |
| exchange per unit κ (lam_XF) | -1.000000000000 | 1.000000000000 |

The bidoublet's own quartic (V_4 on the unit φ sphere):

| κ | minimum | Φ singular values at the minimum | along φ_u | along φ_d | Φ ∝ identity |
|---|---|---|---|---|---|
| 1.000 | 0.0357955146 | 0.707107, 0.707107 | 0.0536932719 | 0.0536932719 | 0.0357955146 |
| 1.010 | 0.0357955146 | 0.707107, 0.707107 | 0.0535142943 | 0.0535142943 | 0.0357955146 |
| 1.020 | 0.0357955146 | 0.707107, 0.707107 | 0.0533353168 | 0.0533353168 | 0.0357955146 |
| 1.030 | 0.0357955146 | 0.707107, 0.707107 | 0.0531563392 | 0.0531563392 | 0.0357955146 |
| 1.050 | 0.0357955146 | 0.707107, 0.707107 | 0.0527983841 | 0.0527983841 | 0.0357955146 |
| 1.070 | 0.0357955146 | 0.707107, 0.707107 | 0.0524404289 | 0.0524404289 | 0.0357955146 |
| 1.100 | 0.0357955146 | 0.707107, 0.707107 | 0.0519034962 | 0.0519034962 | 0.0357955146 |
| 1.130 | 0.0357955146 | 0.707107, 0.707107 | 0.0513665635 | 0.0513665635 | 0.0357955146 |
| 1.1425 | 0.0357955146 | 0.707107, 0.707107 | 0.0511428415 | 0.0511428415 | 0.0357955146 |
| 1.142857 | 0.0357955146 | 0.707107, 0.707107 | 0.0511364494 | 0.0511364494 | 0.0357955146 |

At μ₀ (F10): the (D5, light doublet) plane and the 80-sphere tree minimum:

| κ | Q | k | d | k² − 16Qd | R(D5) | 80-sphere min R | its φ share |
|---|---|---|---|---|---|---|---|
| 1.000 | 2.8636e-1 | 2.8636e-1 | 5.3693e-2 | -1.640e-1 | 7.1591e-2 | 3.5796e-2 | 1.0000 |
| 1.050 | 1.8614e-1 | 3.0068e-1 | 5.2798e-2 | -6.683e-2 | 4.6534e-2 | 3.5796e-2 | 1.0000 |
| 1.070 | 1.4605e-1 | 3.0641e-1 | 5.2440e-2 | -2.865e-2 | 3.6511e-2 | 3.5796e-2 | 1.0000 |
| 1.100 | 8.5909e-2 | 3.1500e-1 | 5.1903e-2 | 2.788e-2 | 2.1477e-2 | 2.1477e-2 | 0.0000 |
| 1.130 | 2.5773e-2 | 3.2359e-1 | 5.1367e-2 | 8.353e-2 | 6.4432e-3 | 6.4432e-3 | 0.0000 |

(At 1.10 and 1.13 the 80-sphere minimiser has R = R(D5) but is not on D5's orbit. It is a rank-one H of Schmidt
rank two, degenerate with D5 at tree level because the H quartic depends on S and T only; referee m2.)

- **Checks** (S1 K1–K5, relative to the largest entry), all passing: K1 6.5e-17, K2 0.0 (forms), 6.5e-17 (tensors)
  and 3.6e-16 (points), K3 7.4e-17 and 6.5e-16, K4 1.3e-16 (affinity) and 5.9e-16 (points), K5 3.9e-16. κ_flip = 2.0:
  FLIP-ABOVE-WINDOW.
- **The referee's independent check** (r2) [C, ref]:
  - K1 is an identity of the engine's construction, so the referee also built the record's 32 × 32 D_E. It gives
    Tr D_E⁴ = 2 Tr(M†M)² exactly at 6 random points, with the H⁴, φ⁴ and cross pieces each exactly twice the Weyl
    ones; the cross piece is 4 = 2 + 0 + 2.
  - The portals, κ_flip, the mixing, the φ = 0 slice, the bidoublet quartic and all 32 rows of the check's part A
    agree with its own matrices to between 3.5 × 10⁻¹⁵ and 2.1 × 10⁻¹².

## 3. The tree-level vacuum check: a tuned-light top doublet against D5 [C]

*The author's redirect, relayed by the parent session on 21 Oct: "before steps 2-3, freeze and run a short tree-level
check of whether a tuned-light top doublet has a deeper vacuum than D5 (k^2 vs 16Qd), across the window, in both the
H-only and full-density models, with and without a tree H mass. Hold the long runs until it is back." Frozen in
`TV_FROZEN.txt` (sha256 efe0d3a2…03a1, witness 00:52:05); script `tv_check.py`, run by `tv_run_all.sh`; tables from
`tv_tables.py` (`tv_tables_output.txt`).*

**Result: DOUBLET-DEEPER at every point computed, in both models, with and without a tree H mass** [C]. A top
doublet tuned massless at D5 has its own vacuum below D5's. Once it is tuned, D5 is not even a local minimum. It is
a saddle along its radial valley and along its SU(2)_R orbit. All four checks pass (KT1 exactly; KT2–KT4 to
3 × 10⁻¹⁵ or better). The referee reproduces every deciding number with its own potential, starts and optimiser
(r2–r5).

- **With a tree H mass** (A, B; μ₀ couplings; D5's vev at e2e's reference value r_w = 0.100).
  - The depth ratio k_u²/(16Qd) is exactly (4 − κ)/(8 − 7κ) in the full-density model and 4/(8 − 7κ) in the H-only
    one: 3.00 and 4.00 at κ = 1, 5.75 and 7.84 at κ_ref, 9.67 and 13.3 at 1.10, 1143 and 1600 at 1.1425. It diverges
    as κ → 8/7, where Q → 0.
  - D5 is a saddle under the tuning at every κ, in two ways.
    - Along its radial valley: the tuned doublet's quartic, once D5's radial mode is integrated out, d − k²/(16Q), is
      negative, −0.11 to −58 (full density) and −0.21 to −115 (H-only). "No coexistence for k > 0" holds for this
      tuned plane; untuned planes can have both phases as minima when k² > 16Qd (referee task 3).
    - Along its SU(2)_R orbit [A; C, ref; referee M2]. The tree H mass is SU(2)_R-invariant (∝ Tr HH†), so the orbit
      is flat. Along it the up-type portal falls from k_u to k_d, k(θ) = k_u cos²θ + k_d sin²θ. With the tuning, at
      D5's radius,
      V − V(D5) = φ²[dφ² − (k_u − k_d)ρ*² sin²θ/2],
      negative for small φ at every θ ≠ 0 and for any d. So no added bidoublet quartic can rescue the tuned top
      doublet. With d doubled past the plane's threshold, the referee's 80-field search finds the rotated state
      0.22 Qρ*⁴ (full density) and 0.50 Qρ*⁴ (H-only) below D5, as the formula predicts.
  - The parent's estimates (23 and 31 at κ_ref) are 4 times these: they used the unhalved portal eigenvalue (2k) in
    k²/(16Qd). The ratio itself is convention-free, a ratio of two vacuum energies of one potential (referee m8).
  - The 80-field tree multi-start (κ = 1.00, 1.07, 1.10; 183–184 starts, far ones included) finds nothing below the
    plane minima.
    - Full density: the global minimum is the pure up-type doublet (H = 0).
    - H-only: it is lower still. An H condensate in the SU(2)_R-rotated (R-down) orientation plus the doublet
      condense independently, because an R-down H has no tree portal to φ_u (−1.29 × 10⁻⁴ against −1.15 × 10⁻⁴ for
      the doublet alone at κ_ref).
    - That H-only state conserves electric charge [C, ref; referee M1]. Its unbroken group is SU(3) × U(1)
      (9 massless vectors), with U(1) = T3L + T3R − (B−L)/2. That U(1) is conjugate to U(1)_EM under the Weyl element
      of SU(2)_L × SU(2)_R and has the Standard Model's charges on both chiralities. Up to that rotation the state is
      D5 with the bottom-type doublet condensed by the declared mass (φ* ≈ 2ρ*). What fails is the light up-type
      doublet. (TV N4 corrects the frozen expectation's remark that it breaks electromagnetism.)
    - The referee's own multi-start (230 starts per case) reproduces these minima to 4 × 10⁻¹⁹ and finds nothing
      deeper.
- **Without a tree H mass** (C, the GW case). D5's depth is the T2 GW point's at μ*. The doublet's is the tree
  potential with the couplings and the declared mass run to its own scale, defined by the same field-to-scale ratio as
  D5's GW point.
  - The ratio at the doublet's own scale is 146 (full density) and 171 (H-only) at κ_ref, and 69 and 86 at 1.10.
  - **At κ = 1.00**, the up-type quartic turns negative at t = −4.34 (full density) and −3.27 (H-only), that is below
    μ = 0.013 and 0.038 μ₀. That is above D5's crossing (t* = −9.73 and −6.91), so D5 is not the first flat direction
    there.
    - The doublet is deeper at every scale where it has a tree vacuum: by at least 44.9 and 49.0, smallest at μ₀
      [C, ref].
    - The own-scale root sits just above the zero of d_u, so the magnitudes in the table there (1.3 × 10⁶ and
      4.3 × 10⁴; one loop 6 × 10⁹ and 4 × 10⁶) are pinned by 1/d_u and are not meaningful as numbers (referee S2).
  - The one-scale ratios at μ* are 1.25–2.7 times larger (280, 462, 86, 113). The one-loop values at the doublet's
    scale agree with the tree ones within 16 % at κ_ref and 1.10.
  - **Robust to the scale choice** [C, ref; referee S3]: the tree ratio at five scales, with the run couplings and the
    run declared mass.

    | case | μ₀ | μ = φ* | μ = the doublet's mass | own scale | μ* |
    |---|---|---|---|---|---|
    | full density, κ = 1.07 | 49.6 | 91.0 | 135.2 | 145.8 | 280.2 |
    | H-only, κ = 1.07 | 64.0 | 100.9 | 137.3 | 170.7 | 462.2 |
    | full density, κ = 1.10 | 46.2 | 46.4 | 55.3 | 68.6 | 85.9 |
    | H-only, κ = 1.10 | 60.6 | no root (φ* > μ₀) | 64.3 | 86.0 | 112.6 |

    - On [t*, 0] the ratio is monotone in t, with its minimum at μ₀.
    - The reason is structural: the tuned doublet's depth is tree-sized, k_u²ρ*⁴/(16d), while D5's is the loop-sized
      GW depth. So the ratio carries an inverse loop factor.
    - At κ = 1.10 both vacua sit near the EFT ceiling: D5's Majorana mass is 0.80 μ₀ (full density) and 0.90 μ₀
      (H-only), and φ* = 1.2–1.4 μ₀ at the own scale.
  - D5 is a saddle under the tuning: d_eff(t*) = −1.1 to −2.4. This is evaluated at the massless reference GW point,
    because with the tuned masses on there is no D5 point at all (C6). So it refers to the would-be tuned point
    (referee m9).
  - With the tuned mass on, its induced H mass is positive (3.4 × 10⁻⁴ μ₀² for full density and 1.7 × 10⁻³ for
    H-only at κ_ref), and it removes D5's GW point altogether in all six cases.
    - The criterion is the term against the depth [C, ref; referee m12]. m_D5²ρ*²/|V*| is 3.3 and 4.9 at κ_ref, 1.40
      and 2.25 at 1.10, and 11.4 and 12.4 at 1.00 (full density, H-only). A log-quartic well can absorb about
      2e^{−1/2} = 1.2. That is why 3.4 × 10⁻⁴, below the record's tolerance, still removes the point.
    - Against the record's 5.0 × 10⁻⁴ μ₀² tolerance for a positive H mass, it is below for full density at κ_ref and
      at κ = 1.00 in both models, and 3–26 times above otherwise.
  - The SU(2)_R-rotated orientation is more favourable still in the GW case [C, ref; referee M2].
    - Its induced H mass is smaller or negative: +1.2 × 10⁻⁵ against +3.4 × 10⁻⁴ at D5 (full density, κ_ref), and
      −5.2 × 10⁻⁴ against +1.7 × 10⁻³ (H-only).
    - The tuned φ_u is tachyonic there, with m² = −6.1 × 10⁻³ and −3.2 × 10⁻² at κ_ref.
  - The one-scale 80-field multi-start at μ* (κ_ref and 1.10) does not bear on DOUBLET-DEEPER: it compares against the
    doublet point, which is already below D5. It finds the up-type doublet as the global minimum for full density at
    1.10. Its other "deeper" states are no physical competitors (referee S1):
    - H-only at 1.10: a wall point outside the EFT, with the largest fermion mass at 1.000 μ₀;
    - full density at κ_ref: a rank-two bidoublet state at 8.5 μ*, 21 % deeper;
    - H-only at κ_ref: H on D5's orbit with φ in its light doublet, at 13 μ*, 2.9 times deeper. Both κ_ref states are
      far, one-scale objects, where the one-scale logarithms are 4.3 and 5.1 (the bidoublet referee's S1 case).
- **What it means** [I]. In neither model can a light top doublet be had by tuning its mass at D5.
  - The tuning needs m_u² ≈ −k_u ρ*². That negative mass makes the doublet's own condensate deeper than D5: by 3 to
    1600 at tree level with a tree H mass, and by more than 40 at every scale in the GW case. It also turns D5 into a
    saddle along its radial valley and along its SU(2)_R orbit.
  - The obstruction is the portal [A; C, ref; referee M2]. With an SU(2)_R-invariant H sector, D5 tolerates a light
    doublet only if two conditions hold:
    - k² < 16Qd;
    - the tuned doublet is the lighter one at D5 (k_u ≤ k_d); otherwise D5's flat SU(2)_R orbit lowers its portal.
    For the top's doublet the second condition is the step-1 flip, κ ≥ 2, outside the window.
  - [A; outside the frozen check] For the bottom's doublet, k_d²/(16Qd) is 0 (H-only) and κ²/((8 − 7κ)(4 − κ)) (full
    density). That equals 1 at κ = 3 − √33/3 = 1.0851. Along D5's SU(2)_R orbit the bottom portal rises from k_d to
    k_u, so this tuning is SU(2)_R-stable.
    - [C, ref] An 80-field check with the bottom doublet tuned massless (m_d² = −k_d ρ*²): D5 is the global minimum
      at κ = 1.05 and 1.07, and fails at 1.10, where the doublet's own vacuum lies 3.4 × 10⁻⁶ below D5 (referee S6).
    - With a tree H mass, then, D5 tolerates a light bottom-type doublet below κ ≈ 1.085. That is not the up-type
      doublet TARGET §4 asks for.

**A: tree level with a tree H mass** (μ₀ couplings; ρ* = 0.100057)

| model | κ | Q | k_u | d_u | k_u²/(16Qd_u) | label | D5 saddle | d_eff | D5 V | doublet V | k_u (rotated) | rotated global | rotated V |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Honly | 1.0000 | 2.8636e-1 | 1.1455e+0 | 7.1591e-2 | 4.0000 | DOUBLET-DEEPER | True | -2.148e-1 | -2.8702e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.4351e-4 |
| Honly | 1.0100 | 2.6632e-1 | 1.1455e+0 | 7.1591e-2 | 4.3011 | DOUBLET-DEEPER | True | -2.363e-1 | -2.6693e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.4150e-4 |
| Honly | 1.0200 | 2.4627e-1 | 1.1455e+0 | 7.1591e-2 | 4.6512 | DOUBLET-DEEPER | True | -2.614e-1 | -2.4683e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.3949e-4 |
| Honly | 1.0300 | 2.2623e-1 | 1.1455e+0 | 7.1591e-2 | 5.0633 | DOUBLET-DEEPER | True | -2.909e-1 | -2.2674e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.3748e-4 |
| Honly | 1.0400 | 2.0618e-1 | 1.1455e+0 | 7.1591e-2 | 5.5556 | DOUBLET-DEEPER | True | -3.261e-1 | -2.0665e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.3547e-4 |
| Honly | 1.0500 | 1.8614e-1 | 1.1455e+0 | 7.1591e-2 | 6.1538 | DOUBLET-DEEPER | True | -3.690e-1 | -1.8656e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.3346e-4 |
| Honly | 1.0600 | 1.6609e-1 | 1.1455e+0 | 7.1591e-2 | 6.8966 | DOUBLET-DEEPER | True | -4.221e-1 | -1.6647e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.3145e-4 |
| Honly | 1.0700 | 1.4605e-1 | 1.1455e+0 | 7.1591e-2 | 7.8431 | DOUBLET-DEEPER | True | -4.899e-1 | -1.4638e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.2944e-4 |
| Honly | 1.0800 | 1.2600e-1 | 1.1455e+0 | 7.1591e-2 | 9.0909 | DOUBLET-DEEPER | True | -5.792e-1 | -1.2629e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.2744e-4 |
| Honly | 1.0900 | 1.0595e-1 | 1.1455e+0 | 7.1591e-2 | 10.8108 | DOUBLET-DEEPER | True | -7.024e-1 | -1.0620e-5 | -1.1481e-4 | 0.000e+0 | mixed | -1.2543e-4 |
| Honly | 1.1000 | 8.5909e-2 | 1.1455e+0 | 7.1591e-2 | 13.3333 | DOUBLET-DEEPER | True | -8.830e-1 | -8.6105e-6 | -1.1481e-4 | 0.000e+0 | mixed | -1.2342e-4 |
| Honly | 1.1100 | 6.5864e-2 | 1.1455e+0 | 7.1591e-2 | 17.3913 | DOUBLET-DEEPER | True | -1.173e+0 | -6.6014e-6 | -1.1481e-4 | 0.000e+0 | mixed | -1.2141e-4 |
| Honly | 1.1200 | 4.5818e-2 | 1.1455e+0 | 7.1591e-2 | 25.0000 | DOUBLET-DEEPER | True | -1.718e+0 | -4.5923e-6 | -1.1481e-4 | 0.000e+0 | mixed | -1.1940e-4 |
| Honly | 1.1300 | 2.5773e-2 | 1.1455e+0 | 7.1591e-2 | 44.4444 | DOUBLET-DEEPER | True | -3.110e+0 | -2.5832e-6 | -1.1481e-4 | 0.000e+0 | mixed | -1.1739e-4 |
| Honly | 1.1400 | 5.7273e-3 | 1.1455e+0 | 7.1591e-2 | 200.0000 | DOUBLET-DEEPER | True | -1.425e+1 | -5.7403e-7 | -1.1481e-4 | 0.000e+0 | mixed | -1.1538e-4 |
| Honly | 1.1425 | 7.1591e-4 | 1.1455e+0 | 7.1591e-2 | 1600.0000 | DOUBLET-DEEPER | True | -1.145e+2 | -7.1754e-8 | -1.1481e-4 | 0.000e+0 | mixed | -1.1488e-4 |
| FD | 1.0000 | 2.8636e-1 | 8.5909e-1 | 5.3693e-2 | 3.0000 | DOUBLET-DEEPER | True | -1.074e-1 | -2.8702e-5 | -8.6105e-5 | 2.864e-1 | mixed | -8.6105e-5 |
| FD | 1.0100 | 2.6632e-1 | 8.5623e-1 | 5.3514e-2 | 3.2151 | DOUBLET-DEEPER | True | -1.185e-1 | -2.6693e-5 | -8.5818e-5 | 2.892e-1 | doublet | -8.5818e-5 |
| FD | 1.0200 | 2.4627e-1 | 8.5337e-1 | 5.3335e-2 | 3.4651 | DOUBLET-DEEPER | True | -1.315e-1 | -2.4683e-5 | -8.5531e-5 | 2.921e-1 | doublet | -8.5531e-5 |
| FD | 1.0300 | 2.2623e-1 | 8.5050e-1 | 5.3156e-2 | 3.7595 | DOUBLET-DEEPER | True | -1.467e-1 | -2.2674e-5 | -8.5244e-5 | 2.950e-1 | doublet | -8.5244e-5 |
| FD | 1.0400 | 2.0618e-1 | 8.4764e-1 | 5.2977e-2 | 4.1111 | DOUBLET-DEEPER | True | -1.648e-1 | -2.0665e-5 | -8.4957e-5 | 2.978e-1 | doublet | -8.4957e-5 |
| FD | 1.0500 | 1.8614e-1 | 8.4477e-1 | 5.2798e-2 | 4.5385 | DOUBLET-DEEPER | True | -1.868e-1 | -1.8656e-5 | -8.4670e-5 | 3.007e-1 | doublet | -8.4670e-5 |
| FD | 1.0600 | 1.6609e-1 | 8.4191e-1 | 5.2619e-2 | 5.0690 | DOUBLET-DEEPER | True | -2.141e-1 | -1.6647e-5 | -8.4383e-5 | 3.035e-1 | doublet | -8.4383e-5 |
| FD | 1.0700 | 1.4605e-1 | 8.3905e-1 | 5.2440e-2 | 5.7451 | DOUBLET-DEEPER | True | -2.488e-1 | -1.4638e-5 | -8.4096e-5 | 3.064e-1 | doublet | -8.4096e-5 |
| FD | 1.0800 | 1.2600e-1 | 8.3618e-1 | 5.2261e-2 | 6.6364 | DOUBLET-DEEPER | True | -2.946e-1 | -1.2629e-5 | -8.3809e-5 | 3.093e-1 | doublet | -8.3809e-5 |
| FD | 1.0900 | 1.0595e-1 | 8.3332e-1 | 5.2082e-2 | 7.8649 | DOUBLET-DEEPER | True | -3.575e-1 | -1.0620e-5 | -8.3522e-5 | 3.121e-1 | doublet | -8.3522e-5 |
| FD | 1.1000 | 8.5909e-2 | 8.3046e-1 | 5.1903e-2 | 9.6667 | DOUBLET-DEEPER | True | -4.498e-1 | -8.6105e-6 | -8.3235e-5 | 3.150e-1 | doublet | -8.3235e-5 |
| FD | 1.1100 | 6.5864e-2 | 8.2759e-1 | 5.1725e-2 | 12.5652 | DOUBLET-DEEPER | True | -5.982e-1 | -6.6014e-6 | -8.2948e-5 | 3.179e-1 | doublet | -8.2948e-5 |
| FD | 1.1200 | 4.5818e-2 | 8.2473e-1 | 5.1546e-2 | 18.0000 | DOUBLET-DEEPER | True | -8.763e-1 | -4.5923e-6 | -8.2661e-5 | 3.207e-1 | doublet | -8.2661e-5 |
| FD | 1.1300 | 2.5773e-2 | 8.2187e-1 | 5.1367e-2 | 31.8889 | DOUBLET-DEEPER | True | -1.587e+0 | -2.5832e-6 | -8.2374e-5 | 3.236e-1 | doublet | -8.2374e-5 |
| FD | 1.1400 | 5.7273e-3 | 8.1900e-1 | 5.1188e-2 | 143.0000 | DOUBLET-DEEPER | True | -7.269e+0 | -5.7403e-7 | -8.2087e-5 | 3.265e-1 | doublet | -8.2087e-5 |
| FD | 1.1425 | 7.1591e-4 | 8.1829e-1 | 5.1143e-2 | 1143.0000 | DOUBLET-DEEPER | True | -5.841e+1 | -7.1754e-8 | -8.2015e-5 | 3.272e-1 | doublet | -8.2015e-5 |


**B: the 80-field tree multi-start with the tuned masses (μ₀)**

| model | κ | starts | deepest V | its start | φ share | H σ ratios | H R-index marginals | D5 V | doublet V | rotated plane | label |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Honly | 1.00 | 184 | -1.43508e-4 | g80_05 | 0.6667 | [1.0, 0.803898, 0.579623, 0.253011] | [1.0, 0.0] | -2.8702e-5 | -1.1481e-4 | mixed -1.4351e-4 | PLANES-GLOBAL |
| Honly | 1.07 | 184 | -1.29445e-4 | gauss04+phi | 0.6667 | [1.0, 0.0, 0.0, 0.0] | [1.0, 0.0] | -1.4638e-5 | -1.1481e-4 | mixed -1.2944e-4 | PLANES-GLOBAL |
| Honly | 1.10 | 184 | -1.23417e-4 | random20+phi | 0.6667 | [1.0, 0.0, 0.0, 0.0] | [1.0, 0.0] | -8.6105e-6 | -1.1481e-4 | mixed -1.2342e-4 | PLANES-GLOBAL |
| FD | 1.00 | 184 | -8.61050e-5 | far_C4up_sh0.3_r20 | 1.0000 | — | — | -2.8702e-5 | -8.6105e-5 | mixed -8.6105e-5 | PLANES-GLOBAL |
| FD | 1.07 | 183 | -8.40959e-5 | phi_unitary_c0.6 | 1.0000 | — | — | -1.4638e-5 | -8.4096e-5 | doublet -8.4096e-5 | PLANES-GLOBAL |
| FD | 1.10 | 183 | -8.32349e-5 | D5+phi | 1.0000 | — | — | -8.6105e-6 | -8.3235e-5 | doublet -8.3235e-5 | PLANES-GLOBAL |

(Full-density rows: H = 0, so the H columns are blank. "R-index marginals" are the sorted marginals of H's R index.
At κ = 1 the H-only quartic depends on T only, so the H shape is flat there: the state found has H singular-value
ratios (1, 0.80, 0.58, 0.25), degenerate with its rank-one member; referee m10.)

**C: without a tree H mass (GW): D5 at μ* against the doublet-only vacuum at its own scale**

| model | κ | t* | ρ* | D5 depth V* | k_u(t*) | d_u(t*) | m_u²(μ₀) | own scale | t_φ | d_u(t_φ) | doublet depth (tree) | ratio | ratio, one-scale | ratio, one loop | label | d_eff(t*) | D5 with the tuned masses |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| FD | 1.07 | -3.1114 | 9.5210e-2 | -9.5046e-7 | 0.6890 | 9.157e-3 | -6.290e-3 | CONVERGED | -2.315 | 1.747e-2 | -1.386e-4 | 1.458e+2 | 2.802e+2 | 1.685e+2 | DOUBLET-DEEPER | -1.274e+0 | no GW point (m_D5² 3.44e-4) |
| FD | 1.10 | -1.4535 | 5.2590e-1 | -1.0855e-3 | 0.7302 | 2.733e-2 | -2.041e-1 | CONVERGED | -0.964 | 3.434e-2 | -7.449e-2 | 6.862e+1 | 8.591e+1 | 7.374e+1 | DOUBLET-DEEPER | -1.147e+0 | no GW point (m_D5² 5.51e-3) |
| FD | 1.00 | -9.7305 | 9.2157e-5 | -8.7541e-19 | 0.7792 | -5.398e-2 | -5.810e-9 | CONVERGED | -4.342 | 1.791e-6 | -1.182e-12 | 1.350e+6 | — | 6.388e+9 | DOUBLET-DEEPER | -1.617e+0 | no GW point (m_D5² 1.17e-9) |
| Honly | 1.07 | -2.6024 | 1.5377e-1 | -7.9960e-6 | 1.0151 | 9.742e-3 | -2.422e-2 | CONVERGED | -1.814 | 2.610e-2 | -1.365e-3 | 1.707e+2 | 4.622e+2 | 1.867e+2 | DOUBLET-DEEPER | -2.242e+0 | no GW point (m_D5² 1.67e-3) |
| Honly | 1.10 | -1.2802 | 5.9310e-1 | -2.0360e-3 | 1.0540 | 3.748e-2 | -3.760e-1 | CONVERGED | -0.788 | 4.937e-2 | -1.750e-1 | 8.597e+1 | 1.126e+2 | 8.825e+1 | DOUBLET-DEEPER | -2.072e+0 | no GW point (m_D5² 1.30e-2) |
| Honly | 1.00 | -6.9139 | 1.6719e-3 | -1.3138e-13 | 1.1150 | -8.930e-2 | -2.715e-6 | CONVERGED | -3.262 | 8.159e-5 | -5.619e-9 | 4.277e+4 | — | 3.753e+6 | DOUBLET-DEEPER | -2.400e+0 | no GW point (m_D5² 5.83e-7) |

**C7: the one-scale 80-field multi-start at μ***

| model | κ | doublet V at μ* | starts | on the doublet orbit | bad | deepest dV_rel | its φ share | |x|/μ* |
|---|---|---|---|---|---|---|---|---|
| FD | 1.07 | -1.6118e-4 | 183 | 28 | 100 | -2.065e-1 | 1.0000 | 8.5 |
| FD | 1.10 | -8.0625e-2 | 183 | 128 | 0 | — | — | — |
| Honly | 1.07 | -1.4980e-3 | 183 | 28 | 65 | -2.924e+0 | 0.4626 | 13.1 |
| Honly | 1.10 | -1.8153e-1 | 183 | 28 | 82 | -1.783e-1 | 0.6761 | 5.9 |

## 4. Steps 2 and 3: frozen, not run

- **What was frozen** (`S23_FROZEN.txt`). Step 2 is case (a) on the full-density model, using bd_common's
  FIRST/GW/GLOBAL criteria, with far starts in every global search from the outset. Step 3 tunes the up-type doublet
  massless at D5's self-consistent GW point by a declared negative mass, with the full 80 × 80 mass matrix run in T2.
  Both use a 16-point κ grid with every label transition bisected.
- **Its expectation** was recorded before any run: φ = 0 at most near the top of the window for step 2, and
  NOT-TUNABLE for step 3.
- **What happened.** Run 1 started at about 00:09 on 21 Oct. It passed the validation checks K1, K5 and K2, and was
  stopped at 00:12:42 by the author's redirect to the tree-level check, before any grid task (S23 N2). After the
  check, the author decided not to run steps 2 and 3 (S23 N3).
- **What the check implies for step 3** [I; C, ref; referee S4].
  - Step 3 tunes self-consistently (S23 B1). The check's C2 is a tree tuning at the massless GW point.
  - The referee ran a self-consistent scan at t* (κ = 1.07 and 1.10, both models). It loses D5's GW point at 0.2–0.7
    m_tree, with the up-type curvature still positive, where the induced term reaches about the GW depth
    (term/depth 0.6–1.24 across the brackets; the log-quartic bound is 1.21).
  - So step 3 would very likely have ended NO-GW-TUNED, as its recorded expectation (NOT-TUNABLE) said.
  - Step 2 (case a) was not computed at all.
- **Information for case (a)**, from the check's flows [C; C, ref; referee m11].
  - At κ = 1.00 the pure up-type quartic is already negative at D5's crossing in both models (§3). So there a
    bidoublet direction goes flat before D5, as in the bidoublet test.
  - At D5's crossing the down-type portal k_d(t*) is:
    - full density: +0.016 (κ_ref), +0.151 (1.10), −0.37 (1.00);
    - H-only: −0.34, −0.19, −0.86.
  - So in the full-density coupling the bottom doublet is not tachyonic at tree level at D5's crossing for κ ≥ 1.07,
    and d_u(t*) > 0 there. This is partial: the 80-sphere's first flat direction was not computed.

## 5. Run history and post-run notes [C]

- **S1 N1:** neither protocol is committed, by the author's instruction relayed by the parent session; the freezes
  rest on the pinned hashes and the scratchpad witnesses, and the code at each freeze is archived in `dev/`.
- **S1 N2:** step 1's run 1 completed in 154 s with every check passing; no script was edited after it.
- **S23 N1–N4:** steps 2–3's run 1 started at about 00:09 and passed K1, K5 and K2. At 00:12:42, during K3's flow
  and before any grid task, it was stopped by the author's redirect, which arrived after the freeze. Its files are
  kept as `fd23_run1_STOPPED_by_redirect*`; the log's last line, "exit 127", is the shell's report of the terminated
  process (N4). After the vacuum check the author decided not to run steps 2 and 3 (N3). N4 also records a docstring
  slip in `fd23_task.py` (it cites D11 for the execution rule, D10), left unedited.
- **TV pre-freeze:** the smoke tests found two problems, both fixed before the freeze:
  - the plane-grid range, with unbounded planes now flagged;
  - a negative d_u(t*) at low κ, now handled by the own-scale search's node scan. The first expectation for the
    full-density rotated plane was also corrected.
- **TV N1–N4:** run 1 ran 00:53–03:56; every part exited 0 and every frozen file was unchanged.
  - The C parts took 15–57 min each, flow plus analysis; the flows alone took about 10–35 min.
  - The node states total 432.4 MB.
  - Full density at κ = 1.00 saved 21 nodes plus t*.
  - N2 and N3's figures are corrected by N4, which also corrects the frozen expectation's electromagnetism remark
    (referee M1, m3, m7).
- **The referee** (`referee.txt`; §9): 3 MUST-FIX, 6 SHOULD-FIX and 12 MINOR items, all applied here, in the post-run
  notes and in the table printer.

## 6. What it means [I]

- **The full-density coupling does not supply the doublet ordering.** The record's spectral quartic carries twice the
  Dirac–Majorana cross term that Tr J² would. So the exchange on J leaves the top's doublet the heavier one in the
  whole window, and the flip sits at κ = 2. What the coupling does is lift the bottom's doublet from exactly massless
  to k_d = κ g² per unit T.
- **The conclusion**, in the wording the referee supports (M3; task 6):
  - With the record's quartics and the declared exchange, in either coupling (H-only or full density), the up-type
    doublet is the heavier one at D5 throughout the window: k_u/k_d ≥ 2.5 in full density, and k_d = 0 in H-only.
  - Declaring a negative mass that makes it massless at D5 destabilises D5.
    - At tree level, with an SU(2)_R-invariant H mass, at every κ in the window and for any added bidoublet quartic:
      the tuned doublet's own condensate is 3 to 1600 times deeper than D5, and D5 is a saddle along its radial
      valley and along its SU(2)_R orbit.
    - In the GW case (κ = 1.00, 1.07, 1.10): the tuned doublet's vacuum is more than 40 times deeper than D5's GW
      point at every scale between μ* and μ₀ at which it has a tree vacuum. At κ = 1.00 the up-type quartic is
      negative below μ = 0.013 μ₀ in full density and 0.038 μ₀ in H-only. The induced H mass removes D5's GW point.
  - So the exchange route cannot supply TARGET §4's light up-type doublet by tuning its mass, and within that class it
    fails §4.
  - Not tested: a declared term that makes the up-type doublet the lighter one at D5 (k_u ≤ k_d, which needs κ ≥ 2 in
    the full-density coupling, outside the window), or one that breaks SU(2)_R in the H sector.
  - The route is MODEL-BUILDING throughout.
- **TARGET §4** reads: "the Standard Model orbit as a stable minimum ... and the up-type doublet must be light". The
  failure is of its last clause, within the mass-tuning class.
- **What would change it** [A; C, ref].
  - No bidoublet quartic rescues the tuned top doublet.
    - At tree level, D5's SU(2)_R orbit makes it a saddle for any d (§3).
    - In the GW case, the induced H mass removes D5's GW point whatever d is. Keeping the would-be tuned D5 stable
      would need d of 1.2–2.3, which is 43–231 times d_u(t*). The rotated D5 makes φ_u tachyonic for any d.
  - What remains open is a declared term that changes the ordering at D5: a portal with k_u ≤ k_d, or an
    SU(2)_R-breaking H term. Either would be one more declared input.
  - The bottom's doublet passes the tree test as it stands, for κ < 1.085 in full density and always in H-only (§3).
    But it is not the up-type doublet TARGET §4 asks for.
- **Model building throughout.** The exchange, its coupling to J, the tree H mass and the tuned doublet mass are all
  declared. Nothing here derives D5 or a light doublet from the bundle.
- *Pointer added 21 Oct:* on the whole Weyl density M†M (the su(16)-adjoint exchange,
  `notes/vacuum_su16_exchange_2026-10/`, refereed), the ordering flips with the shape at κ = 1, through the
  exchange's L–R block (with the compact sign; with SO(6,4)-invariant kinetic terms it does not flip).
  - Inside its window 1 < κ < 16/15 the up-type doublet is the lighter one at D5. So a common bidoublet mass tunes it
    light without the SU(2)_R-orbit saddle found here.
  - The radial obstruction remains: the tuned doublet's own vacuum is deeper than D5 throughout that window (tree
    level, μ₀).
  - The exchange gives no orientation on the φ = 0 arena.

## 7. Scope and limits

- **Tree level in A and B,** with μ₀ couplings and the e2e-style tree H mass, (1/2) mH² |q|² ∝ Tr HH†, which is
  SU(2)_R-invariant. A declared SU(2)_R-breaking H term was not tested. One family.
- **C uses two scales.** D5 is taken at its T2 GW point at μ*. The doublet is taken at its own scale, fixed by the same
  field-to-scale ratio as D5's GW point, from the tree potential with the run couplings and the declared mass run from
  μ₀. The one-scale values and the one-loop values at the doublet's scale are reported with it. The label does not
  depend on that choice: the ratio is at least 45 at every scale between μ* and μ₀ (§3). At κ = 1.10 both vacua sit
  near the EFT ceiling.
- **The global searches** use finite start sets, with far starts included. The one-scale searches at μ* carry the
  bidoublet referee's S1 caveat: far valleys there are one-scale objects.
- **Only lightness by tuning** with the record's quartics, plus the exchange, is tested. An extra bidoublet quartic
  cannot rescue it (§3, §6). A different portal, or an SU(2)_R-breaking H term, that makes the up-type doublet the
  lighter one at D5 is outside the check.
- **Step 2 (case a) was not computed.** Its indications from the check's flows (the negative up-type quartic at
  κ = 1.00, and the down-type portal at D5's crossing) are in §4.

## 8. Record updates

- **The bidoublet test's NOTE §7:** a dated pointer to this folder, with step 1's correction (the spectral cross term
  is 4, not 2) and the vacuum check's result.
- **The vacuum-bit loop:** a LEDGER line in the referee's short form:
  "Exchange route, both couplings: the up-type doublet is the heavier at D5 in the whole window, and tuning it light
  by a declared mass destabilises D5 (tree level for any phi quartic; GW case at kappa = 1.00-1.10). It fails TARGET
  sec. 4's light up-type doublet in the mass-tuning class. MODEL-BUILDING."
- Both were applied on 21 Oct at the author's request, in the commit that adds this note. No record file is touched.

## 9. Referee and dispositions

The referee's report is `working/referee.txt` (21 Oct), with checks r0–r5 and its own potential (`rcommon.py`) in
`working/referee_checks/`. Runs spoiled by a referee bug are kept and say so in their names.
- **Protocol:** compliant. Every prefix, pin, witness and freeze hash agrees. The code is unchanged since each freeze,
  and no file outside this folder was modified. Steps 2–3 contributed only `fd23_common.py`'s code.
- **Both frozen labels stand**, with every deciding number reproduced independently: FLIP-ABOVE-WINDOW (step 1) and
  DOUBLET-DEEPER (the vacuum check).
- **Counts:** 3 MUST-FIX, 6 SHOULD-FIX and 12 MINOR items, all accepted and applied.

| item | disposition |
|---|---|
| M1, the H-only tree minimum conserves electric charge | Accepted. §3 replaced: SU(3) × U(1), with U(1) = T3L + T3R − (B−L)/2 conjugate to U(1)_EM; up to a Weyl rotation, D5 with the bottom-type doublet condensed. TV N4 corrects the frozen expectation. §1 notes it. |
| M2, no bidoublet quartic rescues the tuned top doublet; k² < 16Qd is not sufficient | Accepted. §3 gives D5's second saddle (its flat SU(2)_R orbit). §6's rescue bullet replaced: the condition is k_u ≤ k_d, the flip at κ ≥ 2. §7 states that the tree H mass is SU(2)_R-invariant and that an SU(2)_R-breaking H term was not tested. |
| M3, the conclusion overreaches | Accepted. §0, §6 and §8 use the referee's wording: within the mass-tuning class, with the untested classes named. |
| S1, C7's "deeper" states | Accepted (§3): one wall point and two far one-scale objects. C7 does not bear on the label. |
| S2, the κ = 1.00 magnitudes | Accepted (§0, §3, §6): reported as "at least 44.9 and 49.0 at every scale with a tree vacuum", with the magnitudes marked as pinned by 1/d_u. The headline is 69 to 171, at least 45. |
| S3, scale robustness | Accepted (§3, §7): the referee's five-scale table, the structural reason and the κ = 1.10 EFT-ceiling caveat. |
| S4, step 3 an inference | Accepted (§4): tagged [I; C, ref], with the referee's self-consistent scan (NO-GW-TUNED in all four cases). |
| S5, the D_E identity | Accepted (§0, §2): Tr D_E⁴ = 2 Tr(M†M)², [C, ref]. |
| S6, the two additions | Accepted (§3, §6). The bottom-doublet test is kept as [A; outside the frozen check], with the referee's 80-field confirmation at κ = 1.05 and 1.07, its failure at 1.10 and SU(2)_R stability. The quartic rescue is marked [A; C, ref] and refuted at tree level and in the GW case. |
| m1 "70" → "69" | Accepted (§0, §3, §6). |
| m2 "D5's rank-one direction" at 1.10 | Accepted (§0, §2): a rank-one H direction degenerate with D5. |
| m3 TV N2/N3 figures | Accepted (TV N4; §5): C-part wall times 15–57 min, flows alone about 10–35 min; 432.4 MB; 21 nodes plus t*. |
| m4 S23 N2's exit 127 | Accepted (S23 N4; §5). |
| m5 fd23_task.py's docstring cites D11 | Accepted (S23 N4): recorded; the frozen file is left unedited. |
| m6 the printers are not hashed | Accepted (the files list). |
| m7 TV R6's name list | Accepted (TV N4). |
| m8 "a convention factor" | Accepted (§3): the ratio is convention-free; the parent used 2k. |
| m9 d_eff at the would-be tuned point | Accepted (§3). |
| m10 the B table's H columns | Accepted: `tv_tables.py` changed (diff in `dev/`); the table is regenerated, with a note on κ = 1. |
| m11 k_d(t*) for case (a) | Accepted (§4). |
| m12 the criterion for losing D5's GW point | Accepted (§3): term/depth 3.3, 4.9, 1.40, 2.25, 11.4 and 12.4 against about 1.2. |
