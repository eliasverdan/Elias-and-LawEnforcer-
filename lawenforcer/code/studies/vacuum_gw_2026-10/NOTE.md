# The end-to-end vacuum test with no tree mass term: a Gildener–Weinberg reading

*19–20 Oct 2026. Brief: "Freeze and run the scale-invariant version of the end-to-end test: the su(8)-adjoint exchange
with no tree mass term, RG-improved on the whole arena. Does the rank-one orbit go flat first, is D5 the
Gildener-Weinberg vacuum, and how wide is the band?"*

**Status: frozen, run (runs 1 and 2), refereed in two passes. The first found 3 MUST-FIX, 7 SHOULD-FIX and 11 MINOR
items, all accepted (§9). The second, a dispositions check, found all 21 applied and 4 new MINOR items, also applied.
Uncommitted.**

- **Files** (all in `working/`).
  - **Frozen protocol:** `GW_FROZEN.txt`, with post-run notes N1–N4.
    - The frozen prefix's sha256 is 13cb0c2f…55dd. A witness file holding the hash and the time (18:59:39) was written
      to the session scratchpad before any run.
    - The text was not committed before the run (N3).
  - **Code:** `gw_common.py` (potentials, flows, searches), `gw_run.py` (driver), `gw_run2_edges.py` (run 2) and
    `gw_deps.py`.
    - `e2e_common.py`, `e2e_run.py` (its starts) and the record engine `ro_common.py` are imported unchanged.
    - Pre-fix copies and both diffs (N1, N2) are in `dev/`.
  - **Runs:**
    - run 1, part 1 (`gw_run1_part1_FAILED_q4_summary_keyerror_output.txt`): K, T1 and K7, then a Q4 logging bug
      (N1);
    - run 1, part 2 (`gw_run1_part2_output.txt`): Q4, T2, Q5 and LABELS;
    - run 2 (`gw_run2_output.txt`, `gw_run2.json`): the upper edges with the radial refinement fixed (N2);
    - results: `gw_run1.json`, then `gw_run2.json`;
    - development pass of the K checks: `gw_rundev1_output.txt`.
  - **Referee:** `referee.txt` (two passes), with its checks r1–r8 in `referee_checks/`.
- **Tags:** [R] record, [C] computed here, [C, ref] computed by the referee, [A] derived, [I] inference.

## 0. Result

**Frozen verdict: INSIDE**, on the frozen arena: the 72-dim Majorana field H, with the bidoublet held at φ = 0 [C].
D7_GW holds at κ_ref = 1.07 in both treatments, inside bands well over 0.005 wide. After the radial fix (N2, run 2):

| treatment | band | width | fails below (reason) | fails above (reason) | κ_ref margins |
|---|---|---|---|---|---|
| T1, one RG step | [1.0331, 1.0963] | 0.063 | 1.0325 (OTHER-FIRST: the (6,1,1) sextet) | 1.0969 (NO-GW: the EFT ceiling) | −0.037, +0.026 |
| T2, resummed | [1.0075, 1.1019] | 0.094 | 1.005 (NOT-GLOBAL: the C4 decuplet) | 1.1038 (NO-GW: the EFT ceiling) | −0.063, +0.032 |

**The brief's three questions, on the frozen arena (φ = 0):**

- **Does the rank-one orbit go flat first?** Yes, inside both bands. D5 is the first direction whose running quartic
  reaches zero.
  - The running also picks the orientation within the orbit: at the crossing, E's quartic exceeds D5's by +0.0069 to
    +0.053.
  - Below the band a colour-breaking state goes first, or wins on energy. In T1 it is the maximally spread
    (6,1,1) sextet; in T2 it is the colour-rank-4 decuplet C4 = I₄ ⊗ uuᵀ.
- **Is D5 the Gildener–Weinberg vacuum?** Yes.
  - Along D5 there is an interior radial minimum with V < 0 and positive curvature, inside the EFT domain.
  - The 54-start arena search at the GW scale finds nothing lower. The referee confirmed this at κ_ref with 200 (T1)
    and 140 (T2) more starts and with fixed-radius sphere scans.
  - This is robust in T2: the one-loop identity dQ/dt = 2B holds to 10⁻⁷, and the GW radius moves by under 5 % across
    ±½ e-fold.
  - T1 holds only at the frozen scale (§3): it violates the identity by a factor of 2–4.4, and at μ* e^{−1/2} its GW
    point leaves the EFT domain except for κ of about 1.051–1.070.
- **How wide is the band?** 0.063 (T1) and 0.094 (T2).
  - The upper edge is the EFT ceiling: the generated Majorana mass reaches the matching scale. It is not 8/7, and it
    depends on the EFT-domain convention at the 10⁻³ level (§8).
  - The lower edge is set by a competitor. That competitor depends on the treatment, in value and in kind.
  - κ_ref's margins are at least 0.026. The two-loop yardstick derived for the GW edges is about 0.006 (§8).

**On the declared sector's full scalar space the answer changes (referee M3; §6).** Classical scale invariance applies
to the bidoublet too, and the running drives it unstable:
- At D5 one bidoublet doublet is exactly massless at μ₀. Its portal coefficient along D5 runs negative at once below
  μ₀: −0.340 per unit ρ² at T2's crossing, for κ_ref.
- At D5's GW point that doublet has m² = −8.0 × 10⁻³ μ₀², a PS-scale tachyon.
- A mixed D5-plus-doublet direction goes flat before D5 at every κ checked (T2: κ_ref, 1.005, 1.0075; T1: κ_ref,
  1.033125). In T1's running the pure bidoublet does too, for κ below about 1.085.

So with the whole declared sector classically scale-invariant, the vacuum is not D5 with φ = 0: the doublet would
condense at the PS scale. Holding φ = 0 needs a declared bidoublet mass term of at least about 8 × 10⁻³ μ₀² (T2,
κ_ref), and through the portal that mass feeds an H mass comparable to the whole GW depth (§6). The test therefore
shows a Majorana-sector mechanism on the φ = 0 slice, robust in T2. It does not show a scale-free declared sector that
selects the Standard Model vacuum.

**Against the end-to-end test** (tuned mass term, vev fixed at w; NLL band about [1.01, 1.063], κ_ref outside; referee
M2):
- There the upper edge was where the tuned m₀² turns positive. Above it, D5 lies above the symmetric point, whose energy
  V(0) < 0 is the loops' zero-point term with the positive mass. At κ_ref that point wins in every treatment (the
  fixed-order run's "rank-8 state" is this point, with Majorana masses below 10⁻⁶).
- With no mass term, V(0) = 0 lies above every GW minimum, so that competitor is absent, and the upper edge moves to
  the EFT ceiling.
- The lower-edge competitor of the end-to-end test, the C4 decuplet (its edge 1.007–1.014), is the same as T2's here
  (1.005–1.0075).

**The scale (reported).** At κ_ref the generated Majorana mass is M_N = 2.05 × 10¹⁴ GeV in T2 (4.4 × 10¹⁴ in T1).
Across the T2 band it runs from 3.3 × 10¹² to about 9 × 10¹⁴ GeV. The record's M_N = 1.479 × 10¹⁴ GeV falls at
κ = 1.0645 (T2) or 1.0375 (T1). κ is declared and the scale depends exponentially on it, so this is not a test.

**Status: model building**, with the exchange and classical scale invariance both declared, and a bidoublet mass term
needed on top (§7).

## 1. What was frozen

- **The sector.** The end-to-end test's declared sector: the su(8)-adjoint exchange at one coupling κ, on the 72-dim
  linear arena, one family.
  - The difference: no mass term at the matching scale μ₀ = Λ, for H or for the bidoublet.
  - In the mass-independent scheme the masses then stay zero at every scale, so all scales are generated.
  - The arena holds the bidoublet at φ = 0, as in the end-to-end test; it enters only through its loop (frozen scope).
- **The Gildener–Weinberg (GW) criteria.** The quartic form R(q) = V₄(q)/|q|⁴ runs toward the IR.
  - The D5 crossing t_D5 is where D5's quartic reaches zero.
  - FIRST: at t_D5 no arena direction is already negative (a 54-start sphere multi-start).
  - GW: along D5, V_eff = V₄ + V₁ at μ* = μ₀ e^{t_D5} has an interior radial minimum inside the EFT domain (Majorana
    masses below μ₀), with V < 0 and positive curvature.
  - GLOBAL: a 54-start arena multi-start of V_eff at μ* finds nothing lower off D5's orbit.
- **Two treatments.**
  - T1: one RG step, with the loops at the matching-scale couplings (as end-to-end referee r6).
  - T2: the resummed RK4 flow, with the loops at the run couplings (as end-to-end referee r7).
- **The label** at κ_ref is INSIDE if D7_GW holds in both treatments, inside a band at least 0.005 wide.
- **The expectation recorded before the run:** a band of roughly 1 < κ < 8/7, with κ_ref inside and κ setting the PS
  scale.
  - κ_ref inside: borne out.
  - The upper part: over-optimistic, because the EFT ceiling cuts the band at about 1.10.
  - The lower edge: matched in T2 but not in T1.

## 2. Validation [C; C, ref]

All frozen checks pass (run 1; the development pass gives the same numbers).

| check | what | result |
|---|---|---|
| K1 | the engine tensor λ₀(κ) reproduces the analytic tree with no mass term | 4.5 × 10⁻¹⁶ |
| K2 | β is quadratic in κ (P + κQ + κ²R) | 1.8 × 10⁻¹⁵ |
| K3 | T1 reproduces the end-to-end A4 one-step Q_D5 at κ = 1.07 | 4.7 × 10⁻¹⁶ |
| K4 | T2 reproduces end-to-end referee r7's resummed Q_D5, Q_C4, g and yM at κ = 1.07 | exact |
| K5 | the loop pieces at t = 0 equal e2e_common's | ≤ 3.5 × 10⁻¹⁵ |
| K6 | the analytic gradients (T1, T2, R) | ≤ 1.0 × 10⁻⁷ |
| K7 | the numerical GW radius at κ_ref (T1) equals the analytic one | 9.4 × 10⁻¹⁶ |
| K8 | at t = 0 the sphere search finds the tree minimum (rank one at 1.07, the spread at 0.98) | exact to 12 digits |

The referee independently reproduced the following.
- The labels, intervals and reason codes, from the files (r1).
- T1's FIRST at its lower edge, with 568 new starts (r2, r2b).
- The one-loop pieces, with its own generators and CW sums, to ≤ 4 × 10⁻¹⁴ (r3a).
- GLOBAL at κ_ref in T1 (200 new starts and fixed-radius spheres, r3) and in T2 (140 new starts and spheres, r4b).
- T2's flows, with its own RK4 step pattern, at κ_ref, 1.005, 1.0075 and 1.101875: crossings within 1.1 × 10⁻⁶,
  g to 10⁻⁸ and yM to 4 × 10⁻⁹ (r4a, r4c).
- The T2 identity dQ_D5/dt = 2B to 1.3 × 10⁻⁷ (r4b).
- That the Majorana Yukawa runs U(8)-shaped, so T2's single yM(t) is exact (r8).

## 3. T1: one RG step [C]

**Band: [1.0331, 1.0963]**, with κ_ref inside. The lower edge is bisected to 6 × 10⁻⁴; the referee's
interpolation puts it near 1.0327. The upper edge is bisected to 6.25 × 10⁻⁴ in run 2 (N2).

| κ | outcome | t_D5 | μ*/μ₀ | R_E − R_D5 | ρ*/μ* | V_D5^GW | M_N (GeV) | arena on D5 |
|---|---|---|---|---|---|---|---|---|
| 0.990–1.0325 | OTHER-FIRST (the sextet) | −5.09 to −3.62 | — | +0.020 to +0.016 | — | — | — | — |
| 1.0331 | D7 | −3.598 | 0.0274 | +0.0158 | 3.09 | −1.8 × 10⁻⁷ | 1.25 × 10¹⁴ | 50/54 |
| 1.040 | D7 | −3.340 | 0.0354 | +0.0149 | 3.09 | −5.9 × 10⁻⁷ | 1.62 × 10¹⁴ | 51/54 |
| 1.050 | D7 | −2.963 | 0.0516 | +0.0135 | 3.00 | −3.0 × 10⁻⁶ | 2.29 × 10¹⁴ | 53/54 |
| **1.070** | **D7** | **−2.222** | **0.108** | **+0.0106** | **2.72** | **−6.3 × 10⁻⁵** | **4.36 × 10¹⁴** | **53/54** |
| 1.090 | D7 | −1.520 | 0.219 | +0.0076 | 2.47 | −1.0 × 10⁻³ | 7.98 × 10¹⁴ | 54/54 |
| 1.095 | D7 | −1.354 | 0.258 | +0.0069 | 2.42 | −2.0 × 10⁻³ | 9.23 × 10¹⁴ | 54/54 |
| 1.0956 (run 2) | D7 | −1.334 | 0.263 | +0.0068 | 2.41 | −2.1 × 10⁻³ | 9.40 × 10¹⁴ | 54/54 |
| 1.0963 (run 2) | D7 | −1.313 | 0.269 | +0.0067 | 2.41 | −2.3 × 10⁻³ | 9.57 × 10¹⁴ | 54/54 |
| 1.0969 (run 2)–1.1425 | NO-GW (minimum beyond the EFT domain) | −1.29 to −0.008 | 0.27 to 0.99 | +0.007 to 0 | — | — | — | — |
| 1.145 | UV | — | — | — | — | — | — | — |

- **Inside the band D5 goes flat first at every κ**, and the running tilts the rank-one orbit toward D5.
  - The δ-scan at κ_ref rises monotonically from 0 (D5) to +0.0106 (E).
  - The one-loop potential at the vacuum leans slightly the other way: V₁(E) − V₁(D5) = −1.4 × 10⁻⁴ at κ_ref, against
    a tree tilt of about +3 × 10⁻⁴.
  - The non-D5 arena endpoints sit at the C4 decuplet's own shallow ray minimum (|q| = 0.017 against D5's 0.417,
    V/V* < 10⁻⁴). These are genuine local minima of a near-flat direction, far above D5's point (referee r3).
- **The lower edge is the maximally spread (6,1,1) sextet,** H = Ω ⊗ ε with Ω a colour symplectic form: sextet fraction
  1, eight equal Takagi values, colour marginals ¼, weak marginals ½.
  - At 1.0325 its R at D5's crossing is −1.89 × 10⁻⁴; its own crossing is at −3.6114 against D5's −3.6209.
  - The decuplet point H ∝ 1₈ is not the competitor (R = +1.4 × 10⁻² there).
- **The upper edge is the EFT ceiling.** D5 still goes flat first up to 8/7. But the GW vev sits about e^{0.9}–e^{1.1}
  above μ*, so the Majorana mass reaches the matching scale at the edge. Above it the radial minimum lies beyond the
  EFT domain. At κ ≥ 8/7 D5's quartic is already negative at μ₀ (UV).
- **At κ_ref:** t_D5 = −2.2216 (μ* = 0.108 Λ = 1.06 × 10¹⁴ GeV), ρ* = 0.2949, V = −6.27 × 10⁻⁵, M_N = 4.36 × 10¹⁴ GeV.
- **T1 is the cruder treatment (referee S1).**
  - At the flat point, RG invariance requires dQ_D5/dt = 2B with B from the mass spectrum at the same couplings. T1's
    one-step slope is the β function at μ₀, so 4R₁/(2B) = 1.98 at κ_ref, 3.0 at 1.05 and 4.4 at the lower edge.
  - Hence d ln ρ*/dt ≈ −1.0 at κ_ref: ρ* moves by a factor of about e^{∓1/2} per ±½ e-fold in μ.
  - At μ* e^{−1/2} the GW point stays inside the EFT domain only for κ of about 1.051–1.070; κ_ref just misses (radius
    0.64753 against the end 0.64747). At μ* e^{+1/2} the upper edge moves to 1.0996 (r5b, r5c).
  - So T1's D7 at κ_ref holds at the frozen scale only. The robust half of INSIDE is T2.

## 4. T2: the resummed flow [C]

**Band: [1.0075, 1.1019]**, with κ_ref inside. The lower edge is bisected to 2.5 × 10⁻³ and the upper edge to
1.9 × 10⁻³ in run 2 (N2).

| κ | outcome | t_D5 | μ*/μ₀ | R_E − R_D5 | ρ*/μ* | V_D5^GW | M_N (GeV) | arena on D5 |
|---|---|---|---|---|---|---|---|---|
| 1.000 | OTHER-FIRST (C4 decuplet) | −6.914 | 0.00099 | +0.058 | — | — | — | — |
| 1.005 | NOT-GLOBAL (C4 decuplet, 9.7 % deeper) | −6.603 | 0.00136 | +0.055 | 1.70 | −4.6 × 10⁻¹³ | 2.8 × 10¹² | 2/54 |
| 1.0075 | D7 | −6.445 | 0.00159 | +0.053 | 1.72 | −8.8 × 10⁻¹³ | 3.3 × 10¹² | 52/54 |
| 1.010 | D7 | −6.285 | 0.00186 | +0.052 | 1.73 | −1.7 × 10⁻¹² | 3.9 × 10¹² | 52/54 |
| 1.020 | D7 | −5.635 | 0.00357 | +0.045 | 1.79 | −2.5 × 10⁻¹¹ | 7.9 × 10¹² | 52/54 |
| 1.030 | D7 | −4.979 | 0.00688 | +0.038 | 1.86 | −3.8 × 10⁻¹⁰ | 1.6 × 10¹³ | 52/54 |
| 1.050 | D7 | −3.717 | 0.0243 | +0.027 | 1.98 | −7.4 × 10⁻⁸ | 6.2 × 10¹³ | 52/54 |
| **1.070** | **D7** | **−2.602** | **0.0741** | **+0.017** | **2.08** | **−8.0 × 10⁻⁶** | **2.05 × 10¹⁴** | **53/54** |
| 1.100 | D7 | −1.280 | 0.278 | +0.008 | 2.13 | −2.0 × 10⁻³ | 8.3 × 10¹⁴ | 54/54 |
| 1.1019 (run 2) | D7 | −1.211 | 0.298 | +0.0074 | 2.13 | −2.7 × 10⁻³ | 8.92 × 10¹⁴ | 54/54 |
| 1.10375–1.1425 | NO-GW (minimum beyond the EFT domain) | −1.14 to −0.008 | 0.32 to 0.99 | +0.007 to 0 | — | — | — | — |

- **The lower edge.** At κ = 1.005, D5 still goes flat first and has its GW point.
  - But the C4 decuplet (four equal Takagi values, colour marginals ¼, weak (1, 0)) has a tree quartic only slightly
    positive at μ*. The loops pull its ray minimum 9.68 % below D5's GW point (−5.07 × 10⁻¹³ against −4.62 × 10⁻¹³, at
    ρ/μ* = 1.80 against 1.70), and 49 of 54 starts end below D5 off its orbit.
  - At 1.0075 its ray minimum is 33 % above D5's (−5.9 × 10⁻¹³ against −8.8 × 10⁻¹³), and no start ends on it.
  - At 1.000 the same state goes flat before D5. Its own crossing lies between the last node (t = −6.5) and D5's
    crossing (−6.91); it was not located more precisely (G6 asked for it).
  - This is the near-degenerate case the GW argument leaves to the loops. The referee confirmed both sides of the edge
    with its own flows and spectrum (r4b, r4c).
- **At κ_ref:**
  - t_D5 = −2.6024 (μ* = 0.0741 Λ = 7.2 × 10¹³ GeV), ρ* = 0.1538, V = −8.0 × 10⁻⁶, yM(μ*) = 1.366,
    g = (0.5547, 0.5429, 0.5261), M_N = 2.05 × 10¹⁴ GeV.
  - D5 was the lowest of the 16 light starts at every RK4 node before the crossing.
  - The δ-scan rises monotonically from D5 to E (+0.0174). V₁(E) − V₁(D5) = −5.7 × 10⁻⁶ at ρ*, against a tree tilt of
    about +3.9 × 10⁻⁵.
- **Consistency:**
  - the step check moves t_D5 by 2.5 × 10⁻⁶ (h = −0.25 against −0.5);
  - the instantaneous slope dQ_D5/dt at the crossing equals 2B = 0.0572 to 10⁻⁷ (referee r4b), the one-loop identity at
    Q = 0;
  - with μ = μ* e^{+1/2} and μ* e^{−1/2} the GW point holds, at ρ* = 0.1607 and 0.1522 (against 0.1538).

## 5. Reported: fixed order with no mass term (Q4), and Q5 [C]

- **Q4:** the end-to-end fixed-order potential with m₀² = 0 (e2e_common unchanged, at μ₀), on T1's grid without
  bisection.
  - D7 holds from 1.020 to 1.090.
  - At 1.015 and below the result is NOT-GLOBAL: the C4 decuplet lies below D5, as in T2.
  - At 1.11 and above the result is NO-GW.
- **Q5:**
  - the T2 step check: |dt_D5| = 2.5 × 10⁻⁶;
  - the δ-scans, loop differences and scale variations: §3 and §4;
  - the κ at which M_N = 1.479 × 10¹⁴ GeV: 1.0375 (T1) and 1.0645 (T2), log-interpolated between D7 points; reported,
    not a prediction.

## 6. The bidoublet [C, ref; A]

The frozen arena holds φ = 0 and puts the bidoublet only into the loop. The referee followed it in the running (r4b–r4d,
r6, r6b).

- **Along D5 at μ₀,** the bidoublet mass matrix per unit ρ² is 0 (×4) and 1/(2b) = 1.145 (×4). The zero is the
  doublet left massless by the product vacuum.
- **In T2,** that eigenvalue k runs negative at once:
  - −0.069 after the first step (t = −0.43), reaching −0.340 at κ_ref's crossing;
  - −0.81 and −0.79 at the lower edge (1.005, 1.0075), and −0.178 at 1.101875.
  - At D5's GW point for κ_ref the doublet has m² = −8.0 × 10⁻³ μ₀² (|m| = 8.8 × 10¹³ GeV). That is larger in
    magnitude than the GW radial curvature (5.4 × 10⁻³).
- **In the (D5, doublet) plane** the quartic is Q ρ⁴ + (k/2) ρ²φ² + d φ⁴. It is negative somewhere once Q < k²/(16d),
  so whenever k < 0 it turns negative strictly before Q_D5 reaches zero [A].
  - On the full 80-field sphere at T2's crossing for κ_ref, min R = −1.91 × 10⁻² at a mixed direction (φ share 0.45,
    H part rank one); 159 of 160 starts end negative.
  - At 1.005 and 1.0075 the values are −8.4 × 10⁻² and −8.0 × 10⁻² (φ shares 0.83 and 0.81).
  - The pure bidoublet quartic is still positive at T2's crossing (+4.4 × 10⁻³). It is the mixed direction that comes
    first.
  - The referee estimates that the plane turns negative between t = −0.5 and −1.7, at least 0.9 e-folds before D5.
- **In T1's running on all 80 fields** (T1's own loops use the tree portal, which hides this):
  - k = −0.379 at κ_ref's crossing;
  - the pure bidoublet quartic crosses zero at t_φ = −1.686 for every κ, so it goes flat before D5 for κ below about
    1.085;
  - the full sphere has min R = −2.3 × 10⁻² (κ_ref) and −5.3 × 10⁻² (1.033125).
- **Consequences.**
  - On the declared sector's full scalar space, D5 with φ = 0 is a saddle at the GW point, and it is not the first flat
    direction. The doublet would condense at the PS scale.
  - Holding φ = 0 needs a declared positive bidoublet mass of at least about |k| ρ*² = 8 × 10⁻³ μ₀² (T2, κ_ref), so scale
    invariance would hold for H only.
  - Through the portal (16π² dm_H²/dt ⊃ (2/b) m_φ²) that mass induces m_H²(μ*) of about −6 × 10⁻⁴ μ₀² (referee
    estimate, legs neglected). At ρ* that term (−1.4 × 10⁻⁵) exceeds the whole GW depth (−8.0 × 10⁻⁶).
  - So "every scale is generated" does not survive at O(1).
  - The three-family test reported a bidoublet tachyon as a caveat (its §10). Here no checked point of the T2 band is
    tachyon-free.
  - *Pointer added 21 Oct 2026:* the frozen, refereed bidoublet test (`notes/vacuum_gw_bidoublet_2026-10/`, its §0)
    refines these estimates: m_th = 8.46 × 10⁻³ μ₀² at D5's GW point (κ_ref), and an induced m_H²(μ*) of
    −4.0 × 10⁻⁴ μ₀², 0.63 of the leading-log estimate above. See §7's follow-up item.

## 7. What it means [I]

- **What the test shows.** With the bidoublet held at φ = 0 and no H mass term, the declared exchange makes D5 the GW
  vacuum of the Majorana arena for a band containing κ_ref, robustly in T2.
  - Which direction condenses becomes a question of order (which quartic reaches zero first) rather than an energy
    comparison at a tuned scale.
  - The PS-breaking loops in the running pick the orientation, D5 against E. The orientation test's mass-independent
    reading is the physical one here, because there is no cutoff to read it with.
  - In the end-to-end version, the upper edge came from the tuned mass term (M2's mechanism). Without it, the upper
    edge moves to the EFT ceiling, and κ_ref comes inside.
- **What it does not show.** That the declared, classically scale-invariant sector as a whole selects the Standard
  Model vacuum. Its own running drives the doublet that D5 leaves massless tachyonic, and a mixed D5–doublet direction
  condenses first (§6).
  - Keeping φ = 0 needs a bidoublet mass term. That breaks scale invariance in the scalar sector, and its induced H mass
    is of the order of the GW depth.
  - The scale-free reading therefore trades the Majorana sector's fragility for the electroweak doublet's: the hierarchy
    problem, here in its scale-free form.
  - This connects to the record's declared doublet splitting (START_HERE's list of declared inputs). D5 makes one
    doublet massless at tree level, and the running then decides its sign.
- **Status.** Model building throughout: the exchange (κ in a band), classical scale invariance for H, and on top a
  bidoublet mass term. Nothing here derives D5 from the bundle; the relevant door is still H13.
- **X21 and X22.**
  - Consistent with X21: for κ ≤ 1 the tree minimum is not rank one, and the first flat direction is a colour-breaking
    state (the sextet in T1, the C4 decuplet in T2). Without the exchange (κ = 0) is not probed here.
  - This test is X22's mechanism (Majorana-direction criticality under classical scale invariance) with the exchange
    added, and X22's "unprotected" applies unchanged: the GW minimum survives a positive H mass only below
    5.0 × 10⁻⁴ μ₀² at κ_ref in T2.
- **A follow-up that would settle the full sector:** a frozen test with the bidoublet in the arena. Its two cases would
  be (a) classical scale invariance for H and φ, to see where the mixed direction takes the vacuum, and (b) a declared
  bidoublet mass at the minimum that keeps φ = 0 stable, to see whether D5's GW point and the band survive the H mass
  it induces.
  - *Run on 20 Oct 2026* as `notes/vacuum_gw_bidoublet_2026-10/` (frozen, refereed in two passes; its §0 and §7).
    - Case (a), PHI0-NOWHERE: on the full sector the vacuum is mixed wherever a GW vacuum exists inside the EFT (D5
      plus the light doublet for κ = 1.010–1.070, the C4 decuplet plus the doublet for κ ≤ 1.0075, no GW vacuum
      from 1.100), so electroweak symmetry breaks at the PS scale.
    - Case (b), RESCUED on [1.07, 1.1019] after its diagnostic P1: keeping φ = 0 needs a bidoublet mass
      m_φ² ≈ (0.3–0.65 μ₁)² (robust for κ = 1.0175–1.1019, marginal at 1.010, none below; 1.015 unchecked). For
      κ ≤ 1.07 the induced H mass term then outweighs the GW depth, so the PS scale is set by the declared mass.

## 8. Scope and limits

- **The arena holds φ = 0** (frozen). On the full scalar space the conclusions change (§6).
- **One renormalisation scale at the GW point** for the whole arena.
  - T1's single step violates the GW identity and is scale-sensitive (§3).
  - T2 is stable to a few per cent (§4).
  - The derived two-loop yardstick for the GW edges is about 0.006 at T2's upper edge. It is δt_D5 = δQ/(dQ/dt) with
    δQ ≈ 0.015, mapped through d ln ρ*/dκ ≈ 37. T1's scale uncertainty is larger than that.
- **The upper edge is the EFT ceiling, and it is soft.**
  - The grid end and the wall use the matching-scale yM in both treatments; with T2's run yM the T2 edge would move up
    by about 0.0013.
  - With the wall factor 0.95 or 1.00 instead of 0.98, T1's edge moves to 1.0952 or 1.0970.
  - Near the edge the Majorana mass is within a few per cent of the matching scale, where the mediators matter, so the
    edge marks the end of this description, not a failure of D5.
- **Classical scale invariance is declared.** Its protection against the mediators' thresholds (X22) is not computed.
  The bound above (m_H² < 5.0 × 10⁻⁴ μ₀², m < 2.2 × 10¹³ GeV, at κ_ref in T2) is what it must meet.
- **The mediators' mixed gauge–mediator loops are not included** (E2E R7: they are PS- but not U(8)-invariant, of order
  g²κ/16π² ≈ 2 × 10⁻³ times group factors).
  - That is the size of the orientation gap at T2's crossing (0.017) and a sizeable fraction of B (0.029).
  - The same thresholds generate the H mass that must stay below the bound.
- **One family, one loop, Landau gauge.**

## 9. Referee and dispositions

Referee: `working/referee.txt` (19–20 Oct), with checks r1–r8 in `working/referee_checks/`; stopped or cut-short runs
are kept and say so in their names. It found 3 MUST-FIX, 7 SHOULD-FIX and 11 MINOR items, all accepted.

| item | disposition |
|---|---|
| M1, the upper edges a grid artefact (G7's refinement skipped at the grid end) | Accepted. Code fixed (N2, `dev/radial_refinement_fix_diff.txt`); run 2 reruns the three affected entries and their neighbours and continues the bisections; edges, widths and margins corrected (§0, §3, §4). |
| M2, the comparison with the end-to-end test | Accepted. Its upper edge is where the tuned m₀² turns positive and the symmetric point (V(0) < 0) wins; that competitor is absent with no mass term; the lower-edge C4 decuplet is shared (§0, §7). |
| M3, the bidoublet goes tachyonic; D5 is not first flat on the full scalar space | Accepted. The answers restricted to the frozen φ = 0 arena; the bidoublet numbers reported (§6); "fits a light doublet" withdrawn; the needed bidoublet mass and its induced H mass stated (§6, §7); follow-up named (§7). |
| S1, T1 violates the GW identity; its κ_ref D7 holds at the frozen scale only | Accepted (§0, §3, §8). |
| S2, the yardstick derived for GW edges | Accepted (§8). |
| S3, T1's lower-edge competitor is the (6,1,1) sextet | Accepted (§0, §3); the competitors differ by treatment in kind. |
| S4, the scale "right order" remark | Accepted: removed; numbers kept as a report (§0). |
| S5, X21, X22 and the mediator thresholds | Accepted: X21 phrased as consistency for κ ≤ 1; X22 quantified (the H-mass bound); E2E R7 cited (§7, §8). |
| S6, the EFT-domain convention | Accepted (§8). |
| S7, protocol hygiene | Accepted (N3): the frozen text was not committed before the run; the next test's will be. |
| m1–m11 | Accepted: the orientation-gap range (§0); the instantaneous T2 slope (§4); "the PS-breaking loops" (§7); G6's missing own-crossing report at T2 κ = 1.000 (§4); Q4's competitor named (§5); margins after M1 (§0); the e2e NOTE's "rank-8 state" is the symmetric point (a dated pointer there, applied 20 Oct); the part-2 log name (N1); the κ(M_N) interpolation bracketed by D7 points (§5); the non-D5 arena endpoints are the C4 decuplet's shallow ray minimum (§3); T2's lower-edge numbers and "49 of 54" read as starts ending below D5 (§4). |

**Pointer in the end-to-end note (applied 20 Oct, in the commit that adds this note):** a dated pointer in
`notes/vacuum_e2e_2026-10/NOTE.md` §0 saying that its fixed-order "rank-8 state" at κ_ref is the symmetric point
(referee m7). No record propagation.

**Second pass** (dispositions check, appended to `referee.txt`, 20 Oct): all 21 dispositions applied correctly (m7 as a
proposal). Run 2 reproduces the referee's r5 and r4b values at the three affected points, and the new bands agree with
its continuum edges. Four new MINOR items, all applied:
- n1: N2's section reference and the status line (N4);
- n2: §6's comparison of a negative induced H mass with the bound for a positive one, dropped;
- n3: "robust in T2" in §0;
- n4: the doublet splitting cited as the record lists it (§7).
