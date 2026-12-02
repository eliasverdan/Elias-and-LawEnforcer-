# Test TSC: the spectral relations at the two-step corner -- frozen protocol (30 November 2026)

*Written at the author's request of 30 Nov ("do the fixes and the two-step test first"), from the whole-construction
review (`notes/construction_review_2026-11-30/SYNTHESIS.md` §5 B.1; REVIEW_L3 W2). Main session. To be refereed before the
freeze; frozen before any read-out of M_t or M_h from the model; results appended below the marker, verdict first.
Code: `scripts/tsc_common.py`, `scripts/tsc_boxes.py`, `scripts/tsc_run.py`; Test A's engine `scripts/pt_engine.py`
(frozen with Test A, imported unchanged). Refereed before the freeze (`notes/test_tsc_2026-11-30/referee_prefreeze.txt`,
ACCEPT WITH CORRECTIONS; all MUST and SHOULD items applied or disclosed, `DISPOSITIONS_prefreeze.txt`).*

## 0. Question and status

- **What was excluded.** Test A (`RESULTS_2026-09-24_predictive_tests.md`; BIG Prop. num:prop:spectral, tree node J1,
  grade E) imposes the spectral boundary conditions at the cutoff Λ, g₄ = g_L = g_R = g, y_t = 2g/√(3+n),
  y_ν = √n y_t, f = 2g and the spectral quartics, with Pati–Salam running down to m_R (one-step breaking), fits n to
  M_h and finds M_t = 181.3 ± 0.6 GeV: excluded against 172.57 ± 0.29. That is Test A's primary, 'composite' carrier
  (4,1,2). Test A's secondary model (A.5: complex bidoublet plus (10,1,3) ⊕ (6,1,1)) gave M_t = 190 GeV at one step
  (`RESULTS_2026-09-24` l.390–391). **This test uses the (10,1,3) carrier** (its descendant Δ_R(1,1,3) below M_C), so the
  like-for-like one-step baseline is **190 GeV**, not 181.3.
- **What was not checked.** One-step breaking is an uncounted, open premise (node I2). The obstruction audit lists "the
  two-loop sum-rule M_t on the two-step line" as NOT CHECKED, "expected to stay high, by quasi-fixed-point focusing"
  (`notes/obstruction_audit_2026-10-28/NOTE.md` l.502).
- **The corner.** On the two-step line PS → G₃₂₂₁ (at M_C) → SM (at m_R) with the strict-K2 minimal content, the point
  where g₃ = g_{B−L} = g_L = g_R meet is fixed by the measured couplings alone (Lemma br:lem:threecoupling; two loops:
  m_R = 3.236 × 10¹⁰, M_C = 2.315 × 10¹⁵ GeV, g = 0.5385, obstruction audit's data line). Putting Λ = M_C there gives the
  spectral relations with **no free scale**: n fitted to M_h gives a sharp M_t.
- **The question.** Does the construction's own excluded number, M_t from the spectral relations, survive on the
  two-step line at this corner?

## 1. Model

### 1.1 Premises

Test A's model and readings (three families; complex bidoublet with the declared splitting; the reduced field set;
the spectral boundary conditions at Λ; tree-level matching), with **two changes** (referee M1): the s-carrier is Test A's
secondary (10,1,3) carrier (A.5), not its primary (4,1,2); and **two-step breaking**, PS → G₃₂₂₁ at M_C = Λ, G₃₂₂₁ → SM
at m_R. Between m_R and M_C the content is the strict-K2 minimal G₃₂₂₁ content: bidoublet Φ(1,2,2)₀,
Δ_R(1,1,3) and Δ_L(1,3,1) with B−L = 2, three families (b = (−7, −7/3, −7/3, 7) for (g₃, g_L, g_R, g_{B−L}), B−L
normalised as SU(4), charge √(3/8)(B−L)). The SU(4)-breaking scalars and the coloured parts of the decuplets are taken
at M_C. As in Test A, the scalar sector is reduced to h (the radial mode of h_u) and s (the radial mode of the neutral
component of Δ_R, here a (1,1,3) of G₃₂₂₁); Δ_L enters the gauge running only. This is a declared choice (referee S3):
LR parity at Λ would give Δ_L a Majorana Yukawa f_L = f to the left leptons, which would add 1/2 f_L² to β(y_ν) and
feed y_t; it is dropped here, as in Test A's reduced field set. Also as in Test A (yuk2_f = False), the Majorana
coupling f is left out of the two-loop gauge feedback (minor m1).

### 1.2 Boundary conditions at Λ = M_C

g₃ = g_{B−L} = g_L = g_R = g; y_t = 2g/√(3+n); y_ν = √n y_t; f = 2g; λ_h = 4g²(3+n²)/(3+n)², λ_hs = 8g²n/(3+n),
λ_s = 8g² (Test A's spectral values, `pt_engine.boundary_at_Lambda`).

### 1.3 Running

- **SM below m_R:** Test A's (`pt_engine.sm_rhs`, two loops).
- **G₃₂₂₁ between m_R and M_C** (`tsc_common.g3221_rhs`): gauge at two loops from the general formula (as the record's
  `two_step_line_2loop.py`, validated there against the SM), with two-loop Yukawa feedback (2, 3/2, 3/2, 1/2) y_t² +
  (0, 1/2, 1/2, 3/2) y_ν²; Yukawas and quartics at one loop (as Test A's PS segment):
  - y_t: 9/2 y_t² + y_ν² − (8g₃² + 9/4 g_L² + 9/4 g_R² + 1/4 g_{B−L}²);
  - y_ν: 5/2 y_ν² + 3 y_t² + 1/2 f² − 9/4 (g_L² + g_R² + g_{B−L}²);
  - f: 4f² + 2y_ν² − (9/2 g_R² + 9/4 g_{B−L}²);
  - λ_h: Test A's (the bidoublet carries no colour or B−L);
  - λ_hs: λ_hs[12λ_h + 6λ_s + 8λ_hs + 6y_t² + 2y_ν² + 2f² − 6C₂(h) − 6C₂(s)] − 4f²y_ν² + 3g_R⁴;
  - λ_s: 18λ_s² + 8λ_hs² + λ_s(4f² − 12C₂(s)) − 4f⁴ + 9g_R⁴ + 18g_R²g_{B−L}² + 27/2 g_{B−L}⁴;
  - C₂(h) = 3/4(g_L² + g_R²), C₂(s) = 2g_R² + 3/2 g_{B−L}².
- **Derivation of the new coefficients.** The Yukawa gauge terms are −3[C₂(ψ₁) + C₂(ψ₂)] with C₂(Q) ∋ 4/3 g₃², 3/4 g²,
  (1/24) g_{B−L}²; C₂(L) ∋ 3/4 g², (3/8) g_{B−L}². The quartic boxes and C₂(s) are computed numerically from explicit
  generators with the general one-loop formula (`tsc_boxes.py`). Its overall normalisation is calibrated on the SM Higgs
  box 3/8[2g⁴ + (g² + g′²)²] (three coupling points), after which it reproduces **all four** of Test A's PS coefficients
  for the (10,1,3) carrier (a₄₄ = 45/2, a₄R = 18, a_RR = 9, h_RR = 3) and both Casimirs exactly (control K-T1).
  The calibration factor is empirical; the referee's independent hand derivation (vector mass matrix, Coleman–Weinberg
  μ-independence) gives the same G₃₂₂₁ coefficients (minor m5).

### 1.4 Matching and read-out

At μ = m_R: 1/g₁² = (3/5)/g_R² + (2/5)/g_{B−L}², g₂ = g_L, g₃ continuous, y_t continuous, λ_SM = λ_h − λ_hs²/λ_s
(Test A's primary: tree-level, all heavy states at m_R). Pole masses from the MS-bar couplings at μ = M_t by Test A's
inverse Buttazzo formulas (`pt_engine.invert_pole`), PDG 2024 inputs (Test A's).

## 2. Procedure

1. For each n, solve (ln m_R, ln(M_C/m_R), α_U⁻¹) so that g₁, g₂, g₃ at M_t equal Test A's targets (two-loop,
   self-consistent with the Yukawa trajectory; residual < 10⁻⁸).
2. Scan n ∈ [0, 3] in steps of 0.1; every sign change of M_h(n) − 125.20 GeV is solved by Brent's method; at each root
   record M_t, m_R, M_C, g, the couplings at m_R, the largest |coupling| on the G₃₂₂₁ segment and min λ_s.
3. A root is **admissible** if on the G₃₂₂₁ segment every |Yukawa| ≤ √(4π) and every |quartic| ≤ 4π, and λ_s > 0 at m_R.

## 3. Decision rules

- ΔM_t = M_t(root) − 172.57 GeV. Test A's theory allowance is ±0.6 GeV and the measurement ±0.29; combined 0.67 GeV.
- **PASS:** an admissible root with |ΔM_t| ≤ 2.0 GeV (about 3σ combined).
- **TENSION:** the best admissible root has 2.0 < |ΔM_t| ≤ 4.0 GeV.
- **FAIL:** the best admissible root has |ΔM_t| > 4.0 GeV.
- **NO-FIT:** no admissible root in [0, 3].
- If there are several admissible roots, the verdict reads the best one and every root is reported.
- **Resolution at this corner (referee M3).** Running the SM alone from the data, λ_SM(m_R = 3.24 × 10¹⁰) = +0.0115 /
  0.0000 / −0.0122 for M_t = 170.57 / 172.57 / 174.57, so dλ_SM(m_R)/dM_t ≈ −0.0059 per GeV: the PASS window
  |ΔM_t| ≤ 2 GeV is |λ_SM^model(m_R)| ≲ 0.012. At Λ, λ_h − λ_hs²/λ_s = 4g²(3 − n²)/(3+n)² is the difference of two terms
  of about 0.3 near n = √3, so under tree-level matching a few-per-cent one-loop threshold moves M_t by 1–2 GeV. Test
  A's ±0.6 GeV allowance is inherited, not re-derived here. Therefore: a PASS at 1–2 GeV is **not resolvable** against
  threshold corrections, a PASS is conditional on their size, and a FAIL above 4 GeV is robust. Variant V-TH± shows the
  size of the effect.
- The 0.1 grid can miss two roots inside one cell (a near-tangency; minor m3); the scan rows are reported so that such a
  cell is visible. The self-consistent read-out bracket is 150–220 GeV (Test A's: 150–200; harmless, minor m4).

## 4. Variants (reported; they cannot change the verdict)

| id | change |
|---|---|
| V-SC | M_t, M_h read out at the self-consistent scale μ = M_t^pole (Test A's non-verdict alternative) |
| V-GL1 | one-loop gauge running in the G₃₂₂₁ segment |
| V-AS± | α_s = 0.1180 ± 0.0009 |
| V-TH± | λ_SM(m_R) shifted by ±0.005 at matching (a stand-in for one-loop threshold corrections; referee S1) |
| V-UP1, V-UP2, V-UP3 | Λ = M_C e^ρ, ρ = 1, 2, 3, with Test A's PS segment (content 'general', `pt_engine.ps_rhs`) from Λ to M_C and the matching g₃ = g_{B−L} = g₄ at M_C; the corner condition is then g₄ = g_L = g_R at Λ. Disclosed (referee S2, m2): the
'general' content lacks Δ_L's parent (10,3,1) and the SU(4) breaker (15,1,1), so the running above M_C is not the content
that descends to the G₃₂₂₁ segment, and perturbativity is not checked on that PS segment. Trend only. |

## 5. Controls

- **K-T1** (`tsc_boxes.py`): the SM box at three points, Test A's four PS coefficients and both Casimirs reproduced;
  output archived in `notes/test_tsc_2026-11-30/`.
- **K-T2** (in the run): the G₃₂₂₁ one-loop b-vector equals (−7, −7/3, −7/3, 7), and the general-formula code
  (`tsc_common.coeffs`) on the SM content gives b = (41/10, −19/6, −7) and the SM two-loop matrix
  [[199/50, 27/10, 44/5], [9/10, 35/6, 12], [11/10, 9/2, −26]].
- **K-T3:** the gauge fit alone (no M_t, M_h read-out) reproduces the record's corner within 1 %: done before the
  freeze, m_R = 3.2433e10 / 3.2387e10, M_C = 2.3155e15 / 2.3212e15, g = 0.53844 / 0.53845 at n = 1 / 2, against
  3.236e10, 2.315e15, 0.5385.

## 6. Priors (before any read-out)

FAIL 0.75 (the record's expectation: y_t near its quasi-fixed point stays high; the corner shortens the PS segment and
lengthens the G₃₂₂₁ one, whose QCD coefficient 8g₃² is smaller than Pati–Salam's 45/4 g₄², which pushes y_t(m_R) the
other way, so the sign is not obvious); TENSION 0.15; PASS 0.10.

## 7. What it can and cannot conclude

- A PASS would be the first number fixed by the construction's own relations (with two-step breaking declared and its
  SU(4) breaker added) that survives: under rule R5 it lowers no count by itself, but it would move node J1 from "E" to
  "E at one step; passes at the two-step corner".
- A PASS must not be over-read. At this corner the data put λ_SM(m_R) ≈ 0 (the Higgs-parity coincidence already noted in
  the obstruction audit, NOTE l.212; Higgs parity itself was declined, SPEC K2′). So the M_h fit in effect pins
  λ_SM^model(m_R) ≈ 0, and M_t then tests y_t(m_R) against 0.5216 (±0.011 per 2 GeV). A PASS is also conditional on
  threshold size (§3).
- A FAIL or TENSION closes the spectral relations on the two-step line at the corner; V-UP shows the trend above it.
  The comparison with one step is against 190 GeV (same carrier), with 181.3 GeV (Test A's primary carrier) also given.
- Not covered: reading P of Test SRB, Test C's Planck-scale quartics, threshold corrections, other two-step contents.

## 8. Implementation

`tsc_run.py` calls `tsc_common.startup` (refuses unless the frozen-prefix sha256 equals `tsc_common.EXPECTED_SHA`),
prints the sha256 of the scripts and of `pt_engine.py`, runs controls K-T2, K-T3, the primary scan and roots, then the
variants. Each ROOT line logs y_t(m_R) and λ_SM(m_R). The primary and each variant are exception-protected, and the log
is written as it runs. Outputs `results/tsc_run_run1_output.txt` and `.json`.

(Results follow below; nothing above this line was edited after the run.)

## Freeze record (30 Nov 2026, before any M_t/M_h read-out)

- frozen prefix sha256: `a478fd026725b219bbdaae73b4c732adfc8838011f78c1e27d7f9efa57b7f632`
- sha256 `tsc_common.py`: `2c71c44eb5667b2bdefda3f8d9bbf6e92b0b95f90d1937b2d11738d6ed556776`
- sha256 `tsc_run.py`: `34a8adac7bd47de5fc3523466756ad411b4f0f4027c4c327181d154a51634bdb`
- sha256 `tsc_boxes.py`: `3401791de643c6de39f7e3b663050ef1d824a1cf56f0c9f4bd6aab447d8902ac`
- sha256 `pt_engine.py`: `726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777`
- Python: `Python 3.12.14`

## Results, run 1 (30 Nov 2026)

**VERDICT: FAIL.** At the two-step corner (Λ = M_C) the spectral relations give **M_t = 184.4 GeV** (ΔM_t = +11.9 GeV,
one admissible root, n = 1.733), against 172.57 ± 0.29. Same carrier at one step: 190 GeV; Test A's primary carrier at
one step: 181.3 GeV. Two-step breaking at the corner lowers the same-carrier value by about 6 GeV and leaves it about
12 GeV high, three times the FAIL cut. Every variant fails.

Output: `results/tsc_run_run1_output.txt`, `results/tsc_run_run1.json` (run under the frozen prefix a478fd02…; the
script hashes printed at start-up, to stdout only and so not in the archived output, equal the freeze record; the
results referee recomputed them). The results section was refereed (`notes/test_tsc_2026-11-30/referee_results.txt`,
ACCEPT WITH CORRECTIONS, no MUST items); its wording and scope corrections are applied below.

| run | n (root) | M_t | ΔM_t | M_t(sc) | m_R | M_C | g | y_t(m_R) | λ_SM(m_R) | label |
|---|---|---|---|---|---|---|---|---|---|---|
| PRIMARY | 1.7329 | 184.432 | +11.86 | 183.83 | 3.240e10 | 2.320e15 | 0.53845 | 0.5887 | −0.0794 | **FAIL** |
| V-GL1 | 1.7306 | 184.572 | +12.00 | 183.96 | 2.801e10 | 3.191e15 | 0.53672 | 0.5910 | −0.0800 | FAIL |
| V-AS+ | 1.7388 | 185.007 | +12.44 | 184.37 | 3.012e10 | 2.481e15 | 0.53837 | 0.5897 | −0.0808 | FAIL |
| V-AS− | 1.7270 | 183.857 | +11.29 | 183.29 | 3.488e10 | 2.168e15 | 0.53853 | 0.5877 | −0.0780 | FAIL |
| V-TH+ | 1.7533 | 184.242 | +11.67 | 183.65 | 3.240e10 | 2.320e15 | 0.53845 | 0.5875 | −0.0779 | FAIL |
| V-TH− | 1.7126 | 184.621 | +12.05 | 184.01 | 3.240e10 | 2.320e15 | 0.53845 | 0.5899 | −0.0808 | FAIL |
| V-UP1 | 1.7253 | 184.798 | +12.23 | 184.18 | 3.404e10 | 1.010e15 | 0.53734 | 0.5904 | −0.0823 | FAIL |
| V-UP2 | 1.7191 | 185.175 | +12.61 | 184.53 | 3.571e10 | 4.396e14 | 0.53625 | 0.5923 | −0.0854 | FAIL |
| V-UP3 | 1.7143 | 185.565 | +13.00 | 184.91 | 3.740e10 | 1.914e14 | 0.53516 | 0.5943 | −0.0886 | FAIL |

Controls: K-T2 PASS (G₃₂₂₁ b; SM b and two-loop matrix), K-T3 PASS (n = 1, 2). All roots admissible (max |Yukawa|
1.08, max |quartic| 2.32, λ_s(m_R) ≈ 0.76 > 0). One sign change of M_h(n) − 125.20 in every scan (no near-tangency cell).

Reading.
- **The failure is in y_t, not in the Higgs fit.** The root sits at n ≈ √3, where the tree-level λ_SM(Λ) ∝ 3 − n² is
  near zero, as §3 anticipated. But y_t(m_R) = 0.589, against the 0.522 that the data need at this m_R (§7). The excess
  is the quasi-fixed-point focusing the obstruction audit expected. λ_SM(m_R) = −0.079 is not a defect of the fit: with
  M_t at 184 the SM running from M_t up to m_R makes λ negative there.
- **Threshold stand-in.** V-TH± (λ_SM(m_R) ± 0.005) moves M_t by only ∓0.19 GeV. The M_h fit re-adjusts n (V-TH+:
  Δn = +0.020), which cancels about 70 % of the shift in the matched λ_SM (Δλ_match = +0.0015), and dM_t/dn ≈ −9.5 GeV.
  The §3 estimate converted a λ shift into an M_t shift along the data's λ–M_t line; inside the model the n refit absorbs
  most of it. Closing a 12 GeV gap needs about −11 % on y_t(m_R) (the model gives about 1 GeV per 1 % of y_t). That is
  large for a one-loop threshold, though this is asserted, not computed. At tree level it is excluded only by a premise:
  matching y_t continuously assumes the light doublet is pure h_u (Test A's declared choice, held fixed here). A light
  doublet with an h_u component of about 0.89 would close the gap.
- **V-UP (content caveat of §4).** The V-UP runs mostly insert a Pati–Salam segment below an almost fixed Λ (2.3 → 3.8 ×
  10¹⁵ GeV) while M_C falls to 1.9 × 10¹⁴; M_t rises slightly (184.8 → 185.6 for ρ = 1–3). Moving away from the corner
  in this direction does not help.
- **Conclusion.** Within the scope of this test, the spectral relations fail at the two-step corner as they do at one
  step. The scope: the (10,1,3) carrier (not Test A's primary (4,1,2)); strict-K2 minimal content below M_C;
  tree-level matching with the light doublet = h_u; the reduced field set with Δ_L's f_L dropped (dropping it removes a
  positive term in β(y_ν) that would feed y_t upward, so the FAIL is conservative in that respect); one-loop running
  of Yukawas and quartics on the G₃₂₂₁ segment. Node J1 stays "E"; the two-step line at the corner is checked in this
  scope. Priors were FAIL 0.75 / TENSION 0.15 / PASS 0.10.

**Post-hoc lead (not a result; noted after the run, from the referee's r1).** The construction's own light benchmark
doublet, h = (0.87130, 0.000535, 0.013644, −0.490564) in the basis (Φ_u, Σ_u, Φ_d, Σ_d), is not pure h_u: its Φ_u
component is 0.871, close to the ≈0.89 that would close the gap. The naive product 0.589 × 0.871 = 0.513 against the
needed 0.522 suggests M_t near the measured value. This is **not** evidence. The M_h fit, the quartic matching (the light
doublet's quartic is then a combination of the bidoublet couplings, not λ_h alone) and the Σ_u contribution to y_t would
all change. The benchmark itself came from fits that used M_t. Whether the doublet composition is fixed independently of
M_t has to be settled first. Any test of this would have to be a new protocol, frozen before read-out.

**Lead closed (same day, provenance check; no new computation).** The record already settles it, and no protocol is
written:
- *Under the spectral action mixing cannot help.* Test SRB (`notes/sum_rule_breaking_2026-11-20/DISPOSITIONS_SRB.txt`,
  R1, re-derived by its referee to 4e-16) shows that every canonically normalised light direction in the span of the
  bidoublet and the (15,2,2) obeys Σ_f y_f(h)² = 4g², whatever its composition. The sum rule constrains the light Higgs
  itself. It is imposed at Λ, so it holds at the two-step corner as well. Under the faithful reading (P), the bottom mass
  fixes sin β ≈ 0.013 (R3). A fit needs reading Q or Qp, which add a non-spectral normalisation of h_d (one or two
  inputs). Qp fits at cos β = 0.873 (R2).
- *The 0.871 is that fit.* H_b's cos β = 0.8713 (tan β = 0.5632; up column u = (0.9999998, 0.0006)) belongs to the
  light-Higgs benchmark, a different and declared-input model (sextet, Σ, its own m_R = 4.5 × 10¹³ and Λ_b = 1.375 × 10¹⁵
  GeV). Its third-family fit solves y from m_t (`RESULTS_2026-11-29_testSR0` §2), so M_t is an input there; it is the same
  ≈0.87 that Qp needs. The coincidence is circular.
- DISPOSITIONS_SRB already lists "bidoublet mixing" under DO NOT RE-OFFER. The scope line "light doublet = h_u" in the
  Conclusion stands, and is not a loophole under the spectral action.
