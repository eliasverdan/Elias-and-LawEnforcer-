# Planck-scale tests P (asymptotic safety) and Q (multiple-point principle), with the vacuum record VA: frozen protocol (24 September 2026)

*Pre-registered before any computation. Everything above the marker line at the end of this protocol is frozen.
Results are appended below it; deviations from the protocol are recorded there as deviations, and the verdict under
the frozen rules is always reported first.*

*Drafted as `PROTOCOL_DRAFT_2026-09-24_planck_scale_tests.md` and approved by the author on 24 September 2026
("approved, freeze it and run the controls"). The only change at freezing is this title and header, which replaced
the draft's status lines.*

*Companion: `notes/contour_question_2026-09-24.md` (scoping only; nothing in it is part of this protocol).*

## 0. Purpose, rules and inputs

The 24 Sep tests (`RESULTS_2026-09-24_predictive_tests.md`) excluded the constrained spectral Pati–Salam (PS) model.
- Once M_h is fitted it predicts M_t = 181.7 ± 0.6 GeV (A).
- Planck-scale vanishing quartics combined with the spectral Yukawas give 176.9 ± 0.8 GeV (C.1).
- Both failures trace to the spectral Yukawa–gauge sum rule 3y_t² + y_ν² = 4g² at Λ.

On 24 Sep the author asked for one protocol with two Planck-scale variants. It keeps the construction's content and
replaces the spectral Yukawa and scalar boundary data by a Planck-scale principle:
- **P, asymptotic safety** (Shaposhnikov–Wetterich form, arXiv:0912.0208). The scalar quartics are irrelevant at the
  gravitational fixed point and vanish at the transition scale k_tr.
- **Q, the multiple-point principle** (Froggatt–Nielsen form, hep-ph/9511371). As P, and in addition the light-Higgs
  direction has a second vacuum at k_tr, degenerate with ours, so β_λh(k_tr) = 0.
- **VA, vacuum alignment** (recorded, not decisive). With the quartics starting at zero at k_tr, does the running alone
  make the declared Standard-Model-preserving vacuum of Δ the minimum?

Retained from test A, and why:
- **The model (A.1):** its content, reduced coupling set, beta functions, matching, doublet splitting and neutrino
  estimate.
- **The gauge condition g₄ = g_L = g_R at Λ (A.2 step 1).**
  - This is the gauge part of the spectral boundary data.
  - It is what any single invariant form on so(6,4) ⊃ so(6) ⊕ so(4), or any simple group containing PS, would give.
  - It is not what failed in A.
  - Keeping it means any change from A and C.1 comes from the Yukawa and scalar boundary data alone. S3 (§5) drops it.

Dropped: the spectral Yukawa relations (y_t = 2g/√(3+n), y_ν = √n y_t and f = 2g at Λ) and the spectral quartic
relations.

Rules.
1. Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker line).
2. Scripts:
   - `scripts/pl_*.py`, each checking this protocol's frozen-prefix hash at start-up;
   - `scripts/pt_engine.py` is imported unchanged, and its own start-up check (which refers to the 24 Sep protocol) is
     not called.

   Logs: `results/pl_*_runN_output.txt`, one per run; failed runs are kept.
3. A variant that is not in the variation set may be reported, but it cannot change a verdict.
4. Every quantitative verdict states its theory uncertainty as defined here, not as chosen afterwards.

Inputs.
- §0 of the 24 Sep protocol, unchanged:
  - PDG 2024 masses and α_s;
  - Buttazzo et al.'s NNLO formulas (55) and (57)–(60) at μ = M_t, and their inversion;
  - M̄_Pl = 2.435 × 10¹⁸ GeV;
  - the engine targets eqs. (61e) and (64).
- **Neutrino target** (new).
  - m₃ = 0.050 eV: normal ordering with m₁ → 0, with A.1's aligned third-family estimate taken to saturate it.
  - Variation: 0.058 eV, the largest m₃ compatible with Σm_ν < 0.12 eV in normal ordering.

## 1. Model (common to P, Q and VA)

- **Content and running.** As A.1.
  - Content (the primary composite one): the complex bidoublet Φ ∈ (1,2,2) and Δ ∈ (4,1,2), with the declared ν_R-line
    vacuum.
  - Reduced couplings: g₄, g_L, g_R, y_t, y_ν, f, λ_h, λ_hs, λ_s.
  - Loop orders: two-loop PS gauge; one-loop PS Yukawa and quartic; two-loop SM, three-loop in W5.
  - Above Λ every coupling continues with the PS beta functions up to k_tr, as in C.1.
- **Matching at m_R.** As A.1:
  - tree gauge matching;
  - the singlet removed with λ = λ_h − λ_hs²/λ_s;
  - N removed with the Weinberg operator.
- **Gauge.**
  - (m_R, Λ, g) from g₄ = g_L = g_R = g at Λ, as in A.2 step 1.
  - Iterated with each variant's Yukawa solution until the relative change is below 10⁻⁸.
  - Where M_t is an output (Q), the input couplings at μ = M_t are evaluated at the predicted M_t, iterated to
    self-consistency.
- **Dirac structure.**
  - n ≡ y_ν²/y_t² = 1 at μ = m_R.
  - Reason: an SU(4)-singlet bidoublet gives M_ν^D = M_u at the PS scale.
  - The 126-type admixture that moves n away from 1 would be an extra input; S1 scans it.
- **Majorana coupling.** f is fixed by the neutrino target: m_ν3^min(f) = 0.050 eV, using A.1's formula with η_W
  computed.
- **Scale.** k_tr = M̄_Pl.
- **Consistency** (required in P and Q). Otherwise the variant is INCONSISTENT.
  - A solution of the conditions exists with f ∈ (0, √(4π)).
  - Every coupling is perturbative on [M_t, k_tr]: |λ_i| < 4π, and y_t, y_ν, f < √(4π).
- **Stability.**
  - Conditions: λ_h > 0, λ_s > 0 and λ_hs > −√(λ_h λ_s) on [m_R, k_tr); the SM quartic on [M_t, m_R].
  - In P they are recorded, as in A.
  - In Q, λ_h ≥ 0 on [m_R, k_tr] is required, because the multiple-point principle needs the second vacuum to be a
    degenerate minimum. The rest are recorded.

## 2. Variant P: asymptotic safety

- **Boundary conditions at k_tr.** λ_h = λ_hs = λ_s = 0. This is C.1's quartic condition; what differs from C.1 is the
  Yukawa sector.
- **Unknowns.** y_t(k_tr), y_ν(k_tr) and f(k_tr).
- **Conditions.**
  - M_t^pole = 172.57 GeV, by inverting Buttazzo eq. (57);
  - n(m_R) = 1;
  - the neutrino condition.
- **Prediction.** M_h, from λ(M_t) by inverting eq. (55).
- **Procedure.**
  1. For trial Yukawas at k_tr: run down with the quartics starting at zero, match at m_R, and run the SM to M_t.
  2. Solve the three conditions.
  3. Iterate the gauge fit.
  4. Report M_h^pred, together with y_t, y_ν and f at k_tr and at m_R, M_N, m_R, Λ and the quartics at m_R.

## 3. Variant Q: the multiple-point principle

- **Boundary conditions at k_tr.** λ_h = λ_hs = λ_s = 0 and β_λh = 0.
  - β_λh is A.1's one-loop PS beta function.
  - With the quartics zero, the condition reads 6y_t⁴ + 2y_ν⁴ = (3/8)[2g_L⁴ + 2g_R⁴ + (g_L² + g_R²)²] at k_tr.
- **Unknowns.** y_t(k_tr), y_ν(k_tr) and f(k_tr).
- **Conditions.** β_λh(k_tr) = 0, n(m_R) = 1, and the neutrino condition.
- **Predictions.** M_t and M_h, with no free parameter beyond the gauge data, n = 1 and the neutrino target.
- **Procedure.** As P, with M_t now an output.

## 4. VA: vacuum alignment from Planck-zero quartics (recorded, not decisive)

- **Field.** The linear Δ ≡ X ∈ M_{4×2}(ℂ) (16 real components), with quartic
  V₄ ⊃ α (tr X†X)² + β_X tr((X†X)²).
  - At fixed |X|, rank one (the ν_R line, stabiliser SU(3) × SU(2)_L × U(1)_Y) is the minimum iff β_X < 0.
  - The equal-singular-value configuration, which breaks colour, is the minimum iff β_X > 0.
  - Boundedness needs α + β_X > 0 in the first case and α + β_X/2 > 0 in the second.
  - On the ν_R line, λ_s = α + β_X.
- **Running.**
  - One loop, from α = β_X = 0 at k_tr down to m_R, along P's and Q's solutions.
  - It uses the general formula in the engine header, evaluated on explicit 16 × 16 real generators of SU(4) × SU(2)_R.
  - Included: gauge terms, scalar loops of X, and the Majorana fermion loop.
- **Majorana extension** (declared ansatz).
  - Off the ν_R line the Majorana masses are taken as M_{N,k} = f s_k, with s_k the singular values of X.
  - On the ν_R line this is A.1's f.
  - Its contribution is reported separately.
- **Omitted** (declared). The bidoublet portals, which reach the shape of X only at second order.
- **Reading.**
  - ALIGNED if β_X(m_R) < 0 and α(m_R) + β_X(m_R) > 0; MISALIGNED otherwise.
  - ROBUSTLY MISALIGNED if the gauge-plus-scalar part alone is misaligned. The fermion loop cannot rescue that case,
    because the Majorana loop favours equal spectra (the Schur convexity of the lock theorem).
- **Why it is not decisive.**
  - The Majorana extension is an ansatz.
  - The field space is the linear one, not the spectral cone of the 22 Sep running study
    (`RESULTS_2026-09-22_cone_rg_flow.md`).

## 5. Secondary reports (not decisive)

- **S1, the Dirac admixture.** n(m_R) ∈ {0, 0.5, 1, 1.5, 2, 2.5, 3}. Report:
  - M_h(n) for P;
  - (M_t, M_h)(n) for Q, and the A-style fit n* to M_h = 125.20 GeV with M_t(n*).
- **S2, what the construction adds.** The Standard Model alone under the same conditions:
  - P_SM: M_h with λ(k_tr) = 0 at k_tr = M̄_Pl, given M_t;
  - Q_SM: control Q.0.

  Report Δ_PS = M_h(P) − M_h(P_SM), and the corresponding differences for Q.
- **S3, no spectral input at all.** P and Q with the gauge condition replaced by left–right parity at m_R (g_L = g_R
  there, and no Λ). m_R then follows from the SM couplings alone.

## 6. Variation set (defines Δ_th)

Each variant re-solves its conditions and recomputes the predictions. Δ_th(X) = max over W1–W9 of |X_variant − X_central|.
- **W1.** k_tr = M̄_Pl/10 and 10 M̄_Pl (two variants).
- **W2.** PS gauge running at one loop (A's V1).
- **W3.** Matching scale m_R/3 and 3m_R (A's V2).
- **W4.** s and N removed at their computed masses (A's V3).
- **W5.** SM running at three loops (A's V4).
- **W6.** α_s = 0.1171 and 0.1189 (A's V5).
- **W7.** The ± theory terms of Buttazzo eqs. (55) and (57) at their signed extremes (A's V6).
- **W8.** Neutrino target 0.058 eV.
- **W9 (P only).** Planck-scale offset: λ_i(k_tr) = +0.003 and −0.003 for all three quartics (two variants).
  - This is a proxy for the finite fixed-point value.
  - In the Standard Model it corresponds to about ±1 GeV in M_h (Buttazzo eq. (61e)).

## 7. Controls (must pass before a P or Q verdict counts)

- **K-PL1.** The import is intact: C.0 is reproduced, M_h[λ(1.22 × 10¹⁹ GeV) = 0] = 128.77 GeV within 0.01 GeV.
- **K-PL2.** The new driver reproduces C.1's central result with the spectral Yukawa relations switched back on:
  n* = 2.5796 and M_t = 176.85 GeV, within 0.01 GeV.
- **Q.0.** The Standard-Model multiple-point point.
  - λ(μ*) = β_λ(μ*) = 0 at μ* = 1.22 × 10¹⁹ GeV, with the two-loop SM β_λ, gives (M_t, M_h).
  - It must lie on Buttazzo eq. (64)'s absolute-stability line within 1 GeV in M_h.
- **K-VA.** VA's gauge terms, restricted to the ν_R line, reproduce to 10⁻¹⁰:
  - the engine's hand-derived boxes for λ_s (a₄₄, a₄R, a_RR);
  - its anomalous dimension 12 C₂(s).

## 8. Decision rules

- **P-H.**
  - PASS if P is consistent and |M_h^pred − 125.20 GeV| ≤ 2 × 0.11 GeV + Δ_th(M_h).
  - FAIL if P is inconsistent, or if the deviation exceeds that bound.
  - INCONCLUSIVE if Δ_th(M_h) > 5 GeV.
  - The P verdict is ALIVE, DEAD or INCONCLUSIVE, with P-H.
- **Q-T.**
  - PASS if Q is consistent and |M_t^pred − 172.57 GeV| ≤ 2 × 0.29 GeV + Δ_th(M_t).
  - FAIL otherwise.
  - INCONCLUSIVE if Δ_th(M_t) > 5 GeV.
- **Q-H.** As P-H, with Q's M_h.
- **Q verdict.** ALIVE if Q-T and Q-H both PASS; DEAD if either FAILs; INCONCLUSIVE otherwise.
- **VA.** ALIGNED, MISALIGNED or ROBUSTLY MISALIGNED, recorded for P's and Q's solutions.

## 9. Stated priors (before running)

These use back-of-envelope estimates made while drafting; none was computed.
- **Controls pass:** about 95 %.
- **P-H PASS:** about 30 %.
  - The Standard Model alone lands at 128.8 GeV (C.0).
  - The PS threshold −λ_hs²/λ_s lowers M_h, and y_ν = y_t above m_R raises it. The net sign is not known.
- **Q-T PASS:** about 15 %.
  - A one-loop estimate of β_λh = 0 at n = 1 gives y_t(k_tr) ≈ 0.40.
  - About 0.37 is needed for M_t = 172.6 GeV, so M_t would come out a few GeV high.
- **Q ALIVE:** about 10 %.
- **VA ALIGNED:** about 15 %.
  - For the linear (4,1,2), a tree-level estimate of Tr M_V⁴ suggests the gauge loops are shape-blind at g₄ = g_R, and
    favour rank one only through g₄²(g₄² − g_R²).
  - The Majorana loop favours equal spectra, and the seesaw fixes f near 0.6.

## 10. What these tests can and cannot conclude

- **P ALIVE.** One prediction (M_h given M_t) from the construction's content and the asymptotic-safety condition.
  - Most of the credit is asymptotic safety's.
  - The construction's share is the PS threshold and the neutrino Yukawa, which S2 isolates as Δ_PS.
- **Q ALIVE.** Two predictions (M_t and M_h), with no free parameter beyond the gauge data, n = 1 and the neutrino
  target.
  - That would be a predictive completion.
  - It would not derive the vacuum, the family number or flavour.
- **DEAD.** Excludes that Planck-scale principle for the minimal content.
  - n ≠ 1, or extra states, would be new inputs.
  - S1 shows how far n would have to move.
- **VA.** Whether Planck-zero boundary data can make the declared vacuum dynamical in the linear field. Not decisive.
- **Not addressed.** The value of the cosmological constant.
  - The principle behind Q assumes the vacuum energy vanishes; it does not explain it.
  - The question of how the gravitational path integral is rotated to Euclidean form is scoped separately.

## 11. Implementation (for the reviewer)

- **`pl_common.py`.** The hash check, and drivers built on the engine's `ps_rhs`, SM running, `match_ps_to_sm`,
  `invert_pole`, `diagnostics` and gauge fit. The unknowns sit at k_tr instead of the spectral relations sitting at Λ.
- **Run scripts.** `pl_controls.py` (K-PL1, K-PL2, Q.0 and K-VA), `pl_P_run.py`, `pl_Q_run.py` and `pl_VA_run.py`.
- **New physics code.** Only VA's: the (4,1,2) quartic tensor and its one-loop beta function on explicit generators.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 24 September 2026, at freezing)

- Prefix sha256, up to and including the marker line:
  `31f5796ce167de4cb7f971bb493fd8db6de68944b3f9303d007ff241fd3c5fa0`.
- The draft `PROTOCOL_DRAFT_2026-09-24_planck_scale_tests.md` had sha256
  `b11bfa4bd50ee8c2d2afcf4fb7fe91eca8f6561e6e4406892be65c8262aad641` before the header change. It was never
  committed.
- The scripts `scripts/pl_*.py` check the prefix hash at start-up.
- Interpreter: the Codex 3.12 runtime, the same as for the 24 Sep runs.
  - Path: `<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`.
  - Python 3.12.14, with `scripts/_deps` supplying numpy 2.5.3 and scipy 1.18.1.


## Results: controls (appended 24 September 2026, after the runs)

- **Scripts:** `scripts/pl_common.py` and `scripts/pl_controls.py`.
- **Logs:** `results/pl_controls_run1_output.txt` and `results/pl_controls_run2_output.txt`.
- **Record:** `results/pl_controls.json` (from run 2).
- **Hash check:** both runs check the frozen prefix (`31f5796c…5fa0`) at start-up, and both pass.

### Verdicts under the frozen rules: all four controls PASS, in both runs

| control | frozen criterion | result | verdict |
|---|---|---|---|
| K-PL1 | C.0 reproduced: M_h[λ(1.22 × 10¹⁹ GeV) = 0] = 128.77 ± 0.01 GeV | 128.770544 GeV, identical to the 24 Sep value (difference 0.0) | PASS |
| K-PL2 | C.1 reproduced by the new driver: n* = 2.5796, M_t = 176.85 GeV within 0.01 GeV | n* = 2.5795570 and M_t = 176.847676 GeV; the differences from the 24 Sep record are 2 × 10⁻¹⁰ and 2 × 10⁻⁹ GeV | PASS |
| Q.0 | the SM multiple-point point lies on Buttazzo eq. (64) within 1 GeV in M_h | M_t = 174.07 GeV and M_h = 131.97 GeV; eq. (64) gives 131.34 GeV, a difference of +0.63 GeV | PASS |
| K-VA | the gauge terms on the ν_R line reproduce a₄₄, a₄R, a_RR and 12C₂(s) to 10⁻¹⁰ | exact: 99/32, 9/8 and 9/8; 12C₂ = 22.5 g₄² + 9 g_R² | PASS |

### Additional checks (not frozen criteria)

- **Engine identity.** `pt_engine.py` is byte-identical to the committed 24 Sep engine (18338dc, sha256 `726a5fa3…`).
- **Driver.** Fed the spectral values at the C.1 solution, two parts of the new driver reproduce its M_t and M_h to
  10⁻⁹ GeV and its m_ν3 = 0.0848 eV:
  - the free-Yukawa start;
  - `run_point()`, the evaluation function that P and Q use.
- **VA code.**
  - The same box code gives the SM Higgs-doublet box, (3/8)[2g⁴ + (g² + g′²)²], exactly.
  - T1 and T2 agree with direct evaluation to 10⁻¹⁵.
  - The projection residuals are at most 10⁻¹⁶.

### Run 1, and why there is a run 2 (a deviation; no verdict is affected)

- **What happened.** Run 1's script also required `pt_engine.py` to match a reference hash, and folded that into the
  K-PL1 line. The frozen criterion does not include it.
- **The reference was wrong.**
  - `30c3b3ca…` is the value in the 24 Sep run-1 logs of A and C; it belongs to an intermediate draft of the engine.
  - Every 24 Sep run-2 log, and the committed file (18338dc), show `726a5fa3…`, which is what was imported.
  - Run 1 therefore printed "K-PL1: FAIL", although its own C.0 number met the frozen criterion exactly (difference
    0.0).
- **The fix.** The script now uses the committed hash and reports the identity check separately. Run 2 is otherwise
  identical in content and numbers. Both logs are kept.

### Numbers recorded for the runs to come (informational)

- **Q.0, the Standard Model alone.** The multiple-point conditions at 1.22 × 10¹⁹ GeV give M_t = 174.07 GeV and
  M_h = 131.97 GeV (Froggatt–Nielsen 1995: 173 ± 5 and 135 ± 9 GeV).
- **Gauge boxes.**
  - K-VA confirms the drafting estimate for the shape box: 16π²β_βX ⊃ 2.25 g₄²(g₄² − g_R²), which vanishes at g₄ = g_R.
  - The box for α is 16π²β_α ⊃ 0.84375 g₄⁴ + 3.375 g₄²g_R² + 1.125 g_R⁴.
- **Scalar loops.** 16π²β_α ⊃ 48α² + 48αβ_X + 12β_X², and 16π²β_βX ⊃ 24αβ_X + 24β_X².
  - The second has no α² term, so the scalar loops cannot seed a shape coupling from zero.
  - With both quartics zero at k_tr, β_X is generated only by the gauge shape box and the Majorana loop.
- **Q condition at the C.1 point.** (6y_t⁴ + 2y_ν⁴ − box_h)/box_h = +1.58 at k_tr: that point's Yukawas are far too
  large for Q.

### Status

The controls pass, so P, Q and VA may now be run. None of them has been run yet.


## Results: P, asymptotic safety (appended 24 September 2026, after the run)

- **Script:** `scripts/pl_P_run.py`, using `scripts/pl_common.py` (sha256 `d3e794ce…`).
- **Log:** `results/pl_P_run_run1_output.txt`. **Record:** `results/pl_P_run.json`. The hash check passes.
- **Driver changes after the controls' run 2**, made before any P or Q run:
  - the Dirac condition gained a target value, for S1;
  - in W4 it is imposed at M_N, where N is removed, because y_ν does not exist below M_N;
  - the left–right driver for S3 was added.

  The controls were re-run on the changed driver (`results/pl_controls_run3_output.txt`): all PASS, with identical
  numbers.

### Verdict under the frozen rules: P-H INCONCLUSIVE, so P is INCONCLUSIVE

- **Central prediction:** M_h = 123.93 GeV, against 125.20 GeV measured, a deviation of 1.27 GeV.
- **Theory uncertainty:** Δ_th(M_h) = 5.54 GeV, from W8 (the 0.058 eV neutrino target, +5.54 GeV). This exceeds the
  frozen 5 GeV limit, beyond which the protocol declares the test not predictive.
- **W3b** (matching at 3 m_R) has no solution: the solver drove f to 25 at k_tr. It is listed and excluded from Δ_th,
  as the 24 Sep C.1 script did.
- **Consistency** (required): satisfied. f lies in (0, √(4π)), and every coupling is perturbative on [M_t, k_tr].
- **Stability** (recorded, not required in P).
  - The PS potential is not bounded everywhere on the trajectory: λ_h dips to −0.0016.
  - The SM quartic is negative from m_R down to 4.0 × 10⁹ GeV, so the electroweak vacuum is metastable, as in the
    Standard Model.

### Central solution

| quantity | value |
|---|---|
| m_R, Λ, g | 3.821 × 10¹³ GeV, 1.223 × 10¹⁵ GeV, 0.5313 |
| y_t, y_ν, f at k_tr | 0.3646, 0.3695, 0.5634 |
| y_t = y_ν, f at m_R | 0.4598, 0.6665 |
| M_N | 9.45 × 10¹³ GeV = 2.47 m_R |
| λ_h, λ_hs, λ_s at m_R | −0.00025, 0.0137, 0.0154 |
| λ(m_R) = λ_h − λ_hs²/λ_s | −0.0125 |

### Variation set: shifts of M_h (GeV)

| W1a | W1b | W2 | W3a | W3b | W4 | W5 | W6a | W6b | W7a | W7b | W8 | W9a | W9b |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| +0.75 | −0.75 | −0.21 | +3.92 | no solution | +0.20 | −0.36 | +1.24 | −1.61 | +0.07 | −0.07 | +5.54 | +0.01 | −0.01 |

### Why the uncertainty is large

- **The heavy-singlet quartic starts from nothing.** With all quartics zero at k_tr, λ_s(m_R) is generated by the
  running alone: the Majorana loop raises it and the gauge boxes lower it. At the central point it is only 0.0154.
- **So the Higgs mass rests on a near-singular ratio.** The tree threshold λ_hs²/λ_s = 0.0122 is as large as the
  light quartic itself.
- **Small input changes destabilise the declared vacuum.**
  - W8 lowers f by 14 % (0.667 → 0.572 at m_R), and λ_s turns negative (−0.0094). The radial mode of the declared
    vacuum becomes tachyonic, and the threshold changes sign.
  - W3a does the same (λ_s = −0.031).
- **Both variants still count.** The frozen rules record stability in P rather than require it.
- **Post-hoc observation** (changes no verdict).
  - Without the two variants whose declared vacuum is radially unstable, Δ_th would be 1.61 GeV (W6b, α_s) and the
    PASS bound 1.83 GeV, which the deviation of 1.27 GeV meets.
  - This is not the frozen rule. The secondary reports below show the same near-singular sensitivity to other inputs.

### Secondary reports (not decisive)

- **S1, the Dirac admixture.** M_h = 126.82, 123.93, 123.58 and 117.52 GeV at n(m_R) = 0.5, 1, 1.5 and 2.
  - There is no solution at n = 2.5 or 3: the solver did not converge as f grows.
  - There is none at n = 0 either: with no Dirac neutrino mass, no f meets the neutrino target.
- **S2, the Standard Model alone.**
  - λ(M̄_Pl) = 0 with M_t = 172.57 GeV gives 128.79 GeV.
  - The construction's content lowers this by Δ_PS = −4.85 GeV.
- **S3, left–right parity at m_R instead of unification.**
  - M_h = 128.86 GeV, with m_R = 4.52 × 10¹³ GeV.
  - Here f(k_tr) = 0.46 and λ(m_R) turns positive (+0.0038).
  - The gauge assumption alone therefore moves M_h by 4.9 GeV.


## Results: Q, the multiple-point principle (appended 24 September 2026, after the run)

- **Script:** `scripts/pl_Q_run.py`, with the same `pl_common.py` (`d3e794ce…`).
- **Log:** `results/pl_Q_run_run1_output.txt`. **Record:** `results/pl_Q_run.json`. The hash check passes.

### Verdict under the frozen rules: Q-T FAIL and Q-H FAIL, so Q is DEAD

| | prediction | measured | deviation | Δ_th | bound | verdict |
|---|---|---|---|---|---|---|
| M_t | 179.37 GeV | 172.57 ± 0.29 GeV | 6.80 GeV | 2.19 GeV (W1a) | 2.77 GeV | FAIL |
| M_h | 140.41 GeV | 125.20 ± 0.11 GeV | 15.21 GeV | 4.67 GeV (W1a) | 4.89 GeV | FAIL |

- **Consistency** (required): satisfied, including λ_h ≥ 0 on [m_R, k_tr], so the second vacuum is a degenerate
  minimum.
- **Stability** (recorded): the PS potential is bounded. The SM quartic is negative from m_R down to 2.1 × 10¹² GeV.
- **Variants.**
  - W3b has no solution. It is listed and excluded, as for P.
  - W4 violates λ_h ≥ 0 below the singlet threshold, where the light quartic is the Schur complement. Its shifts are
    small (+0.19 and +0.65 GeV) and do not set Δ_th.

### Central solution

| quantity | value |
|---|---|
| m_R, Λ, g | 3.322 × 10¹³ GeV, 1.097 × 10¹⁵ GeV, 0.5319 |
| y_t, y_ν, f at k_tr | 0.3997, 0.4091, 0.7696 |
| y_t = y_ν, f at m_R | 0.4994, 0.8416 |
| M_N | 1.04 × 10¹⁴ GeV = 3.12 m_R |
| λ_h, λ_hs, λ_s at m_R | 0.0069, 0.0348, 0.1072 |
| λ(m_R) | −0.0044 |

The M_t self-consistency iteration converged in 6 steps.

### Variation set: shifts (GeV)

| | W1a | W1b | W2 | W3a | W3b | W4 | W5 | W6a | W6b | W7a | W7b | W8 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dM_t | −2.19 | +1.88 | −0.07 | +0.43 | none | +0.19 | +0.14 | −0.55 | +0.55 | −0.09 | +0.09 | +0.13 |
| dM_h | −4.67 | +4.08 | −0.16 | +3.72 | none | +0.65 | +0.08 | −0.43 | +0.43 | −0.14 | +0.14 | −0.18 |

### Reading

- **The top is what fails.**
  - The multiple-point condition fixes y_t(k_tr) ≈ 0.400 through the gauge boxes.
  - That is 10 % above the 0.365 that P needed for the measured top, and it puts M_t 6.8 GeV high.
  - The Higgs follows, at 140 GeV.
- **The scale of the second vacuum is the largest uncertainty** (W1), as expected for a condition imposed at a single
  scale.

### Secondary reports (not decisive)

- **S1, the Dirac admixture.**

  | n(m_R) | 0 | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 |
  |---|---|---|---|---|---|---|---|
  | M_t (GeV) | no solution | 184.13 | 179.37 | 172.73 | 165.75 | 159.21 | 153.29 |
  | M_h (GeV) | no solution | 153.40 | 140.41 | 123.91 | 107.66 | 93.66 | 81.94 |

  - The pre-registered A-style fit gives n* = 1.462, and at it M_t(n*) = 173.26 GeV: 0.69 GeV above the measured top
    mass.
  - Test A's spectral version of the same one-parameter fit gave 181.7 GeV.
  - See the supplementary check below.
- **S2, the Standard Model alone.**
  - Against Q.0 (at 1.22 × 10¹⁹ GeV: M_t = 174.07, M_h = 131.97 GeV), Q is higher by +5.30 and +8.45 GeV.
  - Informational, at the same scale M̄_Pl: the SM's multiple-point point is M_t = 172.47 and M_h = 128.58 GeV. The
    Standard Model alone lands on the measured top mass at this scale, with the Higgs 3.4 GeV high. The PS content at
    n = 1 moves both away.
- **S3, left–right parity at m_R.** M_t = 179.62 and M_h = 140.43 GeV, at m_R = 3.91 × 10¹³ GeV, and consistent. The
  gauge assumption barely matters for Q.


## Results: VA (appended 24 September 2026, after the run)

- **Script:** `scripts/pl_VA_run.py`. **Log:** `results/pl_VA_run_run1_output.txt`. **Record:**
  `results/pl_VA_run.json`.
- **Trajectories:** recomputed from the recorded P and Q solutions; they reproduce those solutions exactly.
- **Majorana wave-function term:** A.1's ν_R-line value, 4f² per quartic, applied to the whole multiplet. This is the
  declared implementation of the ansatz.

### Reading (recorded, not decisive): ROBUSTLY MISALIGNED along both P and Q

| along | part | α(m_R) | β_X(m_R) | α + β_X | α + β_X/2 | reading |
|---|---|---|---|---|---|---|
| P | full | −0.0357 | +0.0507 | +0.0150 | −0.0104 | MISALIGNED |
| P | gauge + scalar | −0.0391 | +0.0008 | −0.0383 | −0.0387 | MISALIGNED |
| Q | full | −0.0363 | +0.1391 | +0.1029 | +0.0333 | MISALIGNED |
| Q | gauge + scalar | −0.0399 | +0.0008 | −0.0391 | −0.0395 | MISALIGNED |

- **The gauge part is nearly shape-blind**, as K-VA showed.
  - Its whole contribution to β_X at m_R is +8 × 10⁻⁴.
  - That comes from the 7.6 e-folds above Λ, where g₄ < g_R.
  - Below Λ, where g₄ > g_R and the box favours rank one, the stretch is shorter and does not reverse it.
- **The Majorana loop dominates the shape.** It adds +0.050 to β_X along P and +0.138 along Q, and it favours equal
  spectra, as the lock theorem says.
- **Boundedness differs.**
  - Along P the full potential is unbounded in the equal-singular-value (colour-breaking) direction (α + β_X/2 < 0).
  - Along Q it is bounded, and the colour-breaking configuration is the minimum.
- **Cross-check.** On the ν_R line, α + β_X agrees with the engine's reduced λ_s(m_R) to 2 % (P) and 4 % (Q). The
  difference comes from the full-multiplet scalar loops.
- **Conclusion.** Planck-zero boundary data do not make the declared vacuum dynamical in the linear field. The gauge
  bosons are nearly neutral about the vacuum's shape, and the right-handed-neutrino loop pulls the wrong way, as in
  the spectral case.


## Supplementary check, not pre-registered as a decision: how robust is Q's S1 fit?

- **Script:** `scripts/pl_Q_nfit_check.py`, written after the Q run.
- **Log:** `results/pl_Q_nfit_check_run1_output.txt`. **Record:** `results/pl_Q_nfit_check.json`.
- **What it does.** It applies test A's rule structure to Q's boundary data: each variant of W1–W8 re-fits n* to
  M_h = 125.20 GeV and recomputes M_t.
- **Status.** It cannot change any verdict (rule 3). Its only use is to say whether a follow-up protocol is worthwhile.

| | central | W1a | W1b | W2 | W3a | W3b | W4 | W5 | W6a | W6b | W7a | W7b | W8 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n* | 1.462 | 1.359 | 1.521 | 1.460 | 1.803 | no fit | 1.504 | 1.464 | 1.449 | 1.475 | 1.458 | 1.466 | 1.482 |
| M_t (GeV) | 173.26 | 172.67 | 173.98 | 173.25 | 170.11 | none | 173.12 | 173.38 | 172.89 | 173.64 | 173.24 | 173.29 | 173.35 |

- **The central fit is consistent** (λ_h ≥ 0 on [m_R, k_tr]), and its heavy singlet is healthy: λ_s(m_R) = +0.26, unlike
  P's.
- **Theory uncertainty.** Δ_th(M_t) = 3.15 GeV, set by W3a, whose declared vacuum is again radially unstable
  (λ_s(m_R) = −0.028). Without W3a it is 0.72 GeV (W1b).
- **A-style reading.** |M_t − 172.57| = 0.70 GeV, within 0.58 + Δ_th = 3.73 GeV, or 1.30 GeV without W3a. It passes
  either way, as a supplementary reading.
- **The neutrino target barely matters here:** W8 moves M_t by +0.08 GeV.

### What this does and does not show

- **The signal.** This is the first completion in these tests to land on the measured top mass once the Higgs mass is
  fitted. Test A, with the spectral relations, gave 181.7 GeV on the same one-parameter fit.
- **The price is one input:** the Dirac admixture n ≈ 1.46, i.e. a (15,2,2) (126-type) component in the Dirac sector.
  With n = 1, the frozen Q, the model is dead.
- **Much of the success belongs to the multiple-point principle itself.**
  - In the Standard Model alone, the same condition at M̄_Pl gives M_t = 172.47 and M_h = 128.58 GeV (S2).
  - The PS content with n fitted trades the Standard Model's 3.4 GeV Higgs miss for a 0.7 GeV top miss.
- **The vacuum is still declared** (VA).
- **M_t has now been seen.** A real test of this model needs its own frozen protocol and a prediction that has not yet
  been looked at.


## Combined conclusion of P, Q and VA (24 September 2026)

- **P, asymptotic safety: INCONCLUSIVE.**
  - The central value is 123.9 GeV, 1.3 GeV below the measured Higgs mass.
  - The theory uncertainty, 5.5 GeV, exceeds the protocol's predictivity limit.
  - With the quartics starting at zero, the Higgs mass hangs on a near-singular heavy-singlet threshold.
- **Q, the multiple-point principle with n = 1: DEAD.** It predicts a top of 179.4 GeV and a Higgs of 140.4 GeV.
- **VA: robustly misaligned along both.** Planck-zero boundary data do not select the Standard-Model vacuum, which
  stays declared.
- **The one positive signal is secondary.**
  - The multiple-point principle with the Dirac admixture fitted to the Higgs mass gives M_t = 173.3 ± 0.7 GeV, or
    ± 3.2 GeV if an unstable variant is included.
  - It deserves a pre-registered follow-up with a new observable, not a promotion.

| test | stated prior | outcome |
|---|---|---|
| controls | pass 95 % | PASS |
| P-H | PASS 30 % | INCONCLUSIVE (Δ_th 5.5 GeV) |
| Q-T | PASS 15 % | FAIL (6.8 GeV) |
| Q | ALIVE 10 % | DEAD |
| VA | ALIGNED 15 % | ROBUSTLY MISALIGNED |
