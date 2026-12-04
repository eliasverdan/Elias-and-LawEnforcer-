# Test QG-I: the R6 scalaron as the inflaton (20 October 2026)

*Brief (from the commissioning session, 20 Oct 2026): "Write a frozen protocol, then run it: route QG-I from
notes/qg_bundle_scoping_2026-10/NOTE.md §8. If SPEC rule R6 holds for an ultraviolet R + R² + C² sector with a
fundamental Einstein–Hilbert term and the spin-two ghost quantised as a fakeon, then m_χ = m_φ and Anselmi–Bianchi–Piva
give r = 8/N², n_T = −1/N², n_s = 1 − 2/N. Is the scalaron-inflaton history admissible on the record's own criteria,
and what does current data say?"*

**Status: frozen, run once (run 1, all validation checks passed), refereed in one pass. The referee found 1 MUST-FIX,
4 SHOULD-FIX and 13 MINOR items, all accepted (§8). Nothing committed; no existing file edited.**

*20 Oct 2026, line pointer (record turn).* §9's U1–U6 were applied the same day as dated notes (scoping §0 item 4, §7
and §8; TCS §3.3; SPEC J9). Those inserts moved later lines. The TCS lines cited here are those of commit e859c6e:
TCS l.380 (§1, §7) is now l.386, and l.383-387 (§0, §4d, §8 m13, §9 U3 and U6) is now l.389-393, with U6's note after
it at l.394-398. `working/QG_I_FROZEN.txt` is left as written, and its prefix sha256 (3df901d4…1b93e47) re-verifies
after the turn. Its TCS and SPEC lines, and those of the other files in `working/`, also refer to e859c6e: R6's
SPEC l.328-355 (B2) is now l.338-365, and in general add 6 to TCS l.378-387, 11 to TCS l.388 onward and 10 to
SPEC l.307-410. *Later on 20 Oct:* the heterotic level-4 count, carried into SPEC K2, added 10 more lines above J9, so
R6 is now SPEC l.348-375. Against e859c6e, add 2 to SPEC l.112-125, 10 to l.126-306 (the frozen file's l.285-286) and
20 to l.307-410; TCS is unchanged. *Later again on 20 Oct:* the door-H8 propagation moved SPEC once more, and R6 now
starts at l.352. Commit e859c6e stays the stable reference for every SPEC and TCS line cited in this folder. *Later still on 20 Oct:* door H8's dated line in SPEC R1 added 4 lines above R2, so
R6 is now SPEC l.352-379. Against e859c6e, add 2 to SPEC l.112-125, 10 to l.126-306, 20 to l.307-317, 24 to
l.318-410 (R6, the frozen file's l.328-355) and 32 from l.411; TCS is unchanged.

*20 Oct 2026, chains addendum (post-run; this is §9's F3).* `working/chains_addendum.txt` evaluates P5's points on ACT
DR6's released chains, downloaded with the user's permission: P-ACT-LB-BK18 and P-ACT-BK18. No DESI DR2 counterpart has
been released. The addendum changes no frozen label and not the verdict. Where it differs from the text below (§0's
data paragraph, §2's K8 bullet, §3, §6, §7, §9 F3), it supersedes it.
- **P-ACT-LB-BK18, B1b: EXCLUDED is confirmed.**
  - s = 3.81 ± 0.09 at ABP's order.
  - With the exact spectrum: 3.37–3.40 ± 0.07 for a Gaussian tail calibrated on the chains, and 3.25 with the chains'
    measured kurtosis.
  - EXCLUDED holds across the 1σ shape band (3.08–3.53). The 2σ heavy-tail end reaches 2.95.
- **P5's approximation was lenient by 0.2–0.25, not conservative.** On the chains, Starobinsky at N = 60 sits at
  s = 1.91–2.05, which is ACT's "2σ boundary"; P5 gave 1.76.
- **Across the Higgs window**, with the exact spectrum and a Gaussian tail, every point is EXCLUDED (s = 3.12–3.50).
  On the measured shape B3 sits at the edge (3.005). The ξ_BD = 0.41 crossing in §3 does not survive.
- **Without lensing and BAO** (the P-ACT-BK18 chains), B1b is TENSION (2.11–2.16 with the exact spectrum). So "CMB data
  alone give CONSISTENT" holds only for CMB-SPA, which has no released chain and stands on the frozen form alone.
- **Caveats.** The 2D KDE does not resolve these depths; the chains carry about 1,200 independent (n_s, r) samples. The
  P-ACT-LB-BK18 levels rest on a chain-calibrated Gaussian-tail estimator, validated in the addendum. The chains meet
  Cobaya's convergence rule per parameter (R − 1 ≤ 0.006 for n_s and r) but not overall.

- **Files** (all in `working/`).
  - **Frozen protocol:** `QG_I_FROZEN.txt`.
    - Post-run notes N1–N5 sit below its marker line; N5 records the referee's corrections to N1–N4.
    - The frozen prefix's sha256 is 3df901d4…1b93e47.
    - A witness file holding the hash and the time (09:37:26, 20 Oct) was written to the session scratchpad before any
      code existed. The referee confirmed the order from file times.
    - The text was not committed; the brief says to commit only if the user asks.
  - **Code:** `qg_i_common.py` (background, N rule, reheating, statistic, GW inputs) and `qg_i_run.py` (driver). Both
    recompute the prefix hash and abort on a mismatch.
  - **Run:** `qg_i_run1_output.txt` and `qg_i_run1.json` (run 1, written at 09:42:30).
  - **Post-run sensitivities:** `qg_i_postrun_sensitivity.py` and its `_output.txt`. They were written after run 1 and
    decide nothing.
  - **Post-referee check of M1:** `qg_i_postreferee_flow_check.py` and its `_output.txt`. It computes the second-order
    Hubble-flow n_s on run 1's background, which agrees with the referee's Mukhanov–Sasaki values to 2 × 10⁻⁵.
  - **Record and literature checked at source:** `A_record_and_literature.txt`.
  - **Referee:** `referee.txt`, with its checks in `referee_checks/`:
    - rc0, a byte-identical rerun;
    - rc1_frame, rc1_rates, rc1_nrule, rc1_data and rc1_window_scan, its own code.
- **Tags:** [R] record (path:line); [L] literature (read at source on 20 Oct); [C] computed here; [C, ref] computed by
  the referee; [I] inference.
- **Aliases.**
  - SR = `spectral_route_2026-09/`; Scoping = `SR/notes/qg_bundle_scoping_2026-10/NOTE.md`;
    SPEC = `SR/notes/dynamics_blueprint_2026-10/SPEC.md`; TCS = `SR/notes/topology_cosmology_2026-09-29/SCOPING.md`.
  - testBAU = `SR/RESULTS_2026-09-29_testBAU_baryogenesis.md`; BAU-E and BAU-L are its follow-ups of 29–30 Sep.
  - GW = `SR/notes/vacuum_gw_2026-10/` (NOTE and `working/`); E2E = `SR/notes/vacuum_e2e_2026-10/working/E2E_FROZEN.txt`.
  - ABP = arXiv:2005.10293; GT = Gorbunov–Tokareva arXiv:1212.4466; LMNY = Li–Moroi–Nakayama–Yin arXiv:2206.05926;
    MMR = Mantziris–Markkanen–Rajantie arXiv:2207.00696; EGOV = Ellis–Garcia–Olive–Verner arXiv:2510.18656;
    HKNO = Hamada–Kawai–Nakanishi–Oda arXiv:1610.05885.
- **Conventions.**
  - Mbar = 2.435 × 10¹⁸ GeV. E is the Einstein frame and J the matter frame (the frame of the fundamental metric).
  - x = √(2/3)φ/Mbar and Ω² = e^x.
  - ξ is agravity's coupling (conformal −1/6, as in the brief); ξ_BD = −ξ (conformal +1/6). Both are given where it
    matters.
  - s is the σ-equivalent of the point's 2D credible level (2D-contour convention).
- **Inputs taken as given:** λ = −½ and R6 as recorded; strict K2; the closure premise extended to the ultraviolet; the
  fakeon prescription. Nothing here tests λ, a window, a contour or a fixed point. The record's f₀ and f₂ are never
  matched to agravity's couplings.

## 0. Result

**Frozen verdict: NEEDS-D5-EXTENSION** [C]. Two qualifiers belong with it (referee S1, S3).
- No history passes all four checks.
- **At the record's own value, with every spectral scalar conformally coupled, no history survives.** Check (a)
  fails: X_J ≈ 80, where the frozen FAIL line is 1.55.
- The histories without a FAIL need the PS-breaking field's curvature coupling to leave the spectral action's
  conformal value, either to minimal coupling or to the destabilising sign. That is a new declared input.
  - Their check (a) is the out-of-scope D5-during-inflation computation.
  - Their reheating temperature (≤ 4.7 × 10¹⁰ GeV) lies below every leptogenesis history the record has tested, so (b)
    is UNTESTED.
- The verdict rests on C3: the PS sector is regularised on the fundamental metric, the declared theory's own frame. A
  regulator fixed in the Einstein frame (variant V-E) is a different declared theory. Under it the frozen rule would
  return ALIVE with conditions (§4a).

**Data label (registered with the verdict, not part of it)** [C; C, ref].
- For the record's conformal history (N_* = 50.8), at ABP's order (n_s = 1 − 2/N, frozen):
  - **EXCLUDED against P-ACT-LB-BK18** (s = 3.61; Δχ² = 16.2, 1 − CL = 3.1 × 10⁻⁴);
  - **CONSISTENT against CMB-SPA** (s = 1.71).
- **The P-ACT-LB label sits near the EXCLUDED/TENSION boundary** (referee M1).
  - The exact Starobinsky spectrum lies 0.0013–0.0015 above 1 − 2/N at these N_*.
  - With it, B1b's s is 3.16: still EXCLUDED, but inside the frozen variants' spread.
  - Across the record's Higgs window s runs from 3.28 down to 2.87: EXCLUDED for ξ_BD < 0.41, TENSION above.
  - ABP's own O(1/N²) terms depend on m_χ and are not known, so neither number is the model's exact prediction. ACT's
    chains (F3) would decide.
- **The label follows BAO** (referee S4). With DESI BAO (P-ACT-LB; CMB-SPA + DESI) the point is EXCLUDED or at the
  boundary. With CMB data alone (P-ACT; CMB-SPA) it is CONSISTENT.
- The commission expected TENSION and CONSISTENT. The difference comes from the N rule.
  - The scoping used N = 50–60.
  - The frozen rule ties N to the history's own reheating. That gives N_* = 50.3–52.2 for every bidoublet coupling
    inside the record's Higgs window.

| check | question | outcome |
|---|---|---|
| (a) PS through inflation | does D5 survive the inflationary curvature mass? | **FAIL** at the record's conformal coupling: X_J = 76–82 at the pivot exit, against the frozen FAIL line 1.55. Still FAIL at the T2 band's largest tolerance (X_J ≈ 4). Minimal or destabilising coupling: OUT-OF-SCOPE (the extension) |
| (b) reheating against the record's histories | is T_RH one the record has tested? | UNTESTED inside the Higgs window (T_RH = 1.7 × 10⁸ to 4.7 × 10¹⁰ GeV). H2 and H1 are reached only at \|ξ\| ≈ 33 and ≈ 117 |
| (c) no restoration | T_max < m_R? | PASS up to H2's T_RH (0.65 m_R at 10¹² GeV); FAIL at H1's start (1.21 m_R) |
| (d) the Higgs through inflation and reheating (added) | ξ_BD ∈ [0.1, 1.7]? | PASS at the record's conformal value. FAIL at ξ = 0 and at every coupling that reaches H2 or H1 |

**What changed against the scoping's picture** [C, I].
- **The frame.** The scoping's "+2H² is 1.02 × the GW tolerance" compares the Einstein-frame Hubble rate with an
  unrescaled tolerance.
  - The PS sector lives on the fundamental metric. There, R² inflation's curvature is R_J = 3m²(Ω² − 1), so
    √R_J ≈ 4.8 × 10¹⁴ GeV at the pivot: about 3ρ*, or half the matching scale.
  - Equivalently, in the Einstein frame the GW radius shrinks to ρ*/Ω.
  - So the ratio of the conformal mass to the tolerance is Ω_*² + 1 ≈ 72–76 times the scoping's number: X_J = 76–82
    against 1.00–1.14 (§4a).
  - The conformal mass also exceeds ρ*² itself, by a factor of 1.6–1.7.
- **The N rule.** N is tied to the history's own T_RH. The record's conformal bidoublet reheats mainly through the trace
  anomaly: GT give 1.4 × 10⁸ GeV, and an accessible Majorana neutrino raises it to 8 × 10⁸ GeV. So N_* ≈ 50 and
  n_s ≈ 0.960–0.962.
- **The Higgs window.** The scoping's "admissible window near ξ ≈ 30–35" lies outside the record's own Higgs window
  (TCS l.383-387) in both signs.
  - LMNY bound ξ_BD ≲ 1.6–1.7 for Starobinsky inflation.
  - Negative ξ_BD destabilises the electroweak vacuum during inflation.

**What would revive the route** [I].
1. A curvature coupling of the PS-breaking field away from the spectral conformal value (a declared input), plus the
   D5-during-inflation computation. That computation must show PS broken during inflation by Hubble-induced terms,
   landing on D5's orbit and staying there through reheating, at a curvature scale near the matching scale.
2. A leptogenesis computation at T_RH ≤ 4.7 × 10¹⁰ GeV, which the record does not have.

The data do not kill the route either way. R6's own observable, r = 8/N² ≈ 3 × 10⁻³ (= 2(1 − n_s)² at leading order),
stays registered and untested.

## 1. What was frozen

`QG_I_FROZEN.txt` (sha256 3df901d4…1b93e47). In brief:

- **Model.**
  - The Starobinsky background, V = ¾m²Mbar²(1 − e^{−x})². C² vanishes on FRW.
  - ABP eq. 7.3 at α = m_φ²/m_χ² = 1: n_s = 1 − 2/N, r = 8/N², n_T = −1/N². A_s = 2.10 × 10⁻⁹.
- **The N rule (one).**
  - Planck 2018 X eq. 47 [L: 1807.06211 v2 §4.2] with w_int = 0 and its constant written out, at k_* = 0.05 Mpc⁻¹ (the
    data's pivot).
  - V_*, ρ_end and H_end come from the exact background, with the end at ε_H = 1.
  - N_*, m and T_RH are iterated to a fixed point.
- **Reheating** (Einstein frame).
  - The light Higgs doublet: Γ_H = (1 − 6ξ_BD)²m³/(48πMbar²) [L: GT eq. 9; scoping S11].
  - The trace anomaly: Γ_A = m³ Σ N_i b_i² α_i²/(1536π³Mbar²) [C]. GT's eq. 8 has 768π³; it is run as variant V-GT,
    and the referee confirms 1536.
  - For B1's upper bracket end only, one Majorana neutrino at the rate-maximising mass, M² = m²/10.
  - T_RH = (90/π²g*)^{1/4}√(ΓMbar), with g* = 106.75.
- **The statistic (one).**
  - The posterior is approximated as a Gaussian in n_s times a half-Gaussian in r ≥ 0.
    - P-ACT-LB: n_s = 0.9743 ± 0.0034 [R: TCS l.380; L: 2503.14452 v2 abstract, 0.974 ± 0.003; also quoted by EGOV].
    - P-ACT-LB-BK18: r < 0.038 at 95% [L: 2503.14454 v2 §IV.4].
  - CL = 1 − e^{−Δχ²/2}; s = √2 erfinv(CL).
  - Labels: CONSISTENT for s < 2, TENSION for 2 ≤ s ≤ 3, EXCLUDED for s > 3.
  - CMB-SPA (n_s = 0.9679 ± 0.0033 [L: 2506.20707 v2 Table 1], with BK18's r) is reported, not deciding.
  - ACT's released chains were not used, because downloading them needs the user's permission (§7).
- **Cases** (ξ fixed per multiplet).
  - The PS-breaking field H:
    - A1: conformal. This is the record's value: every spectral scalar is conformal (TCS l.101, 368).
    - A2: minimal.
    - A3: destabilising.
  - The bidoublet:
    - B1: conformal (the record), with a T_RH bracket: no accessible N, or one N at the optimum;
    - B2, B3: the Higgs window's two ends, ξ_BD = 0.1 and 1.7;
    - B4: minimal;
    - B5: the two couplings, one of each sign, that reach H2's T_RH = 10¹² GeV;
    - B6: the two that reach H1's start, T_g = 3.4754 × 10¹² GeV.
- **History checks:** pass conditions in §4.
- **Verdict rule**, over all pairs (A_i, B_j):
  - ALIVE if some pair has no FAIL and no OUT-OF-SCOPE;
  - otherwise NEEDS-D5-EXTENSION if some pair has no FAIL, with (a) OUT-OF-SCOPE;
  - otherwise DEAD.
- **Departures from the brief**, fixed at the freeze:
  - (a) is decided in the matter frame, and the scoping's comparison is variant V-E;
  - the statistic is the frozen approximation, not the chains;
  - check (d) is added;
  - at the conformal value, T_RH comes from the trace anomaly, because 5 × 10⁹(1 + 6ξ) GeV vanishes there.
- **Expectations stated at the freeze** (E1, E2).
  - The commission's: TENSION/CONSISTENT; (a) marginal at 1.02.
  - This session's refinements: EXCLUDED for B1–B4; (a) FAIL by about Ω_*²; NEEDS-D5-EXTENSION.
  - The run matched the refinements.

## 2. Validation checks [C]

| check | what | result |
|---|---|---|
| K1 | ABP eq. 7.3 window ends (exact rationals) | N²r = 12 (α → 0, Starobinsky), 4/3 (α = 16, m_χ = m_φ/4), 8 (α = 1); N²n_T = −3/2, −1; r = −8n_T: PASS |
| K2 | Starobinsky's 1 − 2/N and 12/N² | at N = 10⁵, N(1 − n_s) = 1.99985 and N²r/12 = 0.99982. At N = 50–60 (first-order slow roll): 1.92–1.93 and 0.87–0.89. PASS |
| K3 | the N rule | constant 66.893 (Planck: 67). At k = 0.002: N = 54.08 at T_RH = 10⁹ GeV (Planck: 54) and 53.43 at 1.4 × 10⁸ (GT: 53.27). PASS |
| K4 | reheating | T_RH(Γ_H, ξ_BD = 0) = 4.92 × 10⁹ GeV (scoping: 4.9 × 10⁹); T_RH(Γ_A) = 1.54 × 10⁸ (GT: 1.4 × 10⁸). PASS |
| K5 | T_max | c = 0.4488; T_max(10¹², 8.4 × 10¹²) = 0.668 m_R (scoping: 0.67). PASS |
| K6 | GW tolerance | 2Bρ*²/e = 4.976 × 10⁻⁴ μ₀² (GW referee r4b); M_s = 7.18 × 10¹³ GeV. PASS |
| K7 | background and frames | H_E(x = 7)/(m/2) = 0.99909; ε_H(end) − 1 = −2 × 10⁻¹³; H_J within 0.4% of Starobinsky's Jordan solution m√(N_J/3) on N_J ∈ [50, 60]; R_J/(12H_J²) within 0.5% of 1. PASS |
| K8 | calibration of the statistic | Starobinsky at leading order: s = 1.76 at N = 60 (ACT: "on the 2σ boundary"; window [1.5, 2.5]) and 3.81 at N = 50 (ACT: "≳2σ"). PASS |

- **K8 is a leading-order calibration** (referee M1).
  - It shows the approximation is somewhat lenient for leading-order Starobinsky at N = 60 (s = 1.76 against about 2).
  - On exact-spectrum Starobinsky points the same check gives s(N = 60) = 1.43, outside the window. The ACT text read
    does not say which form its band uses.
  - K8 therefore does not make the labels conservative. If its leniency is read as an offset of the posterior centre
    (0.9751, which puts leading-order Starobinsky at N = 60 on s = 2), B1b's s becomes 3.85 at ABP's order and 3.41
    with the exact spectrum [C, ref].
- **The referee's independent solves agree with run 1** [C, ref]. Starobinsky solved directly in the Jordan frame, and
  the N rule re-derived term by term, reproduce every N_*, x_end and X_J to the digits printed.
- The exact end of inflation is at x_end = 0.502 (ε_H = 1), not at the slow-roll 0.768; H_end = 0.2416 m.

## 3. The data [C; C, ref]

| case | ξ (ξ_BD) | T_RH (GeV) | N_* | n_s (1 − 2/N) | r | n_T | P-ACT-LB-BK18 s, label (frozen) | s, label (exact spectrum, referee) | CMB-SPA s (frozen; exact) |
|---|---|---|---|---|---|---|---|---|---|
| B1a | −1/6 (1/6) | 1.69 × 10⁸ | 50.29 | 0.96023 | 3.16 × 10⁻³ | −3.95 × 10⁻⁴ | 3.73 EXCLUDED | 3.28 EXCLUDED | 1.84; 1.37 |
| **B1b** | −1/6 (1/6) | 8.31 × 10⁸ | **50.82** | 0.96064 | 3.10 × 10⁻³ | −3.87 × 10⁻⁴ | **3.61 EXCLUDED** | 3.16 EXCLUDED (near the boundary) | **1.71**; 1.25 |
| B2 | −0.1 (0.1) | 2.12 × 10⁹ | 51.13 | 0.96088 | 3.06 × 10⁻³ | −3.83 × 10⁻⁴ | 3.53 EXCLUDED | 3.09 EXCLUDED | 1.63; 1.19 |
| B3 | −1.7 (1.7) | 4.73 × 10¹⁰ | 52.15 | 0.96165 | 2.94 × 10⁻³ | −3.68 × 10⁻⁴ | 3.30 EXCLUDED (near the boundary) | 2.87 TENSION | 1.39; 0.97 |
| B4 | 0 (0) | 5.25 × 10⁹ | 51.43 | 0.96111 | 3.03 × 10⁻³ | −3.78 × 10⁻⁴ | 3.46 EXCLUDED | 3.03 EXCLUDED | 1.56; 1.12 |
| B5 | +33.2 or −33.5 (−33.2 or +33.5) | 10¹² | 53.17 | 0.96238 | 2.83 × 10⁻³ | −3.54 × 10⁻⁴ | 3.07 EXCLUDED (near the boundary) | 2.66 TENSION | 1.17; 0.77 |
| B6 | +117.1 or −117.5 (−117.1 or +117.5) | 3.48 × 10¹² | 53.58 | 0.96267 | 2.79 × 10⁻³ | −3.48 × 10⁻⁴ | 2.98 TENSION (near the boundary) | 2.58 TENSION | 1.08; 0.69 |

- **The headline (frozen)** is B1b, the bracket end with the larger N_* (the end more favourable to the data):
  **EXCLUDED (P-ACT-LB-BK18), CONSISTENT (CMB-SPA).**
  - Frozen variants for B1b: the abstract's rounding gives 4.06; correlations ±0.3 give 3.60 and 4.02; V-GT gives 3.61.
    The referee confirmed the analytic levels by Monte Carlo.
  - At ABP's order B1b sits 0.61 from the 3σ line, outside the largest variant shift (0.45).
  - With the exact spectrum it sits 0.16 from the line. That is near the boundary by the frozen rule's own criterion
    (referee M1).
- **Exact spectrum** [C, ref: rc1_data C–D].
  - Method: Mukhanov–Sasaki on the same background, with the same N_* and pivot. It converges to 10⁻⁶ and agrees with
    the second-order Hubble-flow formula to 2 × 10⁻⁵. At N_* = 55 it gives 0.96490, EGOV's exact value. This session's
    own second-order flow check, on run 1's background, agrees to 2 × 10⁻⁵ (`qg_i_postreferee_flow_check_output.txt`).
  - Result: n_s is higher than 1 − 2/N by 0.00132–0.00150, which lowers s by 0.41–0.45.
  - Post-run S1 (first-order slow roll) captured only about 30% of this shift. It moved B5 across to TENSION; B6, already
    TENSION, moved further.
- **Where the label changes.**
  - At ABP's order, at N_* = 53.50, which needs T_RH ≈ 2.6 × 10¹² GeV from B1a. That is above the Higgs window's cap.
  - With the exact spectrum, at N_* = 51.55, i.e. ξ_BD = 0.41 (T_RH ≈ 7.6 × 10⁹ GeV), inside the window.
  - CONSISTENT on P-ACT-LB needs N_* = 58.6 at ABP's order or 56.6 exact. Both lie above the instant-reheating maximum
    of 55.7 [C, ref: rc1_nrule].
- **What drives the dataset dependence** (referee S4).
  - Context values, not frozen inputs, on B1b with the exact spectrum:

    | dataset | n_s | source | s | label |
    |---|---|---|---|---|
    | P-ACT, no BAO | 0.9709 ± 0.0038 | 2503.14452 §VIII.3 | 1.83 | CONSISTENT |
    | P-ACT-LB2, with DESI DR2 | 0.9752 ± 0.0030 | quoted by EGOV, a secondary source | 3.97 | EXCLUDED |
    | CMB-SPA + DESI | 0.9728 ± 0.0027 | quoted by EGOV | 3.55 | EXCLUDED |

  - The label follows BAO.
- **CMB-SPA.**
  - The frozen near-boundary rule was applied only to the deciding dataset.
  - On CMB-SPA, the ρ = −0.3 variant reaches s = 2.16 (B1a) and 2.02 (B1b), inside the variant spread of the 2σ line.
  - With the exact spectrum CMB-SPA's s is 1.37 and 1.25, so CONSISTENT stands (referee m11).
- **The R6-specific content.** r = 8/N² = 2.8–3.2 × 10⁻³, against Starobinsky's 12/N² = 4.2–4.7 × 10⁻³ at the same N.
  - The data cannot see the difference; the labels come from n_s, which is Starobinsky's.
  - The identity r = 2(1 − n_s)² holds only at leading order (referee m8).

## 4. History checks [C, I]

### 4a. PS through inflation: the frame decides

**The pass condition (frozen).** X_J(N) = (R_J(N)/6)/tol, with tol = 2Bρ*²/e = 4.976 × 10⁻⁴ μ₀² (T2 at κ_ref)
[R: GW referee S5 and r4b].
- PASS iff X_J < 0.64 back to N_* + 10.
- FAIL iff X_J(N_*) > 1.55.
- MARGINAL in between. The band is the GW test's two-loop yardstick (GW NOTE l.309-310), mapped to tol ∝ ρ*².

**Why the matter frame** [L, C, I; C, ref].
- The R + R² + C² action, the PS sector and its one-loop potential (constant renormalisation scale) are written on the
  fundamental metric. So are agravity and ABP's fakeon treatment.
- With g_E = Ω²g_J and Ω² = e^x:
  - a conformally coupled scalar is Weyl-invariant with χ_E = χ_J/Ω;
  - the quartic is invariant;
  - the loop's renormalisation scale becomes μ/Ω, so the GW radius is ρ*/Ω in the Einstein frame.
  - The referee checked all three in sympy: the conformal scalar becomes a flat field iff ξ = 1/6, and a⁴V(u/a) keeps its
    form iff μ_E = μ/Ω.
- The ratio of curvature mass to tolerance is therefore the same in both frames, up to slow-roll terms of 1.4%:
  R_J/(6 tol) in one, Ω²R_E/(6 tol) in the other (referee m3).
- LMNY make the same choice implicitly. Q is the amplitude of their Jordan-frame field (eq. 2.20), while the
  Einstein-frame canonical field is h_c = e^{−χ/2}h (eq. 2.25) [L].
- MMR, the source of the Higgs window's lower end, compute in Einstein-frame variables with an unrescaled μ* (their eqs.
  33–45), which is the other prescription (referee S2).
- The scoping's 1.02 (S11) and its referee's 1.00–1.02 divide 2H_E² by the unrescaled tolerance [R: scoping
  working/qg_sanity_checks_run4_output.txt; its referee S4].
- TCS's H in "H_inf < M_s/2" is the expansion rate of the metric the PS sector couples to. For the R² scalaron that is
  H_J ≈ ΩH_E, not H_E [I; referee m9].

**The verdict depends on C3** (referee S1).
- Under V-E (μ fixed in the Einstein frame) the frozen rule would return ALIVE with conditions, through (A1, B2) and
  (A1, B3): X_E = 1.10 and 1.06 (MARGINAL); (b) UNTESTED; (c) and (d) PASS.
- But V-E is not another evaluation of the declared theory.
  - With μ constant in E and classically Weyl-invariant matter, the scalaron decouples from the conformal sector.
  - The record's conformal B1 then loses both of its reheating channels. The anomaly coupling is the Weyl Jacobian of
    matter regularised on g_J. The Majorana coupling exists because M_N is constant on g_J [C, ref: rc1_rates].
  - V-E is a different tree-level theory, with ln Ω couplings between the scalaron and matter. HKNO show that the choice
    between prescriptions is a choice of tree-level potential [L, via the referee].
- The declared GW sector, classically scale-invariant and conformal on the fundamental metric, selects C3. This test's
  own B1 reheating requires it.

**Results** (A1, ξ_H conformal; per B case, since m depends on N_*).

| quantity | value | note |
|---|---|---|
| X_J(N_*) | 76.5–81.5 | **FAIL** (> 1.55) in every B case. The referee's own Jordan-frame solve gives the same digits |
| X_J(N_* + 10) | 90–97 | — |
| X_J at the end of inflation | 0.67–0.76 | X_J falls below 1 only 0.11–0.17 e-folds before the end |
| with the T2 band's largest tolerance (κ = 1.101875, 9.9 × 10⁻³ μ₀²) | X_J(N_*) = 3.85–4.10 | still FAIL; X_J = 1 at 11.3–13.0 e-folds before the end |
| H_J(N_*), √R_J(N_*) | 1.35–1.39 × 10¹⁴ GeV, 4.7–4.8 × 10¹⁴ GeV | H_E(N_*) = 1.54–1.64 × 10¹³ GeV; Ω_*² = 70.7–75.2 |
| R_J/6 against ρ*² and M_s² (B1b) | 1.7 ρ*², 7.4 M_s² (1.6–1.7 ρ*² over the B cases) | the curvature mass exceeds the vacuum's own scale |
| TCS's criterion, H_J/(M_s/2) | 3.76–3.88 | fails too; it passes at 0.43–0.46 in the Einstein frame |
| variant V-E (the scoping's comparison), 2H_E²/tol | 1.00–1.14 | MARGINAL. It reproduces the scoping's 1.02 at N_* ≈ 53, and does not decide |
| A2: ξ_BD,crit = tol/R_J(N_*), the effective coupling at which X_J(N_*) = 1 | 2.0–2.2 × 10⁻³ | the PASS line 0.64 gives about 1.3 × 10⁻³ (referee m12) |

**What the failure means** [I; C, ref].
- With conformal coupling the origin is a local minimum throughout inflation (mass R_J/6 > 0).
- At κ_ref, D5's GW minimum does not exist until the last 0.1–0.2 e-folds of inflation. PS sits in the symmetric phase
  and breaks after inflation, so the monopoles of TCS l.92 form undiluted.
- A displaced conformal field decays as 1/a_J. De Sitter fluctuations of a conformal field are not enhanced, and they
  cannot restore a minimum that does not exist.
- An RG-improved reading at μ ≈ √R_J (6.6μ*) finds the D5 quartic at +0.11: no breaking there either.
- Near the T2 band's upper edge (the EFT ceiling) the D5 minimum exists for the last 11–13 e-folds (referee m4).
  - It lies above the origin while 0.824 < X_J < 1, and below it once X_J < 0.824.
  - The frozen pivot rule fails it.
  - Whether PS would break early enough to dilute the monopoles is a transition-rate question, not computed here.
- A2, minimal coupling: the PS sector's curvature-dependent loop terms decide. They are of order (couplings/16π²)·R_J,
  generically above the 2 × 10⁻³ tolerance on ξ_eff, with either sign.
- A3, destabilising sign: PS breaks during inflation.
- Both are the D5-during-inflation computation: vacuum selection with Hubble-induced terms at the curvature scale
  √R_J ≈ μ₀/2, not at the flat-space GW crossing.

### 4b. Reheating against the record's histories

- **Pass condition (frozen).**
  - MATCHES-H2 iff T_RH ∈ [5 × 10¹¹, 2 × 10¹²] GeV, the range BAU-E tested [R: BAU-E l.88, 194].
  - MATCHES-H1 iff T_RH ≥ T_g/1.4 [R: testBAU l.262-264]. This is a generous reading: testBAU defines H1 as any
    T_RH ≥ T_g, and its ×1.4 band is on T_start (referee m7). No label changes, since B6 sits at T_g.
  - Otherwise UNTESTED, never FAIL [R: testBAU l.267, "declared, not a bracket of all histories"; BAU-L l.57 excludes
    non-thermal N production and other histories].
- **Results:** B1–B4 UNTESTED (T_RH = 1.7 × 10⁸ to 4.7 × 10¹⁰ GeV); B5 MATCHES-H2; B6 MATCHES-H1.
- **At the record's conformal value** the tree-level decay into the Higgs vanishes, and the trace anomaly into gluons
  dominates. GT: "the decay to gauge fields dominates for |ξ − 1/6| < 0.007" [L].
  - B1a: T_RH = 1.69 × 10⁸ GeV.
  - B1b, with one Majorana neutrino lighter than m/2 at the optimum: 8.3 × 10⁸ GeV.
  - If such an N exists (texture-dependent; the GW test's one-family M_N = 2.05 × 10¹⁴ GeV is too heavy), the scalaron
    also produces N non-thermally. The record has not modelled that.
- **Caveat** [I]. A match means only that the record has a leptogenesis result for that T_RH. Gradual scalaron
  reheating, with T_max > T_RH, is not H2's instantaneous idealisation.

### 4c. No restoration

- **Pass condition (frozen):** T_max = 0.449(T_RH²H_endMbar)^{1/4} < m_R, with T_c set to m_R as in TCS l.364.
- **Results:** B1–B5 PASS (0.009–0.652 m_R). B6 FAILs (1.21 m_R), as the scoping found: 1.27 there, with
  H_end = 8.4 × 10¹² GeV against 7.6 × 10¹² here.
- **Sensitivity:** the matter-frame factor Ω runs over [0.91, 1.29] for a ∈ [a_end, 2a_end] (0.94 at 1.48a_end). It
  changes no label: B5's T_max would stay below 0.84 m_R.
- The referee confirmed c = 0.449 by integrating the Boltzmann equations.

### 4d. The Higgs through inflation and reheating (added)

- **Pass condition (frozen):** ξ_BD ∈ [0.1, 1.7] [R: TCS l.383-387; the frozen text's "l.383-388" includes the next
  item].
  - Lower end from MMR [L].
  - Upper end from LMNY §4: "the upper bound on ξ is 1.6−1.7" at central M_t and α_s [L]. That is tighter than without
    the R² term (ξ ≲ 5).
  - The record's electroweak instability scale, 3.2 × 10¹⁰ GeV (TCS l.97), matches LMNY's 3.3 × 10¹⁰.
  - MMR's lower end is computed in the Einstein-frame prescription (§4a; referee S2). No label depends on it: B1 sits at
    1/6, and B2 at the end by construction.
- **Results.** B1–B3 PASS; B1 is the record's conformal value. FAIL for:
  - B4 (ξ_BD = 0: no stabilising mass during inflation);
  - B5 and B6 in both signs:
    - ξ_BD ≈ 34 or 117 exceeds the preheating bound;
    - ξ_BD ≈ −33 or −117 makes the Higgs tachyonic during inflation (LMNY footnote 2).
- So scalaron reheating reaches the record's leptogenesis histories (H1, H2) only with a bidoublet coupling that the
  record's own Higgs window excludes.

## 5. The verdict [C]

| pairs | (a) | (b) | (c) | (d) | |
|---|---|---|---|---|---|
| A1 × every B | FAIL | — | — | — | FAIL |
| A2, A3 × B1a, B1b, B2, B3 | OUT-OF-SCOPE | UNTESTED | PASS | PASS | **qualify** |
| A2, A3 × B4 | OUT-OF-SCOPE | UNTESTED | PASS | FAIL | FAIL |
| A2, A3 × B5 | OUT-OF-SCOPE | MATCHES-H2 | PASS | FAIL | FAIL |
| A2, A3 × B6 | OUT-OF-SCOPE | MATCHES-H1 | FAIL | FAIL | FAIL |

**NEEDS-D5-EXTENSION.**
- Open conditions:
  - (a) OUT-OF-SCOPE: the D5-during-inflation computation, for a minimal or destabilising PS coupling;
  - (b) UNTESTED: leptogenesis with scalaron reheating at T_RH ≤ 4.7 × 10¹⁰ GeV.
- Qualifiers (referee S1, S3):
  - every qualifying pair departs from the record's conformal PS coupling, which is a new declared input;
  - the verdict holds under C3.
- The data label is registered alongside: EXCLUDED (P-ACT-LB-BK18) at ABP's order, near the boundary with the exact
  spectrum; CONSISTENT (CMB-SPA).

## 6. What it means [I]

- **For QG-I.**
  - The route survives only if the PS-breaking field's curvature coupling is moved off the spectral conformal value
    (a new declared input) and the D5-during-inflation extension then succeeds.
  - The extension is no longer optional; the scoping offered it for the destabilising sign only (referee m5). It is the
    only way the record's PS-breaking history can coexist with scalaron inflation.
  - Its question also changes:
    - vacuum selection during inflation happens at the matter-frame curvature scale (√R_J ≈ 4.8 × 10¹⁴ GeV, near the
      matching scale μ₀ = 9.8 × 10¹⁴ GeV), not at the flat-space GW crossing (7.2 × 10¹³ GeV);
    - the vacuum must then survive reheating, where R oscillates and any ξR term changes sign each oscillation.
  - The commission's +3–5 days was costed for the direction choice alone. This version also needs the PS sector's
    curvature-dependent potential near μ₀, so it likely costs more.
  - Even then, (b) needs a leptogenesis computation at T_RH ≤ 4.7 × 10¹⁰ GeV, possibly with non-thermal N from
    scalaron decays.
- **For the data.** QG-I's n_s is Starobinsky's, at the low N that its own reheating implies.
  - P-ACT-LB, which includes DESI BAO, puts it at the EXCLUDED/TENSION boundary. CMB data alone call it CONSISTENT.
  - BAO, not R6, decides that label.
  - R6's own r = 8/N² remains a registered prediction that no current or planned experiment separates from
    Starobinsky's (scoping S14: σ(r) ≲ 4 × 10⁻⁴).
- **For the ranking.**
  - The scoping put QG-I first, with a prior of about 0.25 (data about 0.95, history about 0.25).
  - After this test, the history part needs a new declared input, an extension of unknown outcome and a new
    leptogenesis computation. The data part is borderline with BAO.
  - My estimate is that QG-I now stands at or below about 0.1.
  - QG-S (rank 2) does not involve scalaron inflation unless its scalaron–dilaton system inflates. If it does, the
    same matter-frame point applies.
- **Genericity (S4).**
  - Check (a)'s failure is not R6-specific. It applies to any R²-driven inflation with a conformally coupled
    Gildener–Weinberg PS sector whose scale lies below √R_J.
  - (b)–(d) and the data label are Starobinsky-generic.
  - Only r = 8/N² and n_T = −1/N² are R6's.
- **What this does not show.**
  - It does not test R6 or λ.
  - It does not exclude a scalaron inflaton with a different PS history (PS broken during inflation).
  - It does not decide (a) for minimal or destabilising PS coupling.
  - It does not show that leptogenesis fails at low T_RH.
  - It does not settle the P-ACT-LB label beyond "at the boundary"; the chains would.

## 7. Scope and limits

- **The frame decides (a), and with it the verdict** (§4a; referee S1).
  - Under C3 (the declared theory's own frame) check (a) fails at the record's coupling.
  - Under V-E it would be MARGINAL, and the verdict ALIVE with conditions. But V-E is a different declared theory, in
    which the record's conformal B1 does not reheat at all.
- **The statistic is a frozen approximation**: a Gaussian in n_s times a half-Gaussian in r, with no published n_s–r
  correlation. Neither the referee nor this session found a published P-ACT-LB-BK18 n_s with r free.
  - ACT's chains were not used, because downloading them needs the user's permission.
  - K8 passes on leading-order points only (§2).
  - Correlations of ±0.3 move s by −0.04 to +0.42 across the cases.
  - The four-digit P-ACT-LB value is the record's (TCS l.380), quoted also by EGOV. The abstract's 0.974 ± 0.003 is run
    as a variant.
- **n_s.** The frozen rule takes ABP's leading order, 1 − 2/N.
  - The exact Starobinsky spectrum is 0.0013–0.0015 higher and lowers s by about 0.43 (referee M1).
  - ABP note that m_χ enters A_R and n_R at higher orders, so the model's own O(1/N²) terms are not known.
  - The P-ACT-LB label is therefore at the boundary, not robustly EXCLUDED.
- **Reheating.**
  - Perturbative, in the Einstein frame.
  - GT's anomaly normalisation is a factor 2 too high (the referee reproduced h → gg). V-GT moves N_* by 0.12.
  - GT's and EGOV's "equality" definition of T_RH lowers N_* by 0.15.
  - Preheating is not modelled. At the conformal value the scalaron's couplings to the Higgs vanish (∝ ξ − 1/6, LMNY).
- **The GW inputs.**
  - The tolerance is the one-loop flat-space one, at κ_ref in T2, with the band maximum reported.
  - At X_J ≈ 80 the conformal mass exceeds ρ*² itself, so the FAIL does not hinge on the one-loop details.
  - The arena holds φ = 0, which is the GW test's own limit.
- **The record's histories** were declared, not bracketed; T_c = m_R is not computed (TCS l.364).
- **Timing.** Run 1 took 57 s of wall time on its first invocation; the referee's byte-identical rerun took 2.8 s.
- Strict K2 is kept, and nothing here tests λ. The location √R_J ≈ μ₀/2 is a fact about scales, not evidence for
  anything.

## 8. Referee and dispositions

Referee: `working/referee.txt` (20 Oct), with `working/referee_checks/`.
- rc0 reruns run 1 byte for byte.
- rc1_* is the referee's own code: a Jordan-frame solve, the decay rates and Boltzmann c, the N rule, Monte Carlo HPD
  levels, the Mukhanov–Sasaki spectrum and a Higgs-window scan.
- It found 1 MUST-FIX, 4 SHOULD-FIX and 13 MINOR items. All are accepted.
- Its summary: the freeze holds; the verdict follows from the frozen rules; check (a)'s FAIL is right under C3, which it
  judges the correct reading; the data section overstated its robustness.

| item | disposition |
|---|---|
| M1, the data-label claims rest on 1 − 2/N, which lies 0.0013–0.0015 below the exact spectrum | Accepted, and checked independently: this session's second-order flow n_s on run 1's background agrees with the referee's Mukhanov–Sasaki values to 2 × 10⁻⁵. The frozen label is kept as the frozen result. Changes: the exact-spectrum column added (§3); "not near the boundary" deleted; S1 and S2 corrected (threshold N_* = 51.55, ξ_BD = 0.41, inside the window); "if anything, conservative" withdrawn (§2); §0, §6, §7 and U2 rewritten |
| S1, the verdict, not only (a), depends on C3 | Accepted. The V-E verdict (ALIVE via (A1, B2), (A1, B3)), the loss of B1's reheating under V-E, HKNO, and the consistency argument added (§0, §4a, §7) |
| S2, the frame literature was selective; MMR use the other prescription | Accepted. LMNY's choice called implicit; MMR's prescription stated, with no label change (§4a, §4d; A_record) |
| S3, the qualifying pairs need a non-conformal PS coupling, a new declared input | Accepted (§0, §5, §6, U5, F1) |
| S4, BAO drives the dataset dependence | Accepted. One paragraph with the three context values, marked as not frozen inputs (§0, §3, §6) |
| m1, run time and the "about 09:44" in N1 | Accepted. N5 corrects N1 (the output was written at 09:42:30); the timing is explained (§7) |
| m2, B6 was already TENSION | Accepted (§3; N5) |
| m3, frame ratios equal up to 1.4% | Accepted (§4a; A_record §3(ii)) |
| m4, the metastable/global distinction at the band maximum | Accepted (§4a) |
| m5, "no longer an option for one sign" misread | Accepted (§6) |
| m6, ξ_BD missing for B5 and B6 | Accepted (§3 table) |
| m7, MATCHES-H1 at T_RH ≥ T_g/1.4 is generous | Accepted (§4b) |
| m8, r = 2(1 − n_s)² is leading order | Accepted (§0, §3) |
| m9, TCS's H is the PS sector's metric's expansion rate | Accepted (§4a, U4) |
| m10, the four-digit P-ACT-LB value is quoted by EGOV | Accepted (§1, §7; A_record) |
| m11, CMB-SPA under the variants | Accepted (§3) |
| m12, ξ_BD,crit uses X_J = 1, not the PASS line | Accepted (§4a table) |
| m13, the Higgs window is TCS l.383-387 | Accepted (§4d; N5. The frozen I4 is left as written) |

## 9. Proposed record updates and follow-ups (not applied)

**Record updates** (a later record turn; no existing file was edited here):
- **U1 (scoping §8, QG-I history check (a); §0 item 4; S11).** Replace "+2H² is 1.02 × the GW tolerance (marginal)" with:
  "with the PS sector on the fundamental metric (the declared theory's frame), the conformal mass R_J/6 is about 80
  times the tolerance at the pivot exit (X_J = 76–82). D5 does not survive scalaron inflation at conformal coupling, and
  TCS's H < M_s/2 fails by 3.8. The 1.02 compared the Einstein-frame H with an unrescaled tolerance"
  (`test_qg_i_2026-10`).
- **U2 (scoping §0 item 4, §8 QG-I prior).** Add: "with N tied to the scalaron's own reheating (T_RH = 1.7 × 10⁸ to
  4.7 × 10¹⁰ GeV inside the Higgs window), N_* = 50.3–52.2. P-ACT-LB-BK18 then gives EXCLUDED at ABP's order
  (s = 3.3–3.7), but the point is near the EXCLUDED/TENSION boundary with the exact Starobinsky spectrum (2.9–3.3
  inside the Higgs window); ACT's chains decide. CMB-SPA: CONSISTENT. The label follows BAO inclusion."
- **U3 (scoping §8, "the admissible window is therefore narrow, near ξ ≈ 30–35").** Add: "outside the record's Higgs
  window (TCS l.383-387) in both signs. Inside the window T_RH ≤ 4.7 × 10¹⁰ GeV, below every tested leptogenesis
  history."
- **U4 (TCS l.367-377, PS during inflation).** Add a caveat: "H is the expansion rate of the metric the PS sector couples
  to. For an R² scalaron that is H_J ≈ ΩH_E (Ω² ≈ 4N/3), not H_E. The criterion holds as written for an inflaton
  minimally coupled in the matter frame."
- **U5 (SPEC J9 pointer; scoping U5).** Replace "an outer R6 scalaron is OPEN for inflation" with "OPEN only with a PS
  curvature coupling away from the spectral conformal value (a declared input), PS broken during inflation by
  Hubble-induced terms (the D5-during-inflation computation, not done), and a leptogenesis history below 5 × 10¹⁰ GeV
  (not done)".
- **U6 (TCS l.383-387, the Higgs window).** Note that MMR's lower end, ξ ≳ 0.1, is computed with the renormalisation
  scale fixed in Einstein-frame variables (referee S2).

**Follow-ups.**
- **F1:** the D5-during-inflation extension, re-scoped as in §6. It needs a declared non-conformal PS curvature
  coupling, and it is the only open route for (a).
- **F2:** leptogenesis with scalaron reheating at T_RH ≤ 4.7 × 10¹⁰ GeV, including non-thermal N production.
- **F3:** P5 on ACT's released P-ACT-LB-BK18 chains (and their DESI DR2 counterpart), which would settle the
  near-boundary label. Downloading the chains needs the user's permission.
