# End-to-end vacuum test: a U(8)-symmetric rank-one sector plus the full one-loop potential

*18–19 Oct 2026. Brief: "Freeze and run the end-to-end test: a U(8)-symmetric rank-one sector (su(8)-adjoint exchange
at one coupling) plus the full one-loop MS-bar potential, on the whole linear arena; is D5 the global minimum and does a
window survive?"*

- **Files** (all in `working/`).
  - **Frozen protocol:** `E2E_FROZEN.txt`. It also holds the pre-run corrections C1–C3, the post-run notes N1–N5, the
    additions A1–A4 and A2b, and the post-referee notes R1–R6, each with its reason.
  - **Code:**
    - `e2e_common.py`: the potential and its analytic gradients;
    - `e2e_run.py`: Q1–Q4;
    - `e2e_q5_ll.py`: Q5;
    - `e2e_add.py`: A1, A2;
    - `e2e_add_A2b.py`;
    - `e2e_ll_windows.py`: A4.
  - **Runs:**
    - cited run: `e2e_run1_output.txt`, with `e2e_run1.json`;
    - Q5: `e2e_q5_run1_output.txt`;
    - A1, A2, A2b: `e2e_addA1_run1_output.txt`, `e2e_addA2_run1_output.txt`, `e2e_addA2b_run1_output.txt`;
    - A4: `e2e_ll_windows_run1_output.txt`, with its JSON;
    - development run of Q1: `e2e_dev1_q1_output.txt`.
  - **Referee:** `referee.txt`, with checks r0–r7 in `referee_checks/`.
- **The engine** is the record's, imported unchanged from `notes/rankone_orientation_2026-10/working/ro_common.py`.
- **Tags:** [R] record, [C] computed here, [C, ref] computed by the referee, [A] derived, [I] inference.

## 0. Result

- **The frozen verdict: FAIL (b)** [C]. The answer to the brief is no.
  - At the reference coupling κ_ref = 1.07, D5 is not the global minimum in any configuration.
  - At R all 34 starts end below D5. The lowest point found is a rank-8 state 31% below V_D5. Its Takagi ratios are 1,
    0.77, 0.53, 0.21, …; its colour marginals 0.52, 0.29, 0.14, 0.04; its weak marginals 0.87, 0.13. D5 is not even a
    radial vacuum there.
    - *Pointer added 20 Oct 2026* (referee m7 and check r7 of `notes/vacuum_gw_2026-10/`): this rank-8 state is the
      symmetric point. Its eight Majorana masses are all below 5 × 10⁻⁷, and its energy equals V(0) = 72 f_s(m₀²), the
      H loop's zero-point term at the tuned m₀² = +5.39 × 10⁻³, to six digits. The Takagi ratios and marginals above
      are those of a field of size about 10⁻⁶. So at κ_ref the point that beats D5 is the symmetric point, as at the
      NLL upper edge below.
- **Fixed order finds D5 the global minimum only on narrow islands,** and only when m₀² is tuned self-consistently (§3).

  | configuration | island |
  |---|---|
  | R | [1.018, 1.032] |
  | M1 (μ₀ = Λ/2) | [1.013, 1.060] |
  | A (a = σ) | [1.018, 1.045] |
  | M2 (μ₀ = 2Λ), W (w = m_R) | none |

  The tree window is 1 < κ < 8/7 = 1.143.
- **The protocol's scope limit: fixed order and leading log disagree at κ = 1.05 and 1.07** [C; C, ref r3d].
  - **The identity.** On the D5 ray, the fixed-order potential at μ₀ equals one RG step plus the one-loop potential at
    μ = w, exactly to one loop (checked to 2 × 10⁻¹⁴).
  - **So the two do not differ by large logs.** At D5 every ln(m²/w²) lies in [−2.1, 0].
  - **What they do differ by** is the threshold potential V₁(w), plus a linearised field-rescaling term.
  - **Why it decides.** V₁(w) has curvature −8 × 10⁻³ at κ_ref. It acts on a near-cancelled tree D5 quartic, whose
    leading-log curvature is only +1.8 × 10⁻³. Pure leading log drops it, so leading log is the less complete treatment,
    not the more reliable one.
- **Secondary result (reported, not deciding): a narrower band survives at R, below κ_ref** [C, ref r6, r7]. Two
  next-to-leading-log treatments agree:
  - one RG step plus V₁(w), with a full-arena multi-start;
  - a converged resummed flow plus V₁(w).

  In both, D5 is the global minimum for κ ≈ 1.01 to 1.062–1.065. That is a width of about 0.05, with edges uncertain by
  0.005–0.01. At the upper edge the symmetric point overtakes D5, so κ_ref = 1.07 lies outside. Pure leading log, which
  drops V₁(w), would put the upper edge at 1.079 (one step) or 1.085 (resummed).
- **Without the H self-loop the fixed-order window is [1.016, 1.129]** (Q4). The 72-component H self-coupling drives
  the shrinkage. The other loops are individually large but nearly cancel (§5).
- **The band's location depends on the family content** [C, ref r3(5)]. With three equally coupled families
  (illustrative), R's one-step band becomes [1.061, 1.128]. The record's g is three-family normalised (RS l.1690).
  - *Superseded on 19 Oct 2026* by `notes/vacuum_e2e_3fam_2026-10/` (frozen, refereed; its §0). The ×3 illustration
    (Tr Y_M†Y_M = 24g², tree fixed) is not a record texture. In the record's normalisation Tr Y_M†Y_M = 8g² summed
    over families, so three families enter only as shapes.
    - The record texture P-H has one dominant family, so it is this note's one-family model: κ_ref lies above its
      NLL band by 0.008 (one step + V₁(w)) and 0.0035–0.0055 (resummed + V₁(w)).
    - The [1.061, 1.128] band above is leading log only. With V₁(w) the ×3 band is [1.080, 1.114], and κ_ref lies
      below it.
    - Other record-class textures do move the band (class HIERARCHY-DEPENDENT), but only through the Majorana
      texture, and conditionally on how κ and the D5 point are carried across textures.
- **What it means** [I].
  - At the reference coupling, the declared U(8)-symmetric sector does not give D5 once the one-loop potential is
    included.
  - At a lower coupling, a band about 0.05 wide does give D5 at next-to-leading log, in this one-family model. So the
    end-to-end mechanism is viable in principle.
  - But it sits on a near-cancellation of the D5 quartic, and the band moves with the family content, two-loop terms
    and thresholds. The declared coupling still has to be placed in a narrow band, so the vacuum datum is not reduced to
    a principled input.

## 1. What was frozen

- **The declared sector** [R]. The su(8)-adjoint exchange at one coupling, W = c(q − t²/8) (ITER_04 l.409-419).
  - In canonical units, V_tree = m₀² T + (1/b)[(1 − κ) S + (κ/8) T²], with κ = c/b, T = tr G, S = tr G² and
    b = 1/(8g²).
  - The tree window is 1 < κ < 8/7. Inside it the tree minimum is the whole rank-one U(8) orbit.
- **The one loop**, in MS-bar at μ₀ and Landau gauge, has four parts:
  - the vector bosons of SU(4) and SU(2)_R;
  - the 72 H fluctuations, from the tree Hessian, including the Goldstones and taking the real part for negative
    eigenvalues;
  - the complex bidoublet, with masses a + eig(Tr_colour G)/(2b), four real degrees of freedom each;
  - the eight Majorana fermions.
- **Domain and mediators.** The mediators are integrated out at μ₀. A smooth wall enforces the EFT domain, in which
  every Majorana mass lies below μ₀.
- **The D5 point.** m₀² is tuned so that the D5 ray is stationary at the Majorana mass w. By symmetric criticality that
  is a critical point of V_eff. D5 is a vacuum if its radial curvature is positive.
- **D7, "D5 is the global minimum".**
  - D5 is a vacuum.
  - No start ends below V_D5 off D5's orbit, or at the wall.
  - There are 34 starts: 8 named competitors, perturbed by 10⁻³, and 26 seeded random ones at three radii.
- **The configurations.**
  - R: μ₀ = Λ, w = M_N, a = 0. *(30 Oct, spectral-action audit, Ua-8: w = M_N takes Test M's M_N/M_WR = 3.34 where this model gives √8. At the consistent w the rank-one orientation note's total one-loop tilt is 0.095–0.104 b (0.089–0.097 b at w = M_N), and this note's NLL band edge moves from about 1.063 to about 1.057, away from κ_ref = 1.07, an interpolation; no verdict changes.)*
  - M1 and M2: μ₀ = Λ/2 and 2Λ.
  - W: w = m_R.
  - A: a = σ.
  - The scales are Test M's (RESULTS_2026-09-25 l.245).
- **The rule.**
  - PASS-ROBUST, or PASS: a window of width ≥ 0.005 containing κ_ref, in every configuration or only at R.
  - FAIL (a): no window. FAIL (b): D5 is not the global minimum at κ_ref. FAIL (c): D5 is not a vacuum anywhere in the
    tree window.
  - Q4 (no H loop) and Q5 (leading log) are reported, not deciding. A disagreement with Q2 beyond 0.01 is stated as a
    scope limit.

## 2. Validation (Q1: 8 of 8) [C; C, ref r1b]

- **Run 1 overall is 8 of 9.** The ninth check, Q2's window test, fails: that is the verdict.
- **The record's quartic.** The H part equals (1/b) S, and the portal gives the bidoublet masses eig(Tr_colour G)/(2b).
  Both hold to 7 × 10⁻¹⁶.
- **The orientation test is reproduced.** On the rank-one orbit at the tree vacuum (R, κ = 1.07): vector 0.02585,
  bidoublet 0.01670 (a = 0) and 0.01289 (a = σ); fermion and H loop zero.
- **Gradients and Hessian.** The analytic gradients match finite differences to 10⁻⁹, the wall's included, and the
  analytic tree Hessian to 10⁻¹⁰.
- **Invariance.** The pieces are U(8)- or PS-invariant to 10⁻¹⁵.
- **The tree-only control.**
  - κ = 0.98: a higher-rank minimum.
  - κ = 1.07: rank one, degenerate along the orbit (3.5 × 10⁻¹⁶).
  - κ = 1.16: implemented as "not D7"; the data also satisfy the frozen WALL criterion.
- **The referee's independent implementation** has its own basis, generators and Hessian. It reproduces every piece to
  2 × 10⁻¹⁵, and the tuned m₀² and V_D5 at 12 points to 2 × 10⁻¹³.
- **Dev 1 against run 1.** They differ in the last digits, for example the timing (26.5 ms against 8.0 ms). Dev 1 used
  multithreaded BLAS and run 1 a single thread. The code was the same.

## 3. Fixed order (Q2, Q3) [C; C, ref]

| configuration | island (D7) | competitor gap just inside the edges, (V_comp − V_D5)/abs(V_D5) | competitor just outside: below / above |
|---|---|---|---|
| R | [1.018, 1.032] | +1.2e-2 / +2.9e-3 | colour-rank-4 decuplet / a colour–weak entangled state (sextet fraction 0.56) |
| M1 | [1.013, 1.060] | +6.1e-3 / +1.6e-2 | colour-rank-4 decuplet / a mixed higher-rank state |
| A | [1.018, 1.045] | +2.8e-4 / +7.9e-4 | colour-rank-4 decuplet / a mixed higher-rank state |
| M2, W | none | — | higher-rank states at every κ; for W, D5 is not a vacuum at almost every κ |

- **Island widths.** M1 0.047 > A 0.027 > R 0.014; none for M2 or W.
- **The islands depend on the tuning prescription** [C, ref r2(c)].
  - The self-consistent m₀² shift is 2.7 times (κ = 1.07) and 3.5 times (κ = 1.03) the first-order shift, because the
    H loop feeds back.
  - With first-order tuning, D5 is not a radial vacuum even at κ = 1.03.
  - So the edges above are specific to the self-consistent prescription and are not physics at the quoted digits.
- **A protocol deviation** (R1). The frozen Q2 bisects every grid transition, but the script bisected only around a
  window containing κ_ref. The islands were therefore bisected later, as A1. That is frozen Q2/Q3 work done late; it
  does not affect the verdict.
- **A label correction** (N1). The script printed "FAIL (c) or (a)". The rule's text gives FAIL (b): D7 holds at some κ,
  and D5 is a vacuum for κ ≤ 1.04.
- **The search covers the competitors** [C, ref r5a]. 145 further starts (another seed, radii 0.3–3 r_w, ranks 2–8)
  at five island points found no lower point off D5's orbit.

## 4. Why fixed order and leading log disagree [C, ref r2, r3d; C]

- **The identity, exact at one loop on the D5 ray** [C, ref r3d]:

  V_FO(r; μ₀) = V_LL,μ₀(r; t) + V₁(r; μ = w) + const.

  - V_LL,μ₀ is one RG step in matching-scale-normalised fields.
  - The radial force and curvature agree to 2 × 10⁻¹⁴. The tuned m₀² and the curvature at κ = 1.07 come out unchanged.
- **The decomposition at κ = 1.07, tuned m₀²** [C, ref r2(b)]. The fixed-order loop curvature, −3.18 × 10⁻², splits
  into:
  - a log part, −2.37 × 10⁻², which the RG step absorbs;
  - the threshold V₁(w), −8.0 × 10⁻³, of which the H loop is −6.9 × 10⁻³.

  Against these the leading-log tree curvature is +1.8 × 10⁻³. At κ = 1.02–1.05, V₁(w) is −8.3 to −8.8 × 10⁻³.
- **So the decisive term is the threshold part, not a large log.** It decides because the tree D5 quartic,
  (1 − 7κ/8)/b, is a near-cancellation inside the window (0 to 0.29). Every O(1/16π²) term then matters.
- **The radial curvature at the tree vacuum** (A2; tree m₀², κ = 1.07):

  | piece | dV/dr | d²V/dr² |
  |---|---|---|
  | tree | 0 | +1.17e-2 |
  | vector | −2.6e-4 | −6.6e-3 |
  | fermion | +3.2e-4 | +8.2e-3 |
  | bidoublet | −1.8e-4 | −4.8e-3 |
  | H loop | −4.9e-4 | −2.33e-2 |

  The point is not stationary there, and its radial curvature is negative.
- **The H loop's curvature is mostly from massive modes** (A2b; C, ref r2(a)).
  - The massive modes give −2.07 × 10⁻² exactly.
  - The 15 modes that are massless at the tree vacuum add −1.8 to −3.3 × 10⁻³ at finite-difference steps h/r = 10⁻² to
    10⁻⁶: 8–14%, and log-divergent as h → 0.
  - The earlier "2%" quoted the drift per decade of h, not the share.

## 5. Without the H self-loop (Q4) [C; C, ref r3(4)]

- **The window is κ ∈ [1.016, 1.129],** width 0.113, against the tree's 0.143.
  - Below it the colour-rank-4 decuplet wins.
  - Above it the tuned m₀² turns positive and the symmetric point wins.
- **The other loops nearly cancel.** At κ = 1.07 the leading-log running of the D5 quartic is 16π² dQ_D5/dt = 10.4.
  It splits as:

  | piece | contribution |
  |---|---|
  | H self-coupling | +11.5 |
  | vector | +4.1 |
  | bidoublet | +2.6 |
  | fermion | −5.3 |
  | Yukawa legs | +0.7 |
  | gauge legs | −3.3 |

  The non-H pieces are individually large but sum to −1.2. That is why switching the H loop off nearly restores the
  tree window.

## 6. Leading log and next-to-leading log (Q5, A3, A4; referee r3–r7) [C; C, ref]

- **R's upper edge by treatment.** Every row is one loop with the same inputs.

  | treatment | upper edge at R | source |
  |---|---|---|
  | fixed order (D5 radial vacuum to 1.042; D7 island to 1.032) | 1.032 | run 1, A1 |
  | one RG step, μ₀-normalised fields | 1.065 | ref r3b, r3e |
  | one step + V₁(w), full-arena multi-start (D7 at 1.02–1.06, fails at 1.07) | 1.062 | ref r6, r6b |
  | resummed flow + V₁(w) (at 1.07, D5 lies above the symmetric point) | 1.065 | ref r7, r7b |
  | one step, renormalised fields (A4) | 1.079 | A4 |
  | resummed flow, leading log only | 1.085 | ref r4(d) |

  - **The NLL edge.** The two treatments with V₁(w) agree on 1.062–1.065. Their edge is the symmetric point overtaking
    D5, the same mechanism as Q4's upper edge.
  - **The lower edge** lies between 1.007 and 1.014 across treatments. There the colour-rank-4 decuplet I₄ ⊗ uuᵀ takes
    over (ITER_05 l.271).
- **A4's one-step windows in renormalised fields** (frozen Q5 plus additions A3 and A4). They are one truncation among
  several.

  | configuration | t = ln(w/μ₀) | one-step window | in μ₀-normalised fields | resummed upper edge |
  |---|---|---|---|---|
  | M1 | −1.19 | [1.0075, 1.0988] | [1.0080, 1.0942] | — |
  | R | −1.89 | [1.0113, 1.0788] | [1.0129, 1.0652] | 1.085 |
  | M2 | −2.58 | [1.0138, 1.0600] | [1.0179, 1.0321] | — |
  | W | −3.09 | [1.0163, 1.0463] | none | 1.061 |

  "A window survives in every configuration" holds only in A4's truncation. In μ₀-normalised fields W has none.
- **The renormalised one step is not a small correction.**
  - It changes the H-block quartic by 38–42% (Frobenius norm) [C, ref r4(b)].
  - The linearised legs term adds +0.031 to R's Q_D5(1.07), turning −0.009 into +0.022. The true field rescaling is
    multiplicative and cannot change that sign.
  - The resummed flow, converged in its RK4 steps, gives +0.039.
- **The one-step mass running.**
  - It is outside its range: the block masses run by 27–88%.
  - The decuplet–sextet ratio u₁₀/u₆ is inflated: 1.17 (R), 1.36–1.39 (M2) and 1.77–1.94 (W), against 1.09–1.14
    exponentiated.
  - At R the split is not needed: D7 holds at ratio 1 too [C, ref r5b]. At M2 and W that is untested.
- **The bidoublet's mass at μ₀.** A4 started its mass running with the bidoublet at m₀² instead of a, so "A coincides
  with R" was wrong. Recomputed consistently, A gives the same leading-log outcome at the points tested [C, ref r5b].
- **The leading-log search** [C, ref r5b]. 145 further starts at κ = 1.05 and 1.07 found nothing lower than D5. Six
  ended on pure-sextet local minima 64–88% above V_D5. D5 is the global minimum, not the only minimum.

## 7. What it means [I]

- **The answer to the brief.**
  - Under the frozen rule, no. Beyond fixed order, the next-to-leading-log check gives the same answer at κ_ref.
  - D5 is the global minimum of the one-loop potential only for a narrower, lower coupling band: about [1.01, 1.063] at
    R at next-to-leading log, in this one-family model.
- **For the vacuum datum.** The test does not reduce the datum to a principled input. What it shows is conditional:
  given a declared U(8)-symmetric exchange whose coupling sits in a band about 0.05 wide, the full one-loop vacuum on
  the linear arena is D5. Rank one and the product orientation then both come out right.
- **The orientation result of the earlier test is not contradicted.** On the rank-one orbit the loop still favours D5.
  What fails at κ_ref is the competition with the symmetric point and with higher-rank states.
- **Before relying on the band,** three things must be fixed:
  - the family content of the Majorana Yukawa, which moves the band by about 0.05;
    - *superseded on 19 Oct 2026* (see the pointer in §0): the record texture keeps the one-family band;
  - two-loop running: at the upper edge Q_D5 is about 0.02–0.04, the size of a two-loop term (about 0.015);
  - the threshold matching of the mediators.

## 8. Scope and limits

- **The family content.** One family. The record's g is three-family normalised, and three families move the band by
  about 0.05 (§0).
  - *Superseded on 19 Oct 2026* (see the pointer in §0): with the record's three-family structure the record texture
    keeps this band, and κ_ref stays outside it. The ×3 shift came from a non-record normalisation.
- **Loop order and scale.** One loop, with a single scale μ = w in the leading-log potential over the whole arena.
  Points near the wall are not RG-improved, which is harmless for the competitors found.
- **Two loops** can move the edges, for the size reason given in §7.
- **The fixed-order islands** depend on the self-consistent tuning prescription.
- **The bidoublet in the resummed flow** [C, ref m11]. With a = 0 its running mass is negative at w, u_φ = −0.34. Where
  the tuned m₀² is positive, near the upper edge, the four φ components without a portal mass are then tachyonic, and
  φ = 0 is not stable. That lies outside this arena, alongside the hierarchy tuning.
- **The mediators** are heavy and integrated out at μ₀ [C, ref m12].
  - The pure-mediator loop is U(8)-invariant and can be absorbed into κ and γ = 0, but that is only part of the
    threshold.
  - The su(8)-adjoint mediators carry PS charge. Their mixed gauge–mediator loops are PS-invariant but not
    U(8)-invariant. They enter at O(g²κ/16π²), the order that decides the window, and they are not included here.
  - The orientation test already found strong mediator-mass sensitivity: its vector tilt falls from 0.026 to 0.0012 at
    M_X ≈ w (rankone_orientation NOTE.md l.390-393).
  - This is a limit on the band, not an absorbed effect.
- **The model.** Colour-universal complex bidoublet; constant fields; flat space.
- **The searches** use 34 starts, plus 145 more at selected points. That is strong evidence, not a proof of global
  minimality.

## 9. Runs

| run | what | outcome |
|---|---|---|
| dev 1 | Q1 alone (development; multithreaded BLAS) | 8 of 8 |
| run 1 | Q1 (8 of 8); Q2 for five configurations; Q4, with bisection | 502 s; 8 of 9 overall; FAIL (b) |
| Q5 run 1 | leading log at R, with A3's points | 318 s |
| A1 run 1 | island bisection (frozen Q2/Q3 work done late; R1) | R, M1 and A islands |
| A2, A2b | piece decomposition; step test | §4 |
| A4 run 1 | one-step leading-log windows for R, M1, M2 and W | 2413 s |

## 10. Referee and dispositions

The referee (`working/referee.txt`, 19 Oct) found 4 MUST-FIX, 9 SHOULD-FIX and 12 MINOR items. Its checks r0–r7 are in
`working/referee_checks/`, including an independent implementation and next-to-leading-log runs. All items were
accepted. The first draft of this note led with the leading-log band as the answer, containing κ_ref; that was wrong,
and this version replaces it.

| item | disposition |
|---|---|
| M1, "fixed order breaks down; RG is the remedy" | Accepted. Replaced by the one-loop identity and the threshold V₁(w) as the decisive piece (§0, §4). |
| M2, "the step is 5% of the couplings" | Accepted. The step is 38–42% of the H-block quartic; the resummed shift is quoted (§6). |
| M3, leading-log edges and "contains κ_ref" | Accepted. A treatment table for R's edges; the NLL band at R, about [1.01, 1.063], below κ_ref; "every configuration" restricted to A4's truncation (§0, §6). |
| M4, a post-hoc result presented as the answer | Accepted. The note leads with the frozen FAIL (b); leading log and NLL are a labelled secondary; §7 is conditional. |
| S1, bidoublet mass at μ₀ in A4 | Accepted. "A = R" withdrawn; A recomputed consistently gives the same outcome at the points tested (§6). |
| S2, one-step mass running | Accepted. Numbers corrected; the split is not needed at R and untested at M2 and W (§6). |
| S3, the "2%" | Accepted. Massive −2.07e-2 against massless 8–14% and log-divergent (§4); N5 corrected by R2. |
| S4, family content and the cancellation | Accepted. The budget table (§5); three families move the band by about 0.05 (§0, §7, §8). *Superseded on 19 Oct 2026; see the pointer in §0.* |
| S5, protocol deviation and A1's label | Accepted. R1 records the deviation; A1 relabelled; Q3's inside-edge gaps reported (§3). |
| S6, tuning prescription | Accepted. The islands are labelled prescription-specific (§0, §3). |
| S7, the competitor's classification | Accepted (§0). |
| S8, the island trend | Accepted (§3). |
| S9, a circular comparison | Accepted. Reported as the protocol's scope limit (§0, §4). |
| m1–m12 | Accepted: Q1 counts (§2, §9); "linear in t" is by construction (§6); "negative radial curvature" (§4); Q1g at 1.16 (§2); BLAS threads in dev 1 (§2); commit the frozen text before running next time (R6); single μ = w (§8); "not a radial vacuum" (§6); global, not only (§6); two loops (§7, §8); the bidoublet tachyon in the resummed flow (§8); the mixed gauge–mediator threshold is a limit, not absorbed (§8; R7). |
