# Check ST: the Σ norm tied to the triplet norm, and λ_N, at the benchmark (24 Nov 2026)

**Status: TIE-HOLDS; LAMBDA_N NOT-INERT, COMPENSATED (the frozen labels of PROTOCOL_ST s.3).** Refereed once
(`working/referee_st/REFEREE_ST.txt`: labels and numbers ACCEPT; MAJOR REVISION of the reading). Revised here.
`DISPOSITIONS_ST.txt` takes precedence over this note, `working/out/SCORE_ST.json` and the protocol's background
paragraph. Protocol frozen 2026-11-24T12:56:15Z (prefix sha256 5889c732...0ce2; FREEZE_WITNESS_ST.txt). One deviation,
a post-hoc diagnostic (DEVIATIONS_ST D1).

**Follow-up, Check ST-R (section 9; refereed once; `DISPOSITIONS_STR.txt` takes precedence over that section):**
TIE-R-HOLDS; RULE-KEEPS, for the rule re-applied with R6's (y, s) held. With the mixing E(m_R) held instead, pS moves
M_h by 1 GeV or less [referee]. Section 9 qualifies the statements on pS and λ_N in sections "In short" and 6.

**Follow-up, Check ST-E (section 10; refereed once; `DISPOSITIONS_STE.txt` takes precedence over that section):**
the mixing-held map on frozen evidence, with ORDER. MIXING-REDUCES (1.03 GeV over pS = 0.7-1.4); pS and λ_N pass
the seven flags at fixed mixing. The count stays 7: q and b84/b86 are one Higgs lever, c86(m_R), and pS remains an
input. pF and λ_N also act on M_h directly.

**Follow-up, Check ST-L (section 11) and Audit AA-R (`../added_items_reaudit_aar_2026-11-24/`; refereed once
together; `DISPOSITIONS_AAR.txt` there takes precedence):** section 10's two open items. λ_N passes Check IC's own
procedure over 0.3-3 with ORDER but loses K1's margins at 3; it stays class C. The hard-item list is restated at
m_R and the count stays 7.

**Why.** The author, 24 Nov, after the status review of the light-Higgs benchmark: "Yes, test the tie". The review had
noticed that the benchmark's Σ norm quartic is 0.90 of the triplets' and that no grid had sampled equality.

"[referee]" marks numbers from the referee's own code, post hoc and outside the frozen protocol.

## In short

- **The boundary.** The benchmark (GL-JN4 K1) starts from c0 = (√λ_N A + √pF F + √pS S)², with A, F, S the norms of
  the triplets Δ, the bidoublet Φ and Σ, and λ_N = 1, pF = 0.3, pS = q pF = 0.9. The tie is pS = λ_N: Σ and the
  triplets share one norm.
- **The tie passes the frozen flags, without K1's margins.** At pS = 1 with nothing else changed (T1; a, y, s
  re-solved) every flag of Check IC's kind holds, with D5 and its mirror lowest in 103 starts and in 28 more of the
  referee's.
  - M_h with dK1 is 127.40 GeV (K1: 124.75), 0.8 GeV below the window's upper edge. M_WR = 1.249 m_R (K1: 1.144).
  - It is not a benchmark of K1's standing [referee]. Its scale row leaves the window from 1.5 m_R (129.25 GeV at
    2 m_R), and so does one of the four M_t and α_s variations (128.34 GeV). K1 stays inside on all of these.
  - A tie benchmark with K1's Higgs mass needs pF raised by 16 % (computed at +12.7 %: 125.23 GeV [referee]).
- **At pF = 0.3 the Higgs window confines pS to 0.81-1.03.** The fit closes, the band holds and (iv) keeps its sign
  over the whole of pS = 0.7-1.4.

| pS | 0.7 | 0.8 | 0.9 (K1) | 1.0 (T1) | 1.1 | 1.25 | 1.4 |
|---|---|---|---|---|---|---|---|
| M_h with dK1 (GeV) | 118.96 | 121.97 | 124.75 | 127.40 | 129.73 | 132.67 | 135.04 |
| M_WR / m_R | 0.956 | 1.048 | 1.144 | 1.249 | 1.355 | 1.517 | 1.680 |

  - The tie lies 3 % inside the interval's upper end.
  - This is not a new lever. With the direction of the PQ-charged couplings held, a change of pS changes the amplitude
    that closes the fit and with it the mixing E(m_R), which runs from 0.020 to 0.048 across the map. M_h follows
    the record's existing E lever (the same curve as GL-JN4's b84 table, to 0.05-0.4 GeV [referee]).
  - Sizes: 0.25-0.27 GeV per 1 % of pS, against 0.30 for b84, 0.18 for pF on the tie and about 4 for a portal.
- **λ_N is a weak direction.** On the tie at fixed weights (pF/λ_N = 0.3), M_h with dK1 is 129.10, 128.31, 127.40,
  126.67 and 126.25 GeV at λ_N = 0.3, 0.5, 1, 2 and 3: 2.8 GeV per decade.
  - The frozen word is NOT-INERT, because λ_N = 0.5 and 0.3 leave the window there (by 0.11 and 0.90 GeV). That is
    the tie's offset: the line starts 0.8 GeV from the edge.
  - At K1's own weights λ_N = 0.3 and 3 hold the window and the other five flags (126.59 and 123.52 GeV [referee, no
    ORDER]). *Pointer, section 9:* this is for the held direction only. With the rule re-applied, λ_N = 0.3 at K1's
    weights fails the window (121.74 GeV, frozen evidence).
- **The count is unchanged.** q can be replaced by the tie, but under Audit AA's rules that swaps a number for a
  condition: 7 hard items. λ_N stays a declared setting. Nothing lowers the baseline count, and M_h is still fitted.

## 1. Question and protocol

- PROTOCOL_ST s.1: K1's Majorana couplings, sign, direction of the four PQ-charged couplings and portals are held; only
  (λ_N, pF, pS) change, and a, y, s are re-solved by continuation from K1.
- Part T: the tie at pF = 0.3 (T1), with a re-tune of pF (T2) only if T1 fails. Part W: pS = 0.7, 0.8, 1.1, 1.25, 1.4
  (flags without ORDER). Part L: λ_N = 0.3, 0.5, 2, 3 on the tie at fixed weights, with re-tunes of the ends if they
  fail.
- Flags (s.2), as in Check IC: F, N1, N2_hess, N3, N4, parity_ok, and ORDER where the other six hold.
- The protocol's background paragraph says that the 126-type multiplet "already shares one Yukawa matrix in the
  record's declared forms". That is not so at the benchmark (DISPOSITIONS_ST F6; section 6 below).

## 2. What was built (working/)

- st_run.py: the controls and variants (st_controls_run1_output.txt; st_run_a/b/c_run1_output.txt; out/ST_*.json).
  Every output carries the sha256 of each engine module it loaded.
- st_score.py: out/SCORE_ST.json (st_score_run2_output.txt). Run 1 stopped on the diagnostic's file before any label;
  two lines were added to skip it, and the earlier version was not kept.
- st_diag17.py: the diagnostic of DEVIATIONS_ST D1 (out/ST_DIAG17.json).
- referee_st/: the referee's scripts, logs and report.

## 3. Controls (all before any variant)

| control | result |
|---|---|
| ST-C1 (K1 through the same path) | M_h with dK1 and M_WR/m_R reproduce the stored record within tolerance; flags equal: PASS |
| ST-C2 (ORDER re-implementation, starts 0-7) | values within 1e-9: PASS |
| ST-C3 (the λ_N switch) | GL-SQ's job 45 at λ_N = 3: M_WR/m_R to 1.2e-13, M_h to 2.4e-8 GeV: PASS |
| ST-C4 (the square) | residual ≤ 2.2e-16 at every variant: PASS |

## 4. Results (out/ST_*.json)

| variant | λ_N | pF | pS | a | M_h with dK1 (GeV) | M_WR/m_R | (iv) | lowest non-zero Hessian level | ORDER | word |
|---|---|---|---|---|---|---|---|---|---|---|
| K1 (stored) | 1 | 0.3 | 0.9 | 0.967 | 124.75 | 1.144 | +0.0334 | +0.0368 | D5 first | |
| T1 | 1 | 0.3 | 1 | 1.103 | 127.40 | 1.249 | +0.0398 | +0.0334 | D5 first, 103 starts | PASSES |
| W070 | 1 | 0.3 | 0.7 | 0.685 | 118.96 | 0.956 | +0.0180 | +0.0356 | not run | window fails |
| W080 | 1 | 0.3 | 0.8 | 0.828 | 121.97 | 1.048 | +0.0260 | +0.0369 | not run | window fails |
| W110 | 1 | 0.3 | 1.1 | 1.236 | 129.73 | 1.355 | +0.0458 | +0.0301 | not run | window fails |
| W125 | 1 | 0.3 | 1.25 | 1.433 | 132.67 | 1.517 | +0.0541 | +0.0253 | not run | window fails |
| W140 | 1 | 0.3 | 1.4 | 1.625 | 135.04 | 1.680 | +0.0619 | +0.0206 | not run | window fails |
| L03 | 0.3 | 0.09 | 0.3 | 1.034 | 129.10 | 1.687 | +0.0364 | +0.0294 | not run | window fails |
| L05 | 0.5 | 0.15 | 0.5 | 1.072 | 128.31 | 1.427 | +0.0385 | +0.0315 | not run | window fails |
| L2 | 2 | 0.6 | 2 | 1.128 | 126.67 | 1.165 | +0.0401 | +0.0347 | D5 first, 26 starts | PASSES |
| L3 | 3 | 0.9 | 3 | 1.142 | 126.25 | 1.137 | +0.0401 | +0.0352 | D5 first, 103 starts | PASSES |
| L03r | 0.3 | 0.1124 | 0.3 | 0.885 | 124.76 | 1.691 | +0.0290 | +0.0375 | D5 first, 103 starts | PASSES |

- In every row the fit closes, the band holds, the Hessian check holds, the vacuum is long-lived, (iv) is positive and
  the boundary is parity-invariant. Where a row fails, it fails on the Higgs window alone. In part W that is a
  statement about six flags: ORDER was not run there.
- At T1: tan β 0.577 (K1: 0.564), |E(m_R)| 0.0322 (K1: 0.0283), M_3 = 4.19×10¹³ GeV (K1: 3.85×10¹³). The lowest end
  that is not D5 lies 4.53×10⁻³ above it (K1: 4.58×10⁻³), after the diagnostic of D1.
- The re-tune at λ_N = 0.3 took five trials, with a slope of about −50 GeV per decade of pF. At λ_N = 1 on the tie
  the slope is −41.9 GeV per decade [referee]. GL-SQ's −16 is on another slicing (b84 re-solved at each point).
- W070, W080 and the window's lower end are in the engine's EXT convention for the GW point, K1 and above in M1; the
  difference is about 0.05 GeV.

**The referee's points** (working/referee_st/; boundary built independently, other starts):

| point (λ_N, pF, pS) | M_h with dK1 (GeV) | M_WR/m_R | six flags | what it tests |
|---|---|---|---|---|
| (1, 0.3, 1.0) | 127.401 | 1.2492 | all hold | T1 reproduced |
| (1, 0.3, 1.03) | 128.13 | 1.281 | all hold | the window's upper end |
| (1, 0.3, 0.81) | 122.25 | 1.057 | all hold | the window's lower end |
| (1, 0.338, 1.0) | 125.23 | 1.251 | all hold | pF on the tie |
| (0.3, 0.09, 0.27) | 126.59 | 1.564 | all hold | λ_N = 0.3 at K1's weights |
| (3, 0.9, 2.7) | 123.52 | 1.049 | all hold | λ_N = 3 at K1's weights |

- T1's scale row, with B recomputed at μ′ = 0.5, 0.7, 0.85, 1, 1.25, 1.5, 2 m_R: 126.32, 126.56, 126.83, 127.13,
  127.67, 128.22, 129.25 GeV. K1's row is 122.97-127.83 GeV.
- T1 under M_t ± 0.30 GeV: 128.15 / 126.66 GeV; under α_s ± 0.0009: 126.46 / 128.34 GeV.

## 5. Labels and predictions (out/SCORE_ST.json; re-derived by the referee)

- T1 passes: **TIE-HOLDS**.
- L05 fails, so the rule gives **LAMBDA_N NOT-INERT**; the one failing end that has a re-tune (L03) passes after it:
  **COMPENSATED**. L05 has no re-tune in the protocol, and it fails by 0.11 GeV: NOT-INERT against INERT-PARTIAL
  turns on that margin. The consequence for the count is the same under both words.
- Predictions, scored as written: Q1 TRUE (M_WR/m_R 1.249), Q3 TRUE, Q4 TRUE, Q6 TRUE (monotone), Q7 TRUE (L3
  passes). Q2 FALSE (127.40 GeV, above my 124.9-126.8). Q5 FALSE (pS = 0.8 and 1.1 both fail the window: I
  underestimated the slope by a factor of about 2.4). Q8 FALSE and Q9 FALSE, as expected (30 % and 25 %).

## 6. Reading [A], as revised after the referee

- **What the tie does and does not show.**
  - The benchmark's seven flags hold with pS = λ_N in place of pS = 0.9 λ_N.
  - It is weak evidence for the tie itself. The tie was noticed because 0.90 is near 1, the passing interval is
    0.81-1.03, and the tie sits 85 % of the way up it. A value chosen for a reason other than M_h could have landed
    outside as easily.
  - T1 does not have K1's margins (the scale row from 1.5 m_R, one α_s variation, and GL-JN4's "with room" interval
    all fail). A tie benchmark with K1's Higgs mass needs pF + 16 %, or b84 lower by about 9 % (an estimate). Either
    is a number re-set with M_h in view.
- **The mechanism.** pS acts through E(m_R). On this slicing the direction of the PQ-charged couplings is K1's and
  only the amplitude is re-solved; raising pS raises the amplitude the top fit needs, and with it the mixing. GL
  NOTE §7.13 already says the light sector at this benchmark is a function of E(m_R). With the stage-A rule re-applied
  at each boundary pS need not move M_h at all. That was outside the protocol and not run.
- **Relation to the record's "thin line".** GL-SQ found its passing points on q pF = 0.90 at 0.25-decade steps, said
  the line might hold more points between them, and re-solved b84 at each point. The width map lies inside one of its
  grid steps and contradicts nothing. It adds that, at pF = 0.3 on K1's slicing, the band allows pS = 0.7-1.4 and
  the window 0.81-1.03. Audit AA's dispositions already list pF and q among the hard items that move M_h.
- **λ_N.** About 3 GeV per decade, on the tie and at K1's weights alike. *Pointer, section 9:* with the direction held
  only; with the rule re-applied the sign reverses and λ_N = 0.3 fails the window. Audit AA had "I1 not computed"; it is now
  sized. I1 stays a declared setting because the supporting points at K1's weights are post hoc and without ORDER,
  not because λ_N was shown to break the benchmark.
- **The count.** Audit AA's frozen rule takes the more conservative class, and a tie counts only if it rests on a
  premise already in the baseline. One norm per Spin(10)-type multiplet is not in the baseline. So q is swapped for a
  condition and the hard items stay at 7. That figure also assumes that Check IC's four inert items stay inert at T1,
  which is plausible and untested.
- **The motivation is a premise, and weaker than I stated.**
  - One norm per Spin(10)-type multiplet is not a symmetry of the Pati-Salam theory at Λ_b, the sextet of the 126 is
    absent (B2), and the equality is not preserved by the running.
  - Σ and the triplets do not share a Yukawa matrix at the benchmark. That tie is the declared principle P-Y of the
    10 Oct scoping, which is not in force at K1: s = 0.0061 for Σ against f₃ = 0.403 for the triplets. The record's
    flavour scoping calls the two couplings independent in every source.
  - The record's objections to the square itself (wrong-signed from a tree singlet, not stable under running) are
    untouched.

## 7. Limits

- **The direction is held.** K1's direction of the four PQ-charged couplings is used at every variant. This decides
  the lever statement and the λ_N word; with the stage-A rule re-applied, parts W and L could read differently.
- **K1's Majorana couplings are held** and the neutrino side is not re-run. M_3 moves by +9 % at T1, +24 % at L05 and
  +45 % at L03 and L03r. "Passes" means the seven flags only; no variant is a joint point of GL-JN4's kind.
- **One matching.** M_h is the record's one-loop value with dK1 at μ = m_R. The two-loop matching and Checks LD, RI
  and IH were not re-run. Whether T1 meets Check IH's requirement was not computed.
- **ORDER.** The width map has none; inside the passing interval ORDER is known at pS = 0.9 and 1.0 only. L2 used
  every fourth start (26), which cannot change a label. The referee's five new points have no ORDER.
- The lower end of the passing range in λ_N on the tie (about 0.55) is interpolated.

## 8. What it means for the record

- The benchmark's boundary can be written with the Σ norm equal to the triplet norm. That removes q as a free number
  and adds a condition; the count of hard items stays at 7.
- The tie's own point passes at one matching scale only. A tie benchmark of K1's standing would need pF re-set by
  16 % and then K1's full chain (the neutrino side, the scale rows, the two-loop matchings). None of that was run.
- New sizes for Audit AA's table: pS 0.25-0.27 GeV per 1 %, pF 0.18 GeV per 1 % on the tie, λ_N about 3 GeV per
  decade.
- The derivation target is unchanged: the mixing E(m_R), which every one of these numbers acts through.
  *Pointer, section 10:* pF and λ_N also act on M_h directly at fixed mixing; pS does not, to about 1 GeV.
- Record lines: none applied yet. Riders are proposed for the GL NOTE, Audit AA's note, Ranking RK and the premise
  inventory.

## 9. Check ST-R: the same map with the direction rule re-applied at each boundary (24 Nov 2026, later)

**Status: TIE-R-HOLDS; RULE-KEEPS; pS not inert under the rule (the frozen labels of PROTOCOL_STR s.3), all for the
rule re-applied with R6's (y, s) held.** Refereed once (`working/referee_str/REFEREE_STR.txt`: labels and numbers
ACCEPT; MAJOR REVISION of the reading). Revised here. `DISPOSITIONS_STR.txt` takes precedence over this section,
`working/out/SCORE_STR.json` and DEVIATIONS_STR D2's diagnosis. Protocol frozen 2026-11-24T14:53:48Z (prefix sha256
c1726b97...1636; FREEZE_WITNESS_STR.txt). Two deviations (DEVIATIONS_STR): D1, the ORDER search carries Check ST's
tightening step (never triggered); D2, control STR-C1 fails as frozen on one clause.

**Why.** The author, 24 Nov: "Rule re-applied first". Check ST held K1's direction of the four PQ-charged couplings;
its referee noted (F3c) that with the stage-A rule re-applied at each boundary pS need not move M_h at all.

### 9.0 In short

- **The answer depends on what "the rule re-applied" holds fixed.** The span of M_h with dK1 over pS = 0.7-1.4 is:

| slicing | what is held | span of M_h (GeV) | standing |
|---|---|---|---|
| direction held (Check ST) | K1's direction; the amplitude re-solved | 16.1 | frozen |
| rule re-applied, (y, s) held (this check) | R6's (y, s): tan β fixed, the mixing re-computed at each boundary | 10.1 | frozen |
| mixing held | E_ud(m_R) at K1's 0.0283; b84/b86 solved for it | 1.0 | [referee], post hoc, no ORDER |

- **The frozen reading keeps the lever.** With R6's (y, s) held the rule re-computes its target mixing at each
  boundary (0.022 to 0.039 across the map), and M_h follows it: 0.14-0.16 GeV per 1 % of pS near the tie.
- **With the mixing held, pS nearly drops out.** M_h is 125.70, 124.75, 124.67 and 125.18 GeV at pS = 0.7, 0.9, 1.0
  and 1.4, with all six flags [referee]. The fitted number is the size of the mixing E(m_R); GL-HR reached its light
  Higgs by relaxing the cap on that size.
- **The tie passes on the frozen reading with K1's margins except at 2 m_R.** 126.40 GeV, all seven flags; scale row
  125.08-128.51 GeV, outside at 2 m_R by 0.31 GeV [referee].
- **λ_N is the boundary number with a direct effect at fixed mixing** (about −3.3 GeV per decade [referee]). On the
  frozen reading λ_N = 0.3 at K1's weights fails the window.
- **The count stays 7.** Open: a frozen map with the mixing held, with ORDER, is the run that could make q inert.
  *Pointer, section 10:* run (Check ST-E). The map holds; the referee ruled that q stays class C and the count 7.

### 9.1 What was run

- At each boundary the stage-A rule (GL-HE's, on the tied vectors) is re-applied with the boundary's (λ_N, pF, pS) in
  place of point A's numbers and everything else in its setting held: R6's (y, s), the Majorana setting 0.4 D, the
  target E_R6 computed at that boundary. Then, with K1's Majorana couplings, a, y, s are re-solved from K1's solution
  (one Newton solve sufficed at every variant).
- Part R: pS = 0.7, 0.8, 1.0 (the tie), 1.1, 1.25, 1.4 at λ_N = 1, pF = 0.3. Part K: λ_N = 0.3 and 3 at K1's own
  weights. ORDER at the tie; it was also due at pS = 0.7 and 1.4, where the window fails and it was not run.
- Files: working/str_run.py, str_score.py, str_diag_c1.py; str_controls_run1_output.txt, str_run_a/b/c/d_run1_output.txt;
  out/STR_*.json, out/SCORE_STR.json; referee_str/.

### 9.2 Controls

| control | result |
|---|---|
| STR-C1 (the rule at K1's boundary reproduces the stored rule) | b′ within 1.2e-13 (tolerance 1e-12) and rank 4, but E_R6 within 3.7e-14 against a frozen 1e-14: **FAILS AS FROZEN** |
| STR-C2 (K1's record on the reproduced direction) | M_h with dK1 to 3e-8 GeV, M_WR/m_R to 1e-12, six flags: PASS |
| STR-C3 (the direction scaled by 1.1) | a to 1e-11: PASS |

- STR-C1's miss belongs to the stored file. The engine is deterministic at a fixed BLAS setting: the engine's own
  rule gives 3.7e-14 single-threaded (bit for bit this control's number [referee]) and 3.2e-14 with default threads.
  The stored rule was written under another configuration. My first diagnosis ("not a thread effect") was wrong
  (DISPOSITIONS_STR F6). The tolerance was mine and too tight; the control is reported as failed, not re-scored.

### 9.3 Results on the frozen reading (out/STR_*.json)

| pS | 0.7 | 0.8 | 0.9 (K1) | 1.0 (tie) | 1.1 | 1.25 | 1.4 |
|---|---|---|---|---|---|---|---|
| M_h with dK1, rule re-applied (GeV) | 120.55 | 122.89 | 124.75 | 126.40 | 127.74 | 129.37 | 130.66 |
| M_h with dK1, direction held (Check ST) | 118.96 | 121.97 | 124.75 | 127.40 | 129.73 | 132.67 | 135.04 |
| amplitude a, rule re-applied | 0.974 | 0.970 | 0.967 | 0.964 | 0.962 | 0.960 | 0.958 |
| \|E(m_R)\|, rule re-applied | 0.0218 | 0.0253 | 0.0283 | 0.0307 | 0.0328 | 0.0354 | 0.0375 |
| \|E(m_R)\|, direction held | 0.0200 | 0.0242 | 0.0283 | 0.0322 | 0.0362 | 0.0419 | 0.0476 |
| the rule's b84/b86 | 0.01552 | 0.01504 | 0.01454 | 0.01408 | 0.01366 | 0.01311 | 0.01263 |
| six flags | window fails | hold | hold | hold | hold | window fails | window fails |

- The rule holds at all eight boundaries (rank 4, condition 2.38-2.47, residual below 2e-15).
- The rule enters the final point through one number, b84/b86, which falls by about 3 % per 10 % of pS. The norm of
  its direction is immaterial once the amplitude is re-solved (control STR-C3), and b85 and b93 are negligible.
- In every row the fit closes, the band holds, the Hessian check holds, (iv) is positive and the boundary is
  parity-invariant. tan β stays at 0.561-0.568 (K1: 0.564) and y near K1's (0.5263 at the tie against 0.5265): the
  rule's setting fixes them.
- **The tie (R100):** all seven flags; D5 and its mirror lowest in 103 starts and in 44 more of the referee's, the
  lowest other end 4.50×10⁻³ above. M_h with dK1 126.40 GeV, M_WR 1.249 m_R, a = 0.964, (iv) +0.0384,
  M_3 = 4.19×10¹³ GeV.
- **The tie's margins [referee].** Scale row with B recomputed at 0.5-2 m_R: 125.08, 125.41, 125.74, 126.10, 126.72,
  127.34, 128.51 GeV: outside at 2 m_R by 0.31 GeV (K1 is inside there by 0.37). The engine's other conventions:
  126.15-126.79 GeV, inside GL-JN4's "with room" interval. M_t ± 0.30 GeV and α_s ± 0.0009: 125.45-127.34 GeV, inside
  the window.
- **The window in pS** is 0.77-1.14 (interpolated; the referee's points at 0.77 and 1.14 give 122.26 and 128.22 GeV,
  so the upper end is 1.139), against 0.81-1.03 with the direction held.
- **λ_N at K1's weights:** 121.74 GeV at λ_N = 0.3 (the window fails by 0.46 GeV) and 125.04 GeV at λ_N = 3 (six flags
  hold; no ORDER at either).
- R070, R080, K3 and the lower window end are in the engine's EXT convention for the GW point, the rest in M1.

**The mixing held [referee, post hoc, no ORDER].** K1's direction with the b84 component and its partner times a
factor t; (a, y, s, t) solved so that the fit closes and E_ud(m_R) equals K1's 0.02826.

| pS | b84 factor t | b84/b86 | y | tan β | M_h with dK1 (GeV) | M_WR/m_R | six flags |
|---|---|---|---|---|---|---|---|
| 0.7 | 1.267 | 0.01843 | 0.5441 | 0.639 | 125.70 | 0.958 | all hold |
| 0.9 (K1) | 1 | 0.01454 | 0.5265 | 0.564 | 124.75 | 1.144 | all hold |
| 1.0 | 0.913 | 0.01327 | 0.5209 | 0.539 | 124.67 | 1.248 | all hold |
| 1.4 | 0.704 | 0.01023 | 0.5082 | 0.478 | 125.18 | 1.670 | all hold |

### 9.4 Labels and predictions (out/SCORE_STR.json; re-derived by the referee)

- R100 passes: **TIE-R-HOLDS**.
- The span of M_h over the map is 10.11 GeV with the rule re-applied against 16.08 GeV with the direction held, a
  ratio of 0.63, above the frozen one half: **RULE-KEEPS**. pS is not inert under the rule. Both words are for the
  rule with R6's (y, s) held. By the same thresholds the mixing-held points would score RULE-REDUCES (0.94 GeV at
  pS = 0.7 exceeds the 0.5 GeV of RULE-ABSORBS).
- Predictions, scored as written: Q1 TRUE (the rule holds everywhere), Q4 TRUE (RULE-KEEPS, which I gave 25 %),
  Q5 TRUE, Q6 TRUE (the tie's shift is +1.64 GeV against +2.65), Q7 TRUE (monotone), Q9 TRUE (a in 0.958-0.974).
  Q2 FALSE (I gave RULE-REDUCES 60 %), Q3 FALSE, Q8 FALSE.

### 9.5 Reading [A], as revised after the referee

- **One function, three slicings.** At λ_N = 1, pF = 0.3 the light Higgs mass is a function of the mixing E(m_R)
  across pS = 0.7-1.4: the rule's six points lie within 0.33 GeV of the held-direction curve M_h(|E|), and with the
  mixing held M_h stays within 1 GeV while y runs 0.544-0.508 and tan β 0.64-0.48 [referee]. This is GL NOTE §7.13's
  statement, now tested across boundaries.
- **Where the fit sits.** In the size of the mixing, not in R6's (y, s). The protocol's phrase that (y, s) "carry the
  upstream light-Higgs fit" was my reading and is wrong: GL-HR relaxed the cap on |E| to 0.029, and (y, s) are that
  mixing's coordinates on model G's line at point A's boundary. Held at another boundary they keep tan β and let the
  mixing change by 75 % across the map.
- **So pS is a lever only as far as the mixing moves with it.** It moves M_h on the two slicings that let E(m_R)
  follow the boundary, and by 1 GeV or less where E(m_R) is held; there b84/b86 takes it up (a factor 1.27 to 0.70).
- **The mechanism on the frozen reading.** The rule lowers b84/b86 as pS rises. That lowers the amplitude that closes
  the fit and with it |E|, and M_h follows the one curve. "Held-direction value + 30 GeV × (b84 factor − 1)"
  reproduces the rule's map to 0.05-0.44 GeV [referee].
- **λ_N.** At fixed |E(m_R)| it has a direct effect of one sign on every line run: +2.0 to +2.5 GeV at 0.3 and −1.0
  to −1.1 GeV at 3 [referee]. The rule's target mixing rises with λ_N and more than undoes it (−3.0 GeV at 0.3,
  +0.3 GeV at 3), which is why the sign differs between slicings. On the benchmark's own rule λ_N = 0.3 leaves the
  window, on frozen evidence. λ_N stays a declared setting.
- **The count.** Unchanged at 7.
- **For the derivation question.** The target is one number, the size of the up-down mixing at m_R, about 0.028. If
  the mixing-held map survives a frozen run with ORDER, the Σ norm stops mattering to the Higgs mass over
  pS = 0.7-1.4 and q could be classed inert. That run is open.
  *Pointer, section 10:* run. pS drops out of M_h to about 1 GeV and stays an input (M_WR, the fit); pF and λ_N
  act directly. q is not classed inert.

### 9.6 Limits

- **The reading of "the rule re-applied" decides the lever label.** The frozen one holds R6's (y, s). The mixing-held
  points are the referee's, post hoc, at three pS values, without ORDER.
- K1's Majorana couplings are held and the neutrino side is not re-run; M_3 is +35 % at λ_N = 0.3. One matching; the
  two-loop and RG-improved matchings were not run. The scale row and the M_t and α_s variations exist at the tie only
  [referee].
- ORDER at the tie only (103 + 44 starts). The λ_N points and the mixing-held points have none.
- Check IC's four inert items are assumed to stay inert at the new points.
- The fit's root is the one reached from K1; the referee's solves from other starts land on the same roots.

## 10. Check ST-E: the boundary varied with the mixing E_ud(m_R) held (24 Nov 2026, evening)

**Status: MIXING-REDUCES; pS INERT-AT-FIXED-MIXING; LAMBDA_N INERT-AT-FIXED-MIXING (the frozen labels of PROTOCOL_STE
s.3). The count is unchanged: T_hard 7, q and λ_N stay class C [referee's ruling].** Refereed once
(`working/referee_ste/REFEREE_STE.txt`: labels and numbers ACCEPT; MAJOR REVISION of the reading). Revised here.
`DISPOSITIONS_STE.txt` takes precedence over this section, `working/out/SCORE_STE.json` and the protocol's
"consequences" paragraph. Protocol frozen 2026-11-24T16:18:01Z (prefix sha256 334619ee...bb65; FREEZE_WITNESS_STE.txt).
One deviation, of timing only (DEVIATIONS_STE D1: the computer slept during the run).

"Inert" in this section means: the seven frozen flags hold, with one coupling held, on a passing interval of pS that
contains 0.7-1.4. It is not Audit AA's class R.

**Why.** The author, 24 Nov: "Yes, run it". Check ST-R's referee had found, post hoc and without ORDER, that with the
mixing held the Higgs mass moves by 1 GeV over pS = 0.7-1.4. This is the frozen run of that map, with ORDER.

### 10.0 In short

- **With the mixing held, every pS from 0.7 to 1.4 passes the seven frozen flags.** D5 or its mirror is the lowest
  end of the vacuum search at all six points (103 starts at pS = 0.7, 1.0, 1.4; 26 at 0.8, 1.1, 1.25). Of the points
  the referee tested, only pS = 1.4 has K1's margins on the scale row.
- **M_h with dK1 stays within 1.03 GeV in the record's frozen convention**, against 16.1 GeV with the direction held
  and 10.1 GeV with the rule re-applied. pS = 0.7 sits 0.94 GeV above K1, more than the frozen 0.5: MIXING-REDUCES.
  Across the engine's conventions the spread is 1.6 GeV; at a matching scale tied to M_WR it is 0.3-0.7 GeV
  [referee].
- **What is held is one coupling.** E_ud = −(√3/8) c86(m_R). On the pS map that is the boundary amplitude to 0.4 %.
  b84/b86 then follows pS, by a factor 1.27 at pS = 0.7 down to 0.70 at 1.4, to close the third-family fit
  [referee].
- **λ_N at K1's weights passes at 0.3 and 3**, with ORDER: 127.21 and 123.67 GeV. Its effect is direct, 3.5 GeV over
  the decade. Neither end has K1's margins, and on the benchmark's own rule λ_N = 0.3 fails (section 9).
- **pF is not inert at fixed mixing.** 126.81 GeV at pF = 0.2 and 121.70 GeV at pF = 0.45, which fails the window.
- **pS remains an input.** It sets M_WR/m_R (0.96 to 1.67; the band ends at 1.7, near pS = 1.43), M_3 and tan β.
- **The count stays 7.** What changes is the lever list: q and b84/b86 act on M_h as one combination, c86(m_R), to
  about 1 GeV. Nothing here predicts M_h: the held value is K1's fitted mixing.

### 10.1 What was run

- At each boundary (λ_N, pF, pS) four numbers are solved from four equations: the amplitude a, the Yukawa pair (y, s)
  and a factor t on K1's b84 component (its partner b125 follows). The equations are the engine's three fit conditions
  and E_ud(m_R) = 0.028260483614, K1's stored entry (row Φ_u, column Σ_d).
- Part E: pS = 0.7, 0.8, 1.0, 1.1, 1.25, 1.4 at λ_N = 1, pF = 0.3. Part K: λ_N = 0.3 and 3 at K1's weights. Part F
  (reported): pF = 0.2 and 0.45 at pS = 0.9.
- Flags as in Checks ST and ST-R. ORDER on all 103 starts at pS = 0.7, 1.0, 1.4 and at both λ_N points; on every
  fourth start at pS = 0.8, 1.1, 1.25; none in part F.
- Every variant solved in one continuation step, with residuals below 4×10⁻¹⁵ and E_ud within 2×10⁻¹⁷ of the target.
- **What the held entry is [referee].** In all eleven records E_ud = −(√3/8) c86(m_R) and E_00 = c84(m_R)/4 to ten
  digits (numerical, not derived). c86(m_R) = −0.13053 at every variant. E_00 moves by +14 % to −16 % across the pS
  map; |E| is constant to 1.5×10⁻⁵.
- **The dial is immaterial [referee].** With the factor on b86 instead of b84, pS = 1.4 gives 125.1779 against
  125.1782 GeV. The root in t is unique over 0.5-2 at the three points tested (another formulation, another solver,
  displaced starts: the same roots to 2.5×10⁻¹³).
- Files: working/ste_run.py, ste_score.py; ste_controls_run1_output.txt, ste_run_a ... f_run1_output.txt;
  out/STE_*.json, out/SCORE_STE.json; referee_ste/.

### 10.2 Controls (before the freeze)

| control | result |
|---|---|
| STE-C1 (the four-equation solve returns K1 from a displaced start) | deviations at most 7.8e-12, residuals at most 4.7e-12: PASS |
| STE-C2 (K1 through this check's path reproduces the stored record) | M_h with dK1 within 1e-6 GeV, M_WR/m_R within 1e-9, flags equal: PASS |
| STE-C3 (the solve against the earlier referee's post-hoc points at pS = 0.7, 1.0, 1.4) | (a, y, s, t) to 6e-15: PASS; same solver and equations, so the same root, not an independent method |

### 10.3 Results (out/STE_*.json)

**Part E, λ_N = 1, pF = 0.3.**

| pS | 0.7 | 0.8 | 0.9 (K1) | 1.0 (tie) | 1.1 | 1.25 | 1.4 |
|---|---|---|---|---|---|---|---|
| M_h with dK1, mixing held (GeV) | 125.70 | 125.14 | 124.75 | 124.67 | 124.69 | 124.88 | 125.18 |
| the same, the engine's other GW convention [referee] | 125.40 | | 124.71 | | | | 123.83 |
| M_h without dK1 (the record's superseded formula) | 124.65 | 125.41 | 126.23 | 127.19 | 128.05 | 129.17 | 130.12 |
| M_h with dK1, direction held (Check ST) | 118.96 | 121.97 | 124.75 | 127.40 | 129.73 | 132.67 | 135.04 |
| b84 factor t | 1.267 | 1.114 | 1 | 0.913 | 0.844 | 0.764 | 0.704 |
| b84/b86 | 0.01843 | 0.01620 | 0.01454 | 0.01327 | 0.01227 | 0.01111 | 0.01023 |
| amplitude a | 0.9686 | 0.9676 | 0.9667 | 0.9658 | 0.9650 | 0.9638 | 0.9627 |
| y | 0.5441 | 0.5339 | 0.5265 | 0.5209 | 0.5166 | 0.5118 | 0.5082 |
| tan β | 0.639 | 0.597 | 0.564 | 0.539 | 0.519 | 0.496 | 0.478 |
| M_WR / m_R | 0.958 | 1.049 | 1.144 | 1.248 | 1.352 | 1.510 | 1.670 |
| dK1/K | −0.04 | +0.01 | +0.06 | +0.10 | +0.15 | +0.22 | +0.28 |
| (iv) | +0.026 | +0.030 | +0.033 | +0.036 | +0.039 | +0.042 | +0.045 |
| M_3 (10¹³ GeV) | 3.23 | 3.53 | 3.85 | 4.19 | 4.52 | 5.03 | 5.54 |
| lowest Hessian level | 0.0282 | 0.0333 | 0.0368 | 0.0368 | 0.0367 | 0.0363 | 0.0358 |
| six flags | hold | hold | hold | hold | hold | hold | hold |
| ORDER: starts; next end above D5 | 103; 2.4×10⁻³ at m_R | 26; 3.7×10⁻³ at m_R | (K1) | 103; 4.5×10⁻³ | 26; 4.3×10⁻³ | 26; 4.2×10⁻³ | 103; 4.1×10⁻³ |
| GW convention | EXT | EXT | M1 | M1 | M1 | M1 | M1 |

- M_h with dK1 has a shallow minimum near pS = 1.0-1.1 (124.67 GeV). Largest distance from K1: 0.94 GeV, at pS = 0.7.
  Span over the seven points: 1.03 GeV, 6 % of the held-direction span.
- The tie (pS = 1) reproduces the earlier referee's 124.667 GeV and now has ORDER: D5 or its mirror in 51 of 103
  starts, every other end at least 4.5×10⁻³ above.
- No start needed the tightening step. The referee's own starts find no end below D5 at pS = 0.7 (21) and 1.4 (36).

**Part K, λ_N at K1's weights (pF/λ_N = 0.3, pS/λ_N = 0.9).**

| λ_N | b84 factor t | a | y | tan β | M_h with dK1 (GeV) | without dK1 | M_WR/m_R | six flags | ORDER (103 starts) |
|---|---|---|---|---|---|---|---|---|---|
| 0.3 | 1.019 | 0.930 | 0.5464 | 0.648 | 127.21 | 131.06 | 1.564 | hold | D5 lowest; next end 4.6×10⁻³ above |
| 1 (K1) | 1 | 0.967 | 0.5265 | 0.564 | 124.75 | 126.23 | 1.144 | hold | (K1) |
| 3 | 1.005 | 1.006 | 0.5222 | 0.545 | 123.67 | 123.96 | 1.049 | hold | D5 lowest; next end 3.0×10⁻³ above at m_R (EXT) |

- The b84 factor barely moves (1.019 and 1.005); it shifts M_h by +0.62 and +0.15 GeV against the held-direction
  points of Check ST's referee (126.59, 123.52 GeV). The rest is direct: +2.45 GeV at 0.3, −1.09 GeV at 3 in all.
- Room inside the window at the frozen convention: 1.0 GeV at λ_N = 0.3, 1.5 GeV at λ_N = 3.

**Part F, pF at pS = 0.9 (reported, no ORDER).**

| pF | b84 factor t | y | tan β | M_h with dK1 (GeV) | M_WR/m_R | six flags |
|---|---|---|---|---|---|---|
| 0.2 | 0.857 | 0.5103 | 0.489 | 126.81 | 1.138 | hold |
| 0.3 (K1) | 1 | 0.5265 | 0.564 | 124.75 | 1.144 | hold |
| 0.45 | 1.216 | 0.5545 | 0.680 | 121.70 | 1.154 | window fails by 0.50 GeV |

- At fixed mixing pF moves M_h by −5 to −7.5 GeV per unit of ln pF (0.05-0.075 GeV per 1 %), and M_WR/m_R hardly at
  all. The passing interval in pF ends near 0.42 (linear in ln pF between 0.3 and 0.45).

**Margins [referee].** The engine's four conventions (V0 frozen; V1 the other GW convention; V2 exact spectra; V3
both), and the scale row with B recomputed at μ′ = 0.5, 0.7, 0.85, 1, 1.25, 1.5, 2 m_R. Window 122.2-128.2 GeV.

| point | V0 | V1 | V2 | V3 | scale row (GeV) | standing |
|---|---|---|---|---|---|---|
| K1 (stored) | 124.75 | 124.71 | 124.71 | 124.66 | 122.97, 123.64, 124.16, 124.69, 125.55, 126.37, 127.83 | inside |
| pS = 0.7 | 125.70 | 125.40 | 125.77 | 125.47 | 123.32, 124.31, 125.02, 125.70, 126.74, 127.67, **129.23** | outside at 2 m_R by 1.03 |
| pS = 1.4 | 125.18 | 123.83 | 125.16 | 123.82 | 123.56, 123.57, 123.71, 123.92, 124.34, 124.82, 125.86 | inside |
| λ_N = 0.3 | 127.21 | 126.53 | 127.19 | 126.52 | 125.67, 126.01, 126.29, 126.56, 127.02, 127.46, **128.27** | outside at 2 m_R by 0.07 |
| λ_N = 3 | 123.67 | 123.44 | 124.69 | 124.48 | **121.53**, 122.36, 123.01, 123.67, 124.73, 125.72, 127.48 | outside at 0.5 m_R by 0.67 |

- λ_N = 0.3 also: M_t + 0.30 GeV gives 127.96 GeV and α_s − 0.0009 gives 128.16 GeV, inside by 0.04 GeV.
- At pS = 1.4 the two GW conventions differ by 1.34 GeV (K1: 0.05; pS = 0.7: 0.30; λ_N = 0.3: 0.68).

**The matching scale and dK1 [referee].**

- dK1 is a logarithm of M_WR over the matching scale: dK1/K = 0.587 ln(k/1.033) with k = M_WR/m_R, over all eleven
  records (largest residual 0.013).
- The rise of the mass without dK1 (5.5 GeV across the map) is the scale dependence of that formula, which the record
  already withdrew (GL NOTE §7.2, §7.3). K1's own scale row, read at the same M_WR/μ as each map point, moves by
  7.2 GeV. It is not a second dependence on pS.
- At a matching scale tied to M_WR (μ = M_WR/1.1445, K1's ratio), pS = 0.7, 0.9 and 1.4 give 125.49, 124.75 and
  124.82 GeV with B held (span 0.73) and 124.96, 124.69 and 124.75 GeV with B at that scale (span 0.27).
- dK1/K at pS = 1.25-1.4 (+0.22 to +0.28) and at λ_N = 0.3 (+0.26) is beyond every benchmark record (0.040-0.057)
  and GL-HR's L1 boundaries (at most 0.075). That is where the conventions spread by 1.3-1.6 GeV.

**ORDER at the EXT points.**

- pS = 0.7, 0.8 and λ_N = 3 are EXT points: the search is on the potential at m_R, where the D5 quartic has not yet
  crossed zero. D5's value there is positive (2.8, 1.2 and 1.4 × 10⁻³) and of the size of the gap to the next end;
  at pS = 0.7 it exceeds the gap. The flag holds by the letter of GL-JN4's protocol.
- These are the first EXT points with ORDER since GL-JN's C2. GL-JN4, Check IC, Check ST and Check ST-R ran ORDER at
  M1 points only.
- [referee] At pS = 0.7, at the scale 0.841 m_R where the D5 quartic crosses zero, D5 and its mirror are lowest in 20
  starts and the next end is 4.9×10⁻³ above, the size of K1's gap. Not run at pS = 0.8 or λ_N = 3.

### 10.4 Labels and predictions (out/SCORE_STE.json; re-derived by the referee)

- Largest |M_h − 124.754| over the map 0.944 GeV, above the frozen 0.5; span 1.031 GeV against a reference of 16.081:
  **MIXING-REDUCES**. The word holds on every convention the referee ran, and MIXING-ABSORBS fails on all of them.
- E070, E080, E100, E110, E125, E140 all pass: **pS INERT-AT-FIXED-MIXING**.
- KE03 and KE3 pass: **LAMBDA_N INERT-AT-FIXED-MIXING**.
- Predictions, scored as written: Q1 TRUE (MIXING-REDUCES), Q2 FALSE (MIXING-ABSORBS, which I gave 10 %), Q3 TRUE (the
  interior points lie in 124.4-125.9), Q4 TRUE (60 %), Q5 TRUE (127.21 and 123.67 inside the two brackets), Q6 TRUE
  (50 %), Q7 FALSE (both part-F points miss the 1.5 GeV clause: pF = 0.2 by +2.06 GeV with the flags holding,
  pF = 0.45 by −3.06 GeV with the window failing).
- Q1 and Q2 were not blind in substance: the three known points already excluded MIXING-ABSORBS and left
  MIXING-REDUCES needing only the interior points within 8 GeV. Q5's brackets sat on the earlier referee's estimate.
  The blind content is Q3, Q4, Q6 and Q7 [referee].

### 10.5 Reading [A], as revised after the referee

- **What was shown.** Over pS = 0.7-1.4 at λ_N = 1, pF = 0.3, with the third-family fit closed, M_h is a function of
  one coupling, c86(m_R), to about 1 GeV in the frozen convention and 1.6 GeV across conventions. Check ST-R's
  post-hoc statement now stands on frozen evidence with ORDER at all six points.
- **The flatness is structural, not an accident of dK1 [referee].** dK1 is the logarithm that removes the uncorrected
  formula's scale dependence, and pS moves M_WR against a matching scale fixed at m_R. With the scale tied to M_WR the
  map is flatter still.
- **On this slicing the two PQ numbers exchange roles.** Audit AA has the amplitude closing the third-family fit and
  b84/b86 as the Higgs lever. With c86(m_R) held the amplitude carries the Higgs mass (it is held to 0.4 %), and
  b84/b86 closes the fit at each boundary, through E_00 and tan β. Per boundary one PQ number is fixed by the fit and
  one by M_h either way [referee].
- **pS is not a separate Higgs lever, and it is still an input.** Closing the fit needs b84/b86 as a function of pS.
  pS sets M_WR/m_R (+74 % across the map), M_3 (+72 %), tan β (0.64 to 0.48) and (iv), and flag N1 ends its range
  near pS = 1.43 [referee, linear estimate]. With K1's Majorana couplings held, no variant is a joint point of
  GL-JN4's kind.
- **λ_N.** The label is for this slicing. Its effect at fixed mixing is direct, 3.5 GeV per decade (3.7-3.9 GeV at a
  scale tied to M_WR [referee]), which is 59 % of the window's width; both ends pass because K1 sits mid-window.
  Neither end has K1's margins. On the benchmark's own rule λ_N = 0.3 fails the window by 0.46 GeV (Check ST-R,
  frozen). λ_N stays a declared setting.
- **pF keeps a direct effect at fixed mixing** and leaves the window near 0.42.
- **For the derivation question.** The light Higgs is set by the size of the up-down mixing at m_R, which is one
  quartic coupling there (c86), together with pF and, weakly, λ_N. The portals and the choice of fit were not
  varied. My draft's sentence that the Σ norm "need not be derived to get the Higgs mass" is withdrawn
  (DISPOSITIONS_STE F5): pS drops out of M_h at a given amplitude, and it does not drop out of the benchmark.

### 10.6 The count [referee's ruling, accepted]

- **T_hard stays 7. q stays class C; λ_N (I1) stays class C.**
- q: Audit AA's rule takes the more conservative class where two fit. Check IC's class R holds every listed item
  and re-solves only (a, y, s); here b84/b86 moves by −30 % to +27 %, which PROTOCOL_ST froze as COMPENSATED, "no
  change". Reading 1 of the protocol is a swap of Audit AA's assignment, not a result inside it.
- λ_N: it passes with ORDER on this slicing only, fails on the benchmark's own rule at 0.3, and is a direct lever.
- **The lever list changes, by one.** Proposed rider to Audit AA's line (not applied): "pF (directly, and through the
  mixing); the portals; D4; one combination of q and b84/b86, namely c86(m_R), to about 1 GeV over pS = 0.7-1.4; I1
  weakly (3.5 GeV per decade, direct)."
- If the count itself is to follow, the route is a re-audit of Audit AA's list with the PQ item restated at m_R and
  a rule for which low-energy conditions may be held. That is the author's decision.
  *Pointer:* done on 24-25 Nov (`../added_items_reaudit_aar_2026-11-24/NOTE.md`). The count stays 7. Its referee
  corrects the reason given above for q: Check IC's opposite-sign variant does not hold b84/b86.

### 10.7 Limits

- One coupling, c86(m_R), is held. Holding another quantity changes the answer: tan β held (Check ST-R's frozen
  reading) gives 10.1 GeV.
- The record's one-loop matching with dK1. Scale rows exist at four new points and M_t, α_s variations at λ_N = 0.3
  only (two of four) [referee]. No direct one-loop, two-loop or RG-improved matching at any new point. At
  pS = 1.25-1.4 dK1 is larger than at any benchmark record.
- K1's Majorana couplings are held; the neutrino side is not re-run, and M_3 changes by −16 % to +44 %.
- ORDER is a multistart search: 103 starts at five points, 26 at three, none in part F; the referee's 41 and 36 more
  at pS = 0.7 and 1.4. The crossing-scale search exists at pS = 0.7 only.
- pS outside 0.7-1.4 was not run. Below 0.7 the points are EXT with D5's value at m_R growing.
- Check IC's four inert items are assumed to stay inert at the new points.
- The root is the one reached from K1; branches not connected to it were not searched.
- Open: Check IC's own procedure for λ_N (direction held, ORDER) at both ends; the referee does not expect it to
  move I1 to class R.
  *Pointer, section 11:* run (Check ST-L). The flags hold over the band; I1 stays class C.

## 11. Check ST-L: Check IC's own procedure for λ_N, with ORDER and K1's limits (24-25 Nov 2026)

**Status: I1 INERT-BY-FLAGS; not INERT-WITH-STANDING (the frozen labels of PROTOCOL_STL s.3).** Refereed once, together
with Audit AA-R (`../added_items_reaudit_aar_2026-11-24/working/referee_aar/REFEREE_AAR.txt`: labels and numbers
ACCEPT). The dispositions are in `../added_items_reaudit_aar_2026-11-24/DISPOSITIONS_AAR.txt` and take precedence
over this section; `DISPOSITIONS_STL.txt` here points to them. Protocol frozen 2026-11-24T21:17:21Z (prefix sha256
617259cd...d43882; FREEZE_WITNESS_STL.txt). Deviations: timing only (DEVIATIONS_STL). Asked by the author on 24 Nov
("let's do the 2 open items"); this is the first of section 10's two open items. The second, the re-audit of the
hard-item list, is `../added_items_reaudit_aar_2026-11-24/NOTE.md`.

### 11.0 In short

- **λ_N passes Check IC's own procedure over its whole band.** At λ_N = 0.3, 0.55, 1.7 and 3, with K1's weights and
  PQ direction held and only (a, y, s) re-solved, the six flags hold and D5 or its mirror is the lowest end found.
- **It does not keep K1's margins over the band.** At λ_N = 3 the scale row falls to 121.34 GeV at 0.5 m_R, 0.86 GeV
  below the window. At 1.7 it holds by 0.0095 GeV, which is not resolved.
- **λ_N stays class C, and the count stays 7.** The referee ruled that the flags alone do not make an item inert:
  λ_N moves M_h by 3.1 GeV over its band and passes only because K1 sits mid-window.
- The earlier referees' post-hoc numbers at the two ends are confirmed on frozen evidence.

### 11.1 What was run

- K1's boundary with λ_N changed and its weights held (pF = 0.3 λ_N, pS = 0.9 λ_N), K1's PQ direction, f_in and
  portals unchanged. The fit's (a, y, s) re-solved at each value; each closed in one continuation step.
- The record and the six flags at four values; ORDER on all 103 starts at the two ends and on 26 at the two
  interior values.
- K1's own limits at each value: the engine's margin rows (V0-V3; V4-V7 for M_t ± 0.30 GeV and α_s ± 0.0009; the
  scale row with B recomputed at 0.5-2 m_R).
- Four controls before the freeze, all passed: K1's record (4.9×10⁻⁸ GeV), ORDER on eight starts (1.8×10⁻¹⁴), K1's
  margin record (5.1×10⁻⁸ GeV) and the two end solutions against the Check ST referee's (2.6×10⁻¹³).

### 11.2 Results (out/STL_*.json)

| λ_N | a | tan β | M_WR/m_R | M_h with dK1 | without dK1 | E_ud(m_R) | (iv) | conv. | ORDER | gap to next end |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.3 | 0.8999 | 0.640 | 1.564 | 126.594 | 130.57 | 0.02736 | +0.0302 | M1 | D5 (103) | 4.62e-3 |
| 0.55 | 0.9430 | 0.592 | 1.281 | 125.620 | 128.23 | 0.02814 | +0.0325 | M1 | D5 (26) | 4.63e-3 |
| 1 (K1) | 0.9667 | 0.564 | 1.144 | 124.754 | 126.23 | 0.02826 | +0.0334 | M1 | D5 | 4.6e-3 |
| 1.7 | 0.9831 | 0.551 | 1.083 | 124.177 | 124.95 | 0.02820 | +0.0333 | EXT | D5 (26) | 3.84e-3 at m_R |
| 3 | 0.9992 | 0.543 | 1.049 | 123.517 | 123.81 | 0.02806 | +0.0329 | EXT | D5 (103) | 3.04e-3 at m_R |

All six flags hold at all four values.

**Margins (GeV; window 122.2-128.2)**

| λ_N | V0-V3 | V4-V7 (M_t, α_s) | scale row, 0.5-2 m_R | N3R | K1's standing |
|---|---|---|---|---|---|
| 0.3 | 125.86-126.59 | 125.64-127.55 | 124.90-127.76 | true | yes |
| 0.55 | 125.29-125.83 | 124.66-126.58 | 123.87-127.81 | true | yes |
| 1 (K1) | 124.66-124.75 | 123.79-125.72 | 122.97-127.83 | true | yes |
| 1.7 | 124.01-124.18 | 123.20-125.15 | 122.209-127.71 | true | by 0.0095 (not resolved) |
| 3 | 123.29-124.57 | 122.53-124.50 | 121.34-127.38 | true | no, by 0.86 |

- λ_N moves M_h by −3.08 GeV per decade with the direction held. The mixing barely moves (−3.2 % at 0.3, −0.7 % at
  3), so the effect is direct.
- At λ_N = 1.7 and 3 the points are in the EXT convention: ORDER is run at m_R, where D5's value is +7.2×10⁻⁴ and
  +1.39×10⁻³. [referee] At the scale where the D5 quartic crosses zero (0.9575 and 0.9205 m_R) D5 and its mirror are
  lowest on 25 and 59 of the referee's own starts, with the next end 4.47×10⁻³ and 4.24×10⁻³ above: K1's size.
- [referee] The row at λ_N = 3 is 6.04 GeV wide, wider than the window, so no central value could give it K1's
  standing there. The width follows M_WR/m_R (4.86 GeV at K1, 2.86 at λ_N = 0.3).
- [referee] The 0.5 m_R entry moves by 0.018 GeV per 1 % of the lower scale. The 0.0095 GeV at λ_N = 1.7 is a 0.54 %
  change of that scale.
- [referee] At λ_N = 3 the exact-spectra entries (V2, V3) sit 1.0 GeV above V0 and carry no weight; no label turns
  on them.
- At λ_N = 0.3 dK1/K is 0.246, beyond every benchmark record (0.040-0.057), and the two GW conventions differ by
  0.72 GeV [referee].
- With f_in held, M_3 is +35 %, +11 %, −5 %, −8 % of K1's at the four values. No variant is a joint point of
  GL-JN4's kind.

### 11.3 Labels and predictions (out/SCORE_STL.json; re-derived by the referee)

- **I1 INERT-BY-FLAGS:** all four variants pass. **Not INERT-WITH-STANDING:** λ_N = 3 lacks K1's standing.
- Q1 TRUE (six flags at all four). Q2 TRUE (ORDER at both ends). Q3 TRUE (125.62, 124.18). Q4 TRUE (λ_N = 3 leaves
  the row at 0.5 m_R: 121.34 against the estimate 121.4). Q5 TRUE (λ_N = 0.3 has the standing). Q6 FALSE, as
  expected at 20 %. Q7 TRUE (λ_N = 1.7 is EXT too).
- Q3, Q4 and Q5 were bracketed from known numbers. The blind content was ORDER, Q6 and the margin at 1.7.

### 11.4 Reading [A], after the referee

- The post-hoc values of the Check ST referee at the two ends (126.59 and 123.52 GeV) are now frozen, with ORDER.
- By Check IC's letter (the seven flags) λ_N would be inert and would leave the count. The referee of Audit AA-R
  ruled against the letter: an item is inert only if its variants also keep K1's standing, with a size test of
  0.5 GeV where the standing is decided by less than 0.3 GeV. λ_N fails that at 3. **I1 stays class C.**
- For the derivation question: λ_N needs to be right within a factor of about 3 for the flags and to lie between
  about 0.3 and 1.7 for K1's margins. It is the loosest of the hard items.
- Section 10.6's reason for q, "Check IC's class R holds every listed item", is corrected by the same referee: it
  does not hold for Check IC's opposite-sign variant, whose b84/b86 is 50 % lower. The count of 10.6 stands on its
  other reasons.

### 11.5 Limits

- K1's weights, direction, f_in and portals are held; no neutrino side. One-loop matching with dK1 at m_R plus the
  margin rows; no two-loop, RG-improved or direct matching.
- Four values; ORDER on 26 starts at the two interior ones. The referee re-solved the two ends only.
- With the mixing held (Check ST-E's KE03, KE3) the standing is lost at both ends; the interior there was not
  sampled.
- The root is the one reached from K1.
