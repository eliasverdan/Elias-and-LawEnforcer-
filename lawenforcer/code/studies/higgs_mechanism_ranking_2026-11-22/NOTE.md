# Ranking RK: the record's working light-Higgs mechanisms, ranked by how cleanly they work (22 Nov 2026)

**Status:** refereed once (`working/referee_rk/REFEREE_RK.txt`: MAJOR REVISION of the reading and the fact sheets, no
recomputation needed). Revised here. `DISPOSITIONS_RK.txt` takes precedence over this note, `SCORES_RK.txt` and
`INVENTORY_RK.txt`.

**Files:** `PROTOCOL_RK.txt` (frozen 17:23:47Z, prefix sha256 5ba2db60...8adb8a; `FREEZE_WITNESS_RK.txt`).

**Why.** The author, 22 Nov: "if a solution ups the count, that might be ok temporarily ... we're looking for
mechanisms that work as cleanly as possible. if we find out what works, we can then work on deriving it". Then:
"Rank what works". This is a desk study of the record: no new physics computation.

## In short

- **Six candidates.** In the gauge-loop line, six candidates put a light Higgs in or at the window (122.2-128.2 GeV),
  or put lambda there by premise.
- **The rule.** The frozen rule ranks control first, then the window, then the number of added items.
- **The order survived refereeing and every counting alternative.** What the referee changed is how to read it.
  1. **M1, the benchmark on its parity-complete boundary (GL-JN4 K1).** The only candidate that works under the
     record's controls.
     - 124.75 GeV with dK1, and every computed variation row inside the window. The 2 m_R row is 0.37 GeV inside.
     - Cost: 11-13 added items and two levers set with M_h in view:
       - b84/b86, which sets the doublet mixing E;
       - the choice of neutrino fit: M_h rises with its third Majorana coupling f3, and the fit nearest f3 = 0.40 was
         chosen to settle the Higgs margin. With a small-f3 fit M1 would sit at about 122.1 GeV, an estimate.
     - Vacuum caveats: after the tuning the doublet point lies 2.3 times deeper than D5. "Long-lived" is a criterion
       on the SM quartic, and no bounce has been computed. D5 and its mirror are degenerate, which means domain walls
       unless one is selected early.
  2. **M5, the declared mixing E above its cap, at the meeting-point start.**
     - It is GL-EB's mechanism (M3), uncorrected: dK1 is not included, and E is declared rather than computed.
     - It ranks second only because it adds nothing (E is already an input) and tier B sorts by cost first.
     - Under either stricter reading of the control clauses it drops to fifth: the protocol's letter gives PARTIAL,
       a stricter reading gives FAIL.
     - At its own start, computation CB found B uncontrolled, and two loops move λ 0.006-0.023 away from the window.
  3. **M3, GL-EB.** M5's corrected form. It reaches only the window's lower edge (122.6-123.1 GeV), with 3 added
     numbers, and its parity partners are missing.
  4. **M4, GL-SQ.** The perfect-square boundary.
     - Its window points include the benchmark's point A, so it is not independent of M1.
     - It is graded IN through A, but A leaves the window once its parity partners are added.
  5. **M2, GL-T.** Structurally the cleanest: premise B3 is swapped for one mass term, and nothing else is added. It
     fails control twice:
     - the window sits at a0 = 0.81-0.97, against the bound 1/2;
     - the window exists only through a one-loop correction 4-6 window widths in size.
     - Under the record's lenient bound (|a0| <= 1) it would read WORKS.
  6. **M6, S1.** lambda ~ 0 by premise, at the cost of 14 conditions. It names the target rather than supplying a
     mechanism, and is closed at one loop. Listed for completeness.
- **Two levers on record [A].**
  - **E, the up-down doublet mixing at m_R.** Every candidate in the top four reaches the window through E of
    0.028-0.046: 0.028 for M1, 0.028 for M4, 0.039 for M3 and 0.037-0.046 for M5.
    - That is 2.8-4.6 times the record's first-order cap. The cap marks the first-order model's regime, not a loss of
      control: computed E of this size is within the record's control.
    - So "what works" is a PQ-breaking up-down mixing of about 0.03-0.04 at the right-handed scale. The benchmark adds
      a per-multiplet boundary.
  - **B, the scalon stiffness.** The record's Higgs condition is K² ≈ 4 B Λ_h, and E acts through K. The other lever
    is B.
    - It needs no added input, but it is not shown to work. At B1's points the window needs B 2.1-3.6 times its
      one-loop value, and computation CB found B uncontrolled beyond fixed order.
    - GL-T (M2) reaches the window through a tree-sized B instead of E, but uncontrolled.
- **The check none has had.** No candidate has been through the direct heavy-only matching re-run at several scales
  (audit HA's method), or the two-loop potential (CB). Those checks found the matching unstable at the B1 points.
  - The benchmark sits in a milder place: K²/B = 0.041 at its point A, against 0.17-0.33 at the B1 points. Its own
    B-scale row moves M_h 3.4-4.3 GeV per e-fold.
  - Whether it survives the direct check is untested.
- **Nothing lowers the input count.** Every candidate accommodates M_h; none predicts it.

## 1. Candidates and exclusions (PROTOCOL_RK s.1; reasons corrected in DISPOSITIONS_RK F5)

| | candidate | where in the record |
|---|---|---|
| M1 | benchmark, parity-complete: GL-HE A's construction (λ_N = 1, L1 boundary, four PQ couplings) with GL-JN4's tied direction, joined to the neutrino fit | GL NOTE s.6.6, s.7.10-7.13 |
| M2 | GL-T: B3 dropped for one shape-neutral mass term (P1) | GL NOTE s.7.1 |
| M3 | GL-EB: four PQ couplings at B1's strong limit, tan β → 1 | GL NOTE s.7.2-7.3 |
| M4 | GL-SQ: three portals tied into a perfect square, b86 free; includes point A | GL NOTE s.6.7 |
| M5 | declared E above its cap at the meeting-point start, tan β → 1. The same mechanism appears in GL-HS's own corner and in GL-EB's declared-E run | higgs_meeting_point NOTE; GL NOTE s.6.3 |
| M6 | S1: the D5-Higgs plane degenerate at the vacuum | higgs_creative_round NOTE |

- **Excluded:**
  - Higgs Parity, closed by the author's K2 decision;
  - GL-HR's 126.5 GeV, superseded by GL-HE A;
  - GL-JN3's sAF fit and the opposite-sign completion, the same family as M1;
  - H11 (λ_SM(m_R) = 0, 127.9 GeV): it names the target, and in this line it is reached only by E a little above 0.04,
    which is M5;
  - GL-W candidate 1's "interior s": an unrefereed inference, on content without Σ;
  - the within-cap B1 baseline (GL-HS, HSM): open in the record, but every two-loop λ lies 0.10-0.29 below the window;
  - the routes that fail the window, and the older lines the record closed.

## 2. Method (frozen, PROTOCOL_RK s.2-4)

- **Counts against GL-HS at B1:**
  - N_num: added real numbers;
  - N_cond: added conditions or premises;
  - N_decl: declared discrete items;
  - F: numbers fitted to M_h, directly or upstream;
  - L: added light states far below m_R.
  - T = N_num + N_cond + N_decl.
- **WINDOW:** IN, EDGE, SPAN, PREMISE or OUT.
- **CONTROL:**
  - FAIL: labelled UNCONTROLLED, or a frozen control criterion fails;
  - PARTIAL: indeterminate; or an input beyond its modelled regime; or a scale row leaving the window; or B1's strong
    limit in the GW reading (audit HA and CB); or a required parity completion missing;
  - OK: none of these.
- **Tiers:**
  - A: OK and IN;
  - B: OK or PARTIAL, and IN, EDGE or SPAN;
  - C: FAIL, and IN, EDGE or SPAN;
  - D: PREMISE;
  - E: OUT.
- **Within a tier:** T, then F, then L, then the verification depth V.
- **Caveat on the freeze (REFEREE_RK F11).** The control criteria were written with the candidates' records in view,
  so the tiers are not a blind test.

## 3. The ranking (SCORES_RK.txt, as revised by DISPOSITIONS_RK)

| rank | candidate | tier | WINDOW | CONTROL | T | F | L |
|---|---|---|---|---|---|---|---|
| 1 | M1 benchmark | A | IN: 124.75 GeV; rows 122.97-127.83 | OK | 11-13 | 2 (b84/b86; the f3 choice) | 0 |
| 2 | M5 E above the cap | B | SPAN: 116-126 GeV, no dK1 | PARTIAL by the letter (E beyond its first-order model; B1 start, where CB computed); FAIL under either stricter reading | 0 | 1 | 0 |
| 3 | M3 GL-EB | B | EDGE: 122.6-123.1 GeV | PARTIAL: B1 strong limit; partners missing | 3 | 2 | 0 |
| 4 | M4 GL-SQ | B | IN via point A (125.10 GeV; row 123.4-128.1) | PARTIAL: (e) at A, whose completion leaves the window | 6-8 | 2 | 0 |
| 5 | M2 GL-T | C | IN: computed 123.01-123.09; T-4's row 122.25-123.23 | FAIL: a0 0.81-0.97; the window only through a large one-loop correction | 0 | 1 | 0 |
| 6 | M6 S1 | D | PREMISE | PARTIAL | 14 | 0 | 1 |

- Under the stricter reading of M5's control, the order is M1, M3, M4, M2, M5, M6.
- No other counting choice moves a rank.

## 4. What would have to be derived (descriptive)

- **M1:**
  - the per-multiplet boundary: two norm ratios, three portals equal to 1 to within 1.5-2.3 %, and λ_N = 1;
  - the PQ-breaking couplings' size and direction, chiefly b84/b86, which set E(m_R) ≈ 0.028;
  - the neutrino fit's f3 ≈ 0.4;
  - the partner sign and real couplings.
- **M5:** E(m_R) ≈ 0.04 at tan β near 1.
- **M3:** E(m_R) ≈ 0.039 from four PQ couplings, two of them tiny but nonzero.
- **M4:** a positive perfect square (it needs a D-term-like field or strong coupling) and b86.
- **M2:** the common mass term and Λ_b ≈ 6-8 m_R, plus a completion that controls the singlet channel.
- **M6:** a reason for a flat D5-Higgs plane.
- **In common [A]:** the size of E, or else a larger, controlled B.

## 5. Predictions (PROTOCOL_RK s.5; final scoring in DISPOSITIONS_RK)

- Q1 HELD: M1 is alone in tier A.
- Q2 HELD by the letter, but fragile.
- Q3 HELD: E is 0.028-0.046 at every tier A-B candidate.
- Q4 FAILED: I expected no tier A-B candidate with T ≤ 3, but M5 has 0 and M3 has 3.
- Q5 HELD: nothing lowers the count.
- Q6 HELD: the referee changed M4's WINDOW grade.

## 6. Limits

- **Record numbers only**, with dispositions taking precedence. No candidate was recomputed. Each grade inherits the
  limits of the tests it cites.
- **Counting choices** are reported as ranges where they matter (DISPOSITIONS_RK F6).
- **Not computed for any candidate:** a bounce, or a0 at M1. GL-W's windows sit at a0 = 0.44-0.51.
- **The record's conflicting headers:** GL-HE's and GL-SQ's report headers say "Not refereed", but referee reports
  exist. They are treated as refereed.

## 7. Record lines applied (after the referee)

- Dated riders:
  - `../gl_mechanisms_2026-11-06/NOTE.md`;
  - `../premise_inventory_2026-11-16/NOTE.md` (Rider 7).
- Memory.
- Nothing else is edited.

## Rider, 22 Nov 2026 (check BV; appended, the lines above are unchanged)

- M1 has now had both checks named under "The check none has had": `../benchmark_check_bv_2026-11-22/` (refereed once,
  MINOR REVISION; `DISPOSITIONS_BV.txt` takes precedence). Frozen label BV-HOLDS, at K1 and K2.
  - At m_R: 124.56 GeV by the direct one-loop matching, 124.92 at two loops (the record: 124.75).
  - Over mu = 0.5-2 m_R: 123.2-125.2 GeV at two loops, while the one-loop matching alone drifts 4.2 GeV. The lowest value
    is 1.0 GeV inside the window (0.6 GeV under another extraction of the two-loop running), the size of the residual
    scale dependence.
  - No two-loop vacuum at 4 m_R, as at B1's points.
- So M1's "works under the record's controls" now also covers the direct matching and two loops at fixed order within
  0.5-2 m_R. The costs, the two levers and the vacuum caveats above are unchanged.

## Rider 2, 23 Nov 2026 (scoping MD; appended, the lines above are unchanged)

- M1's E lever (b84/b86) is not set by anything in its declared setting: `../mixing_dial_md_2026-11-23/` (refereed once;
  `DISPOSITIONS_MD.txt` takes precedence), MD-NONE.
  - On K1's family it is one parameter: y(m_R), tan b and the light Higgs's Phi_d share move together, with a window of
    y +-1.8 %.
  - The other lever, f3, was held at K1's value.
- The derivation target named above ("E of about 0.03-0.04") is sharpened to the ratio of the two PQ-breaking channels,
  Phi~ Phi to Phi~ Sigma, at about 1.5 %. Its size is fixed by the top mass.

## Rider 3, 23 Nov 2026 (check RI; appended, the lines above are unchanged)

- M1 under an RG-improved matching, with the couplings run with the field: `../rg_improved_matching_ri_2026-11-23/`
  (refereed once, MAJOR REVISION of its reading; `DISPOSITIONS_RI.txt` takes precedence). Frozen label RI-HOLDS.
  - Two loops: 124.7-125.8 GeV over k = 1/2-2 (light direction at the vacuum's scale), at least 2.4 GeV from either
    edge.
  - The spread (1.09 GeV) is about fixed order's (1.17 under (a)). The two-loop running is not included.
  - k = 4: 113.1 GeV at two loops, and no one-loop vacuum inside the range.
- The RG improvement does not supply the lever "a larger, controlled B" named above: with the fields run, B_eff is within
  1-3 % of the fixed-scale value. M1's costs, levers and vacuum caveats are unchanged.

## Rider 4, 23 Nov 2026 (check VC; appended, the lines above are unchanged)

- M1's vacuum caveats are now computed: `../vacuum_caveats_vc_2026-11-23/` (refereed once, MAJOR REVISION of its
  reading; `DISPOSITIONS_VC.txt` takes precedence). Frozen labels: VC-T-SAFE and VC-H-VIOLATED.
  - The tuned doublet point is real and deeper than recorded: 3.8 times D5 at m_R, not 2.3. But tunnelling into it is
    negligible (bounce action >= 1473, against 511 needed).
  - The degenerate D5/mirror pair gives no walls after inflation, provided the field is at D5 when inflation ends.
  - New condition: with the record's xi = 1/6, M1's light Higgs is tachyonic during inflation (m^2 = -0.44 H^2).
    - It is safe only for H_inf below about 1e9 GeV (ESTIMATE). With the declared inflatons, K1's recorded history
      gives H_inf >= 6.7e9 GeV.
    - So that history needs a small-field inflaton outside the declared class, or other curvature couplings.
  - Flag: tuning along the one-loop light direction shifts M1's one-loop M_h by about +0.05 to +1.4 GeV over
    0.5-2 m_R (ESTIMATE). It has not been re-run.
- M1's vacuum caveats change accordingly:
  - before: no bounce, and a degenerate pair;
  - now: tunnelling safe, and no walls after inflation, but inflation needs a low scale or a non-declared inflaton.
- Its costs and levers are otherwise unchanged.

## Rider 5, 23 Nov 2026 (check LD; appended, the lines above are unchanged)

- M1's matching along the one-loop light direction: `../light_direction_ld_2026-11-23/` (refereed once;
  `DISPOSITIONS_LD.txt` takes precedence). Frozen labels: LD-HOLDS and LD-RI-HOLDS.
  - M1's M_h at m_R becomes 124.82 GeV at one loop and 125.17 GeV at two loops.
  - Under the record's two-loop running (treatment (b)) it is 124.8-125.2 GeV over 0.5-2 m_R, at least 2.6 GeV inside
    the window.
- So M1's "works under the record's controls" now also holds along the correct one-loop light direction, with a
  flatter scale dependence under (b). Its costs and levers are unchanged.

## Rider 6, 24 Nov 2026 (check IH; appended, the lines above are unchanged)

- M1's inflation caveat (Rider 4) computed: `../inflation_higgs_ih_2026-11-24/` (refereed once; `DISPOSITIONS_IH.txt`
  takes precedence). Frozen label: IH-MARGINAL.
  - With the record's xi = 1/6, M1's light Higgs survives inflation only for H <= 3.15e9 GeV at central inputs, against
    the 6.75e9 GeV that K1's recorded history needs (a factor 2.1).
  - It holds with the measured M_h for M_t <= 172.36 GeV (0.7 sigma low). With M1's own matched quartic it needs a
    matched M_h >= 125.57 GeV, which the record's RG-improved matching gives and treatment (b) does not.
- So Rider 4's caveat ("inflation needs a low scale or a non-declared inflaton") stands at central inputs. It is milder
  than estimated: m_phi / H >= 4.3, or curvature couplings about 20 % from 1/6, or a 0.7 sigma lighter top with the
  measured M_h. Its levers are unchanged; nothing lowers the count.

## Rider 7, 24 Nov 2026 (check IH-R; appended, the lines above are unchanged)

- M1's inflation caveat at the record's RG-improved matching: `../inflation_ri_ihr_2026-11-24/` (refereed once;
  `DISPOSITIONS_IHR.txt` takes precedence). Frozen label: IHR-MARGINAL. M1's history survives at k = 1 and 2 and fails at
  k = 1/2.
- Each verdict turns on M1's matched M_h against about 125.6 GeV, by margins below the matching's own uncertainty. With
  the measured M_h it fails at every k.
- So Rider 6's caveat is undecided rather than failed: the fixed-order matching fails, and the RG-improved one straddles
  the requirement. Its levers are unchanged; nothing lowers the count.

## Rider 8, 25 Nov 2026 (audits AA and AA-R, checks IC and ST to ST-L; appended, the lines above are unchanged)

- M1's 11-13 added items were audited: `../added_items_audit_aa_2026-11-23/`, `../inertness_checks_ic_2026-11-23/`,
  `../sigma_tie_st_2026-11-24/` and `../added_items_reaudit_aar_2026-11-24/` (each refereed once; `../added_items_reaudit_aar_2026-11-24/`'s `DISPOSITIONS_`../added_items_reaudit_aar_2026-11-24/`.txt` holds the final table).
- **7 of them are hard:** λ_N, pF, q, the portals, the mixing E_ud(m_R), real couplings, the choice of fit. The rest
  are fit-closed, negligible by size, or inert (the partner sign, at fixed mixing). The rule's setting is the mixing's
  value, not an item of its own.
- M1's fitted lever "b84/b86" is the size of the mixing at m_R: at a fixed boundary M_h is a function of E_ud(m_R)
  alone [referee]. F stays 2 (the mixing; the f3 choice). With the mixing held the Σ norm is no longer a separate
  Higgs lever (1.03 GeV over pS = 0.7-1.4); pF, the portals and λ_N remain direct ones.
- The audit used this ranking's frozen definition of WINDOW IN (PROTOCOL_RK s.3.1: M_h and every computed row inside)
  as the test of "inert". By it λ_N = 3 and pS at or below 0.8 would drop M1 out of tier A, though they pass the flags.
- The ranking and M1's grades are unchanged. Nothing lowers the count.
