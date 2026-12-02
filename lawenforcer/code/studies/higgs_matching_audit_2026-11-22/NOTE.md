# Audit HA: is the record's light-Higgs matching right? (22 November 2026)

*Author, 22 Nov: "I'm wondering whether maybe the record is wrong in places?", then "yes audit first".*

*Refereed once (`working/referee_ha/REFEREE_HA.txt`: MAJOR REVISION). `DISPOSITIONS_HA.txt` takes precedence over
this note. Post-referee rerun: deviation D1 (`DEVIATIONS_HA.txt`, `working/ha_heavy.py`). Not re-read by the referee
after the dispositions.*

- **Files.**
  - `PROTOCOL_HA.txt`: frozen 09:15:37Z, prefix sha256 d7b6c912…a3a8; witness `working/FREEZE_WITNESS_HA.txt`.
  - `working/ha_run.py`: HA1-HA3, with the expected outcome in its header.
  - `working/ha_heavy.py`: the post-referee, heavy-modes-only rerun.
  - `working/out/`: outputs.
  - `working/HA4_SURVEY.txt`: the record survey.
- **Tags.** [R] record, [A] short argument, [I] inference.

## 0. Short answer

- **Yes, the record is wrong in one place that matters: its B1 light-Higgs verdict is not established at one loop.**
  - This covers the shape-blind start's "no electroweak vacuum" for the light Higgs (GL-H, GL-HS, Test HSM; GL note
    l.701: "The EMPTY verdicts … do not change").
  - At the record's matching scale μ_m its formula is close to a direct one-loop computation, within −0.025 to +0.042
    in λ(m_R). There no point enters the Higgs window and none gains a vacuum.
  - But the one-loop answer is not stable under the matching scale. From μ_m to 4μ_m, with heavy modes only as in the
    record's own convention, the light quartic moves by 0.12–0.15 in λ: six to eight times the window's width.
  - The record's formula moves by 0.06–0.12, the other way.
- **Where it comes from: the scalon's stiffness B.**
  - B carries 70–110 % of the shift. It grows 1.7–2.0 times over the range, almost entirely from loops of the heavy
    scalars, whose couplings run fast here: the matching sits only 24–38 times below the scalar sector's
    strong-coupling pole.
  - The vacuum itself moves by about a factor of two.
  - The referee confirmed that the record's running is exactly consistent with its one-loop potential (to 6e-14). This
    is a genuine higher-order effect, not a bug.
- **What it does and does not mean.**
  - At 4μ_m the four points that keep their light state give Higgs masses of 104–130 GeV. None is inside the window:
    they straddle it.
  - One point (HSM t0, tan β 0.8) crosses the whole window as the scale goes from 2μ_m (111.7 GeV) to 4μ_m
    (129.9 GeV).
  - So the record's "factor 2–4" failure is not established either. The window needs the stiffness 2.1–3.6 times its
    one-loop value at μ_m; the one-loop scale variation alone moves it 1.7–2.0 times.
  - This does not show that B1 works. It shows that one loop cannot decide. Deciding needs a controlled calculation of
    B: RG improvement, two loops, or a large-N resummation of the heavy-scalar loops.
- **What held up.**
  - **The composition floor (HA3).** K sits at (w_min − |E|)/2 at all 46 solutions (to 7e-4), so no choice of Higgs
    composition at fixed blocks can lower it. Only E can.
  - **The tree exchange (HA2).** It is unchanged: the would-be partner coupling vanishes by SU(2)_L symmetry, so this
    test could not fail.
- **Two new record-level flags, not computed.**
  - In 13 of 46 solutions a second doublet sits at 7e9–1.3e11 GeV, far below m_R. The low-energy theory there is a
    multi-doublet model, not the SM the record runs.
  - At these settings the right-handed neutrinos are light (about 7e8 GeV), with a Dirac Yukawa equal to y_t that the
    record's SM running leaves out. The referee estimates 0.006–0.016 in the vacuum threshold, the size of the window.
- **Frozen labels, scored as written.**
  - HA1 MATCHING-OVERTURNS, scale UNSTABLE; HA2 PARTNER-INERT; HA3 FLOOR-HOLDS; overall RECORD-OVERTURNED.
  - The OVERTURNS clause came from Standard Model loops (top, a light neutrino, W, Z) that my potential should have
    left out. On the corrected method it is MATCHING-SHIFTS and RECORD-SHIFTS.
  - The scale instability, the substantive result, is not scored by the frozen labels.

## 1. Numbers (heavy modes only; λ(m_R), and M_h in GeV where a vacuum exists)

| point | record formula, μ_m | direct, μ_m | direct, 2μ_m | direct, 4μ_m |
|---|---|---|---|---|
| 0 HSM t0, tan β 0.2, + | −0.221 | −0.179 | −0.117 (67.2) | −0.063 (103.8) |
| 1 HSM t0, tan β 0.8, − | −0.167 | −0.129 | −0.046 (111.7) | +0.007 (129.9) |
| 3 HSM t0*, tan β 0.8, − | −0.178 | −0.174 | −0.082 (93.3) | −0.023 (120.9) |
| 4 GL-HS B1 w0, tan β 0.02, + | −0.178 | −0.203 | (light state changes) | (light state changes) |
| 5 GL-HS B1 w1, tan β 0.5, + (_sc) | −0.195 | −0.191 | −0.119 (65.3) | −0.060 (105.4) |

- Points 1, 3 and 5 were reproduced in the main session, to ≤ 0.0002. Point 0 and point 4 at μ_m are the referee's.
- Points 2 and 4 change light state along the scale variation (overlap 0.72 and 0.79 by 4μ_m), so their scale values
  are withdrawn. The scale statement rests on points 0, 1, 3 and 5.
- The record's formula reproduces the stored values exactly at all points (point 5 at its own setting).
- The window is [−0.0179, +0.0015] at μ_m; any vacuum needs λ > −0.1219.

## 2. HA4 survey (record bookkeeping; `working/HA4_SURVEY.txt`, pointers checked by the referee)

- Every record Higgs mass tunes the doublet at tree level.
- dK1 (the one-loop scalon–h² correction):
  - missing in GL-O, GL-W, GL-H, GL-HS, GL-HR, GL-HE, GL-SQ, GL-EB (frozen), Test HSM and Check SO;
  - present in GL-T, and as a patch in the GL-JN family, Check PP and FNS.
- Working-Higgs claims:
  - GL-HE: 126.2 → 125.10 GeV with dK1;
  - GL-EB: 125.13 → 110.8 GeV;
  - GL-T: contains dK1, and its window exists only through it;
  - GL-HR: 126.5 GeV, superseded and never corrected.
- Grade conflicts: the GL-HE and GL-SQ report headers say "Not refereed" while the GL note says refereed. GL-HR is
  "refereed once" in its report and "twice" in the note.

## 3. Predictions (scored as written; DISPOSITIONS_HA)

- R1 failed (OVERTURNS; the direct result lay above the record). On the corrected method its label would hold, its sign
  clause still not.
- R2 failed (not stable) / held ((a) varies by more than 0.03).
- R3, R4, R5 (label) and R6 held.
- R7 failed as written. On the corrected method it would hold.

## 4. Limits

- One loop throughout; that is the finding.
- The valley minimises along the radial direction only. The heavy-only split follows the record's convention and is
  not unique.
- The scale variation is one-sided (μ_m to 4μ_m) and holds the composition's d and β.
- No two-loop, RG-improved or large-N computation of B was done.
- The partner doublets and the missing ν_R Yukawa below m_R are flagged, not computed.
- The papers (BIG, SHORT, S-series) are not edited. Where they state the B1 light-Higgs failure, they need the author's
  decision.

## 5. Record lines applied

- Dated riders:
  - `../gl_mechanisms_2026-11-06/NOTE.md`;
  - `../higgs_meeting_point_2026-11-21/NOTE.md`;
  - `../higgs_premise_screen_2026-11-21/NOTE.md`;
  - `../higgs_creative_round_2026-11-22/NOTE.md`;
  - `../premise_inventory_2026-11-16/NOTE.md` (Rider 5).
- Memory.

## Rider, 22 Nov 2026 (computation CB; appended, the lines above are unchanged)

- The limit "No two-loop ... computation of B was done" is now addressed. `../scalon_stiffness_two_loop_2026-11-22/`
  (refereed once, MAJOR REVISION; `DISPOSITIONS_CB.txt` takes precedence) added the full two-loop effective potential
  (Martin's general formulas) at points 0, 1, 3 and 5.
- Label B-UNCONTROLLED.
  - V2 is 4-9 % of V1 at mu_m, 19-25 % at 2 mu_m and 34-41 % at 4 mu_m. At 4 mu_m the D5 vacuum is gone at all four
    points.
  - Between mu_m and 2 mu_m two loops stabilise the vacuum (v x0.98-1.03, against x1.18-1.27 at one loop), but B
    overshoots (scalon mass -8 to -25 %, against +31 to +46 %).
  - On mu_m and 2 mu_m alone the lambda spread exceeds 0.02 at two points.
- Every two-loop lambda computed lies 0.10-0.29 below the window. At mu_m two loops move it away from the window, by
  0.006-0.023.
- This note's RECORD-SHIFTS stands. The B1 light-Higgs verdict stays open: neither EMPTY nor approached by anything
  computed.
