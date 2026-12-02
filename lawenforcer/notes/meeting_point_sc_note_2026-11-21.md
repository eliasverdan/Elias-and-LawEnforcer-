# Test MP-SC: Test MP made self-consistent in the thresholds (21 November 2026)

*Author, 21 Nov: "Test MP follow-up" (offered as: referee Test MP, plus the self-consistent solve).*

- *Files: `PROTOCOL_MPSC.txt` (frozen 00:27:28Z; witness `working/FREEZE_WITNESS_MPSC.txt`); `working/mpsc_run.py`
  (expected outcome in its header before the first run), the controls output, `mpsc_points_w*.jsonl` (24 points),
  `mpsc_alphas_w*.jsonl` (3 cases) and their logs; `working/mpsc_analyze.py` (written before any record existed), its
  output and `mpsc_verdicts.json`.*
- *Refereed 21 Nov: `working/referee_mpsc/REFEREE_MPSC.txt` (MINOR REVISION). `DISPOSITIONS_MPSC.txt` takes precedence.
  This NOTE was written after the referee's read and follows the dispositions; it has not been re-read.*
- *Test MP itself was refereed the same day: `../meeting_point_run_2026-11-16/DISPOSITIONS_MP.txt` (MP-PASS stands;
  M_WR = 0.73–0.83 m_R).*
- *Engine: GL-W's library, read-only, Python 3.11.9 with SciPy. Nothing outside this folder was edited, except the
  pointer and riders listed in section 4.*

## 0. Result

**MP-SC-UNDECIDED, by the frozen rule, refereed.** At one loop the meeting-point premise can be neither confirmed nor
excluded by self-consistency.

- **The question.** With exact parity the gauge data fix the matching scale m_R(own). The meeting premise fixes the
  start Λ_b, and the gauge loops then fix the vacuum's M_WR′. Self-consistency asks M_WR′ = m_R(own).
- **Thresholds barely move the start.** Matching with the vacuum's own heavy thresholds at m_R(own) = 0.987–0.989 m_R
  lowers the meeting point by 1.0–1.3 %. The fixed point is unique and converges in three steps.
- **The vacuum's W_R mass comes out 15–26 % short.** ρ′ = M_WR′/m_R(own) = 0.756–0.846 (one-loop gauge start) and
  0.739–0.824 (two-loop start, run consistently). The record's own threshold band is u = 0.016–0.019, so no point is
  self-consistent at that precision. D5 stays the minimiser at all 24 points.
- **But the one-loop uncertainty here is larger than the whole effect.** At these points the record's scale-variation
  estimator gives u_d = 0.27–0.33 (the protocol had used 0.16, measured at other points). Evaluated near the vev
  (μ = 2 μ_m) instead of at μ_m, ρ′ = 1.00–1.10. So even the sign of the mismatch is not fixed at one loop.
- **The points are outside the record's tree-unitarity control.** a0 = 0.556–0.573 at μ_m, above the strict 1/2. The
  running from the start passes through a0 > 1.
- **As an α_s statement.** Holding the other inputs fixed, self-consistency would need α_s(M_Z) = 0.122–0.125, with a
  one-loop width of about 0.006–0.008, against 0.1180. That is within about one width. It restates ρ′ in α_s units;
  it is not a tension and not a test.

| | one-loop start | two-loop start (consistent) |
|---|---|---|
| Λ* | 1.061–1.064 × 10¹⁵ GeV | 0.991–0.993 × 10¹⁵ GeV |
| m_R(own)/m_R | 0.987–0.988 | 0.989 |
| ρ′ | 0.756–0.846 | 0.739–0.824 |
| within ln 1.25 (frozen band) | 8 of 12 (cases S, H) | 4 of 12 (case H) |
| within the band at these points (ln 1.35–1.39) | 12 of 12 | 12 of 12 |
| α_s^SC (cases H, S, D; fit F:0.5) | 0.1222, 0.1230, ~0.1247 | 0.1229, 0.1237, ~0.1254 |

The 2L column as run was mixed-order, with ρ′ biased 3.1 % low; the table gives the consistent values (DISPOSITIONS R1).

## 1. What it does and does not show

- **It shows** [C]: once the vacuum's own thresholds are included, the start at the couplings' meeting point gives a
  W_R mass 15–26 % below the matching scale, a factor of 9–21 outside the record's threshold band. The one-loop scalar
  sector cannot resolve a mismatch of this size here.
- **The premise-first line is not excluded** by self-consistency, and it gains no prediction [I]. The count is unchanged:
  Test MP traded one declared scale for one premise, and this test adds nothing to that trade.
- **What would decide it** [I]:
  - a two-loop quartic functional for the 248 scalars (not in the record);
  - control of the boundary thresholds at Λ_b: a threshold difference of 0.35 there moves ρ′ across the whole band;
  - control of the strongly coupled region (a0 > 1) between the start and about 5 μ_m.
- **Not supplied**: B1–B3, (ii), (iv), the light doublet, the neutrino side.

## 2. Predictions (scored as written)

| | Prediction | Outcome |
|---|---|---|
| Z1 | fixed points within 6 steps | held (3 steps) |
| Z2 | the meeting point moves at most 28 %, more likely up | held in size (1.0–1.3 %); **failed** in direction (down at 24/24) |
| Z3 | no SC-CONSISTENT point; ρ′ 0.70–0.95 | held |
| Z4 | MP-SC-UNDECIDED (60 %) | held |
| Z5 | D5 first at all 24 | held |
| Z6 | α_s^SC in [0.120, 0.126] for all three cases | **failed** as written (case D 0.1266 as run; corrected 0.122–0.125) |

Why Z2's direction failed: the thresholds raise g_4, but they raise g_L slightly more, and the matching scale itself
drops. The two effects are about equal.

## 3. Limits

- The scalar sector runs at one loop. u_d is an estimator, not a bound.
- No thresholds at Λ_b.
- The K-checks were re-run by the referee at one consistent-2L point only (all pass).
- The singlet unitarity measure only; not the full coupled-channel matrix.
- The freeze rests on file times; the folder is untracked.

## 4. Record lines applied

- `../meeting_point_run_2026-11-16/NOTE.md` l.10: pointer to `DISPOSITIONS_MP.txt` (MP refereed; range 0.73–0.83).
- `../premise_inventory_2026-11-16/NOTE.md`: dated rider appended at the end (MP refereed and corrected; its §5
  item 2 run as this test).

## Rider, 21 Nov 2026 (Scoping NP2; appended, the lines above are unchanged)

- The follow-up scoping `../no_preference_two_loop_2026-11-21/` (refereed; `DISPOSITIONS_NP2.txt` takes precedence)
  asked whether a two-loop build could make this test decisive. Its verdict is NO-GO.
  - The premise ties the scalar sector's pole to the meeting point, and the scheme that defines that pole is free by
    O(1) e-fold. The referee's engine runs show this moves α_s^SC by 0.003–0.018, more than the whole one-loop
    discrepancy.
  - Even with the schemes fixed by convention, a build including the two-loop effective potential projects
    0.0042–0.0065 in α_s by the record's linear rule.
- At a lattice-π/a reading of the pole, ρ′ = 1.01–1.13. That is a reading, not evidence: nothing prefers that regulator.
