# Test MP: the gauge-loop start placed where the Pati–Salam couplings meet (16 November 2026)

*Author, 16 Nov: "what if we force them to meet exactly?", then "Yes, set it up".*

- *Files: `PROTOCOL_MP.txt` (frozen before the run; prefix sha256 48e8bfc9…1443 as printed by the script; whole-file
  hash and time in `working/FREEZE_WITNESS_MP.txt`); `working/mp_run.py`, `mp_points.jsonl` (24 records),
  `mp_run_run3_output.txt`; the post-hoc `working/mp_margin_posthoc.py` and its output.*
- *Engine: GL-W's library, imported read-only, on Python 3.11.9 with SciPy 1.16.2, as the gauge-loop tests used. Runs
  1 and 2 failed at start-up (no SciPy in the interpreter I first used; a wrong path of mine); their outputs are kept.*
- *21 Nov: refereed (`working/referee_mp/REFEREE_MP.txt`, MINOR REVISION; MP-PASS stands). `DISPOSITIONS_MP.txt` takes precedence where they differ: M_WR = 0.73–0.83 m_R, not 0.71–0.83; the post-hoc "minima" are saddles. Not blind: the protocol says what I expected.*
- *Tags: [R] record, [C] computed here, [I] inference.*

## 0. Result

**MP-PASS, by the frozen rule: all 24 points are D5-FIRST and IN-BAND.**

| | Start at the one-loop meeting scale | Start at the two-loop meeting scale |
|---|---|---|
| Λ_b | 1.0756 × 10¹⁵ GeV | 1.0033 × 10¹⁵ GeV |
| M_WR / m_R, cases (0.5681, D) | 0.746–0.756 | 0.708–0.717 |
| M_WR / m_R, cases (0.5681, S) | 0.798–0.808 | 0.756–0.765 |
| M_WR / m_R, cases (10⁻⁵, H) | 0.825–0.834 | 0.781–0.789 |
| Λ_b / M_WR | 28.5–31.9 | 28.1–31.3 |
| D5's quartic at m_R | 0.0062–0.0077 | 0.0075–0.0089 |
| Global minimiser of V₄ at m_R | D5 (strict) at 12 of 12 | D5 (strict) at 12 of 12 |

- Twelve combos: three Majorana cases times the fits F:0.5, F:0.7, F:0.8, F′:0.5. Strong limit λ_N = 10⁴.
- Every point is in the extended convention: D5's quartic is still positive at m_R, so the Gildener–Weinberg scale lies
  below m_R and M_WR is the record's extended value. The band is [0.6, 1.7] m_R.
- The scale agrees with the record's estimate of 0.75–0.85 m_R by interpolation (b1 scoping, T4), now computed.

**The margin (post hoc, not in the protocol)** [C]. The frozen run's "second-lowest" value was D5's parity image, which
is degenerate with it, so it gives no margin. Listing the distinct local minima at three points (one per case, fit
F:0.8, one-loop meeting scale): the nearest direction that is not D5 lies 110 %, 133 % and 148 % above D5 in V₄. It is
a rank-two right-handed configuration. The pure-bidoublet and Σ directions lie 170–250 % above. So the order is not
marginal here.

## 1. What it does and does not show

- **It shows** [C]: with the start placed at the couplings' meeting point, at one-loop accuracy for the scalar sector,
  the right vacuum is the lowest direction by a wide margin and the right-handed scale comes out 17–29 % below the
  value the gauge couplings were matched at.
- **So one declared scale can be traded** [I]: Λ_b can be replaced by the premise "the start is where the gauge
  couplings are equal". The count does not fall: one declared number becomes one declared premise. It becomes a
  premise of the "no preference" kind (no preferred gauge factor), alongside B1 and B3.
- **It is not self-consistent as it stands** [R, I]. The meeting scale was computed from couplings matched at
  m_R = 4.518 × 10¹³ GeV, and the vacuum this start produces has M_WR = 0.71–0.83 m_R. GL-W's self-consistent boundary,
  with the vacuum's own thresholds, is 1.28–1.45 × 10¹⁵ GeV; the meeting scales are 0.74–0.84 (one loop) and 0.69–0.78
  (two loops) of it. Whether a self-consistent solution exists with the start at the meeting point, when the matching
  scale is moved to the vacuum's own, was not computed. The record notes that thresholds move both scales together.
- **It does not supply** B1, B2 or B3; (ii) and (iv); a long-lived light doublet; or the neutrino side. Those stand as
  the record has them. It is generic to left–right Pati–Salam models with this content.
- **"The window's lower edge is marginal"** (GL NOTE l.639) refers to the Higgs-window tests with a matched light
  doublet, not to the order of the Majorana directions. The two should not be confused, as I did when I first
  answered the author's question.

## 2. Limits

- The quartics, Yukawa and Majorana couplings run at one loop; only the gauge couplings have a two-loop version, used
  to place the second start. A two-loop quartic functional for 248 scalars is not in the record.
- The order is read from the minimiser of V₄ at m_R. D5's quartic reaches zero 0.2–0.35 e-fold lower; that the order
  holds over that stretch is an inference from the margin, not computed.
- The look-elsewhere caveat of the b1 scoping stands: many scales of the record lie within a decade of 10¹⁵–10¹⁶ GeV,
  and a random scale lands within a factor 1.5 of the window about 23 % of the time.
- The margin check covers 3 of the 24 points.

## 3. Proposed record lines (not applied)

1. GL NOTE §7.5, after the T4 line: "16 Nov, Test MP (unrefereed): with the start at the meeting scale (1.0756 × 10¹⁵
   GeV one loop, 1.0033 × 10¹⁵ two loops), D5 is the global minimiser of V₄ at m_R at 24 of 24 points and M_WR =
   0.71–0.83 m_R (extended convention); the nearest non-D5 minimum is 110–148 % above (3 points, post hoc). Not
   self-consistent in the thresholds."
2. BIG, Remark `sign:neutral`: no change proposed until refereed.
