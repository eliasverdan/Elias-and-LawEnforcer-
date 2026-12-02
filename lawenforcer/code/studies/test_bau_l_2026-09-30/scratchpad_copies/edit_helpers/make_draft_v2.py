"""Build protocol_draft_v2.txt from v1 with the author's decisions of 30 September 2026 (build_report sec. 8)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

N = pathlib.Path(str(_REPO / "code/studies/test_bau_l_2026-09-30"))
s = (N / 'protocol_draft_v1.txt').read_text(encoding='ascii')


def rep(a, b):
    global s
    assert s.count(a) == 1, 'pattern not unique/missing: ' + a[:90]
    s = s.replace(a, b)


# ---- header ------------------------------------------------------------------------------------------------------
rep("""*DRAFT v1 (builder, 30 September 2026), from the author's design brief NOTES/design_brief.txt. Not frozen; not yet
refereed.""",
    """*DRAFT v2 (builder, 30 September 2026): draft v1 (from the author's design brief NOTES/design_brief.txt) with the
author's decisions on the builder's issues written in (NOTES/build_report.txt secs. 3 and 8). Not frozen; not yet
refereed.""")

# ---- 0.1 ----------------------------------------------------------------------------------------------------------
rep("""- **Scope.** A FAIL does not cover: c_M != 0 (for example a singlet-fermion completion, sec. 1.7); a complex vt (arg vt
  != pi, from complex dimension-five scalar operators or a spontaneous bidoublet phase, sec. 1.3); a light X_L doublet;
  the other sign classes of M_u; non-thermal N production; histories other than H1 and H2.""",
    """- **Complex vt.** A complex vt (arg vt != pi, from complex dimension-five scalar operators linear in X_L, sec. 1.3) is
  covered only by the reported variant V6-L (sec. 2), never by the decisive card.
- **Scope.** A FAIL does not cover: c_M != 0 (for example a singlet-fermion completion, sec. 1.7); a complex vt (V6-L
  reports it; a spontaneous bidoublet phase would also violate theta-bar = 0); y_t^PS(m_R) > sqrt(4 pi) (the decisive
  ceiling, sec. 1.4); a light X_L doublet; the other sign classes of M_u; non-thermal N production; histories other than
  H1 and H2.""")

# ---- 0.2 ----------------------------------------------------------------------------------------------------------
rep("""- **Size.** 0 < |vt| < vt_EW = v^2/(2 w_BAU) = 174^2/w_BAU = 2.5623822e-10 GeV: the EW edge w_L < v (sec. 1.4).
  sin^2 theta = w_L^2/v^2 = |vt|/vt_EW is the X_L share of the light Higgs.""",
    """- **Size.** |vt| = w_L^2/(2 w_BAU) and sin^2 theta = w_L^2/v^2 = |vt|/vt_EW, the X_L share of the light Higgs, with
  vt_EW = v^2/(2 w_BAU) = 174^2/w_BAU = 2.5623822e-10 GeV (the EW edge w_L < v, sec. 1.4). The EW edge is kinematic:
  there the bidoublet vev vanishes and y_t^PS(m_R) diverges. The decisive ceiling is the perturbative one,
  y_t^PS(m_R) <= sqrt(4 pi): |vt| <= vt_ceil = 0.98325 vt_EW = 2.5194687e-10 GeV (sec. 1.4).""")
rep("""- So the decisive card is Test BAU's T0-P(real) restricted to vt < 0 and |vt| < vt_EW, with f = 1 (card L-II, sec. 2).""",
    """- So the decisive card is Test BAU's T0-P(real) restricted to vt < 0 and |vt| <= vt_ceil, with f = 1 (card L-II,
  sec. 2).""")

# ---- 0.3 ----------------------------------------------------------------------------------------------------------
rep("""- The builder read the same records (the results sections of Test BAU and Test BAU-S).""",
    """- The builder read the same records (the results sections of Test BAU and Test BAU-S).
- The builder's synthetic dry runs (synthetic textures only; no T0 input) showed that the polish drives vt < 0 points to
  the |vt| ceiling (every vt < 0 synthetic job had exact points at the ceiling; with the draft-v1 ceiling vt_EW this
  meant y_t^PS ~ 4e3, which led to the perturbative ceiling of sec. 1.4), and the synthetic derivation checks showed
  Delta > 10 at 66 % of synthetic vt < 0 branch points. The priors of sec. 5 were revised before the freeze because of
  the latter.""")
rep("""| SR/scripts/baul_controls.py (BAUL_DRY=1) | NOTES/dry/baul_controls_run1_output.txt (and later dry runs, listed there) | dry runs of the controls (C4 as above; everything else synthetic) |
| SR/scripts/baul_run.py (BAUL_DRY=1 BAUL_SYNTH=1) | NOTES/dry/baul_run_run1_output.txt, baul_run_run2_output.txt | synthetic end-to-end runs: synthetic Dirac block and V_L in every card, tiny sizes; card F-L with the synthetic texture and a synthetic u_vt |""",
    """| scratchpad smoke_v2.py | console | development test after the author's decisions: the new ceiling, V6-L's chart and C2 (synthetic) |
| SR/scripts/baul_controls.py (BAUL_DRY=1) | NOTES/dry/baul_controls_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code) | dry runs of the controls (C4 as above; everything else synthetic) |
| SR/scripts/baul_run.py (BAUL_DRY=1 BAUL_SYNTH=1) | NOTES/dry/baul_run_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code) | synthetic end-to-end runs: synthetic Dirac block and V_L in every card, tiny sizes; card F-L with the synthetic texture and a synthetic u_vt |""")

# ---- 0.4 ----------------------------------------------------------------------------------------------------------
rep("""- Changed: (i) card L-II and its variants keep the eight classes with vt < 0 (V-sgn the eight with vt > 0); (ii) the chart
  ceiling of |vt| is vt_EW (1 - 1e-9) (sec. 2); (iii) the type-II CP vertex has f = 1, so the M_Delta band leaves the
  bracket and the fast objective (sec. 1.6); (iv) the seeds; (v) new: the per-point doublet quantities, the rule variant
  RV-YT1, the sub-flag EW-DOMINATED, card F-L.""",
    """- Changed: (i) card L-II and its real-vt variants keep the eight classes with vt < 0 (V-sgn the eight with vt > 0);
  (ii) the chart ceiling of |vt| is vt_ceil, the y_t^PS(m_R) = sqrt(4 pi) value (sec. 1.4, 2); (iii) the type-II CP
  vertex has f = 1, so the M_Delta band leaves the bracket and the fast objective (sec. 1.6); (iv) the seeds; (v) new:
  the per-point doublet quantities, the rule variant RV-YT1, the sub-flag EW-DOMINATED, the complex-vt variant V6-L,
  card F-L.""")
rep("""  run time inside the worker process for the duration of a job and restore them afterwards: VT_HI (the chart ceiling),""",
    """  run time inside the worker process for the duration of a job and restore them afterwards: VT_HI (log10 vt_ceil),""")
rep("""| chart ceiling | log10(vt_EW (1 - 1e-9)) = -9.591356089466498 | sec. 2 |""",
    """| sin^2 of the ceiling | 1 - (m_t(m_R)/(174 sqrt(4 pi)))^2 = 0.9832525059135196 (y_t^PS(m_R) = sqrt(4 pi)) | sec. 1.4 |
| vt_ceil (chart ceiling) | min(vt_EW (1 - 1e-9), 0.9832525059135196 vt_EW) = 2.519468732009486e-10 GeV; log10 = -9.598691027107778 | sec. 1.4, 2 |""")

# ---- 0.6 rules ------------------------------------------------------------------------------------------------------
rep("""   draw 0, variant 0 (L-II), 1 (V-sgn), 2 (V3-L), 3 (V4-L), 4 (V-capG), class the class index (0-7 for vt < 0, 8-15 for
   vt > 0), history 0 (H1) or 1 (H2); S_A = 20260930400000, S_B = 20260930900000 (disjoint from the scan seeds of Test""",
    """   draw 0, variant 0 (L-II), 1 (V-sgn), 2 (V3-L), 3 (V4-L), 4 (V-capG), 5 (V6-L), class the class index (0-7 for vt < 0
   and for V6-L's branch classes, 8-15 for vt > 0), history 0 (H1) or 1 (H2); S_A = 20260930400000, S_B = 20260930900000
   (192 seeds, disjoint from the scan seeds of Test""")
rep("""   A job raises (and the run is INCOMPLETE) if an exact point has the wrong sign or |vt| >= vt_EW, or if its scan seeds
   differ from rule 4.""",
    """   A job raises (and the run is INCOMPLETE) if an exact point has the wrong sign or |vt| > vt_ceil, or if its scan seeds
   differ from rule 4.""")

# ---- 1.3 ----------------------------------------------------------------------------------------------------------
rep("""  Card L-II declares its absence, together with c_M = 0 (sec. 1.7): the minimal doublet content. A complex vt is not
  covered by a FAIL (Test BAU's V6, which scans arg vt, passed in the triplet content).""",
    """  Card L-II declares its absence, together with c_M = 0 (sec. 1.7): the minimal doublet content. A complex vt is covered
  only by the reported variant V6-L (Test BAU's V6 chart with the L-II overrides, sec. 2): what option 1's content could
  reach if such operators are present; the cone forbids them up to the soft mu_Phi breaking. (Test BAU's V6, which scans
  arg vt, passed in the triplet content.)""")

# ---- 1.4 ----------------------------------------------------------------------------------------------------------
rep("""- The top Yukawa of the bidoublet at m_R: y_t^PS = m_t(m_R)/(174 cos theta), m_t(m_R) = 79.82319316226037 GeV. y_t^PS <= 1
  iff sin^2 theta <= 0.7895447824474986 (|vt| <= 2.0231e-10 GeV).""",
    """- The top Yukawa of the bidoublet at m_R: y_t^PS = m_t(m_R)/(174 cos theta), m_t(m_R) = 79.82319316226037 GeV. y_t^PS <= 1
  iff sin^2 theta <= 0.7895447824474986 (|vt| <= 2.0231e-10 GeV).
- **The decisive ceiling.** The EW edge w_L < v is kinematic: as sin^2 theta -> 1 the bidoublet vev vanishes and y_t^PS
  (= y_nu^PS by T0) diverges. The decisive cards therefore stop at perturbativity, y_t^PS(m_R) <= sqrt(4 pi):
  sin^2 theta <= 1 - (m_t(m_R)/(174 sqrt(4 pi)))^2 = 0.9832525059135196, i.e.
      |vt| <= vt_ceil = min(vt_EW (1 - 1e-9), 0.9832525059135196 vt_EW) = 2.519468732009486e-10 GeV,
  1.7 % below the EW edge. RV-YT1 keeps the stronger y_t^PS <= 1 as a rule variant (sec. 3).""")

# ---- 2 cards -----------------------------------------------------------------------------------------------------
rep("""  - the chart log10|vt| = -14 + u_vt (log10(vt_EW (1 - 1e-9)) + 14), u_vt clipped to [0, 1 - 1e-9] (Test BAU's chart with
    its ceiling moved); every class exists at every point (Test BAU sec. 1.4);""",
    """  - the chart log10|vt| = -14 + u_vt (log10(vt_ceil) + 14), u_vt clipped to [0, 1 - 1e-9] (Test BAU's chart with its
    ceiling moved to vt_ceil = 2.519468732009486e-10 GeV, sec. 1.4); every class exists at every point (Test BAU
    sec. 1.4);""")
rep("""- **V-sgn (reported; no label on the decisive item).** As L-II with vt > 0: classes 8-15, chart ceiling
  min(vt_EW (1 - 1e-9), w_BAU sigma_1^2/4 (1 - 1e-9)) (Test BAU's existence edge for vt > 0 and the EW edge); primary
  sizes. What the doublet content would give with the triplet's sign.""",
    """- **V-sgn (reported; no label on the decisive item).** As L-II with vt > 0: classes 8-15, chart ceiling
  min(vt_ceil, w_BAU sigma_1^2/4 (1 - 1e-9)) (Test BAU's existence edge for vt > 0 and the L-II ceiling); primary sizes.
  What the doublet content would give with the triplet's sign.""")
rep("""- **V-capG.** As L-II with the cap doubled to M_3 <= 3.753094693888588e14 GeV (the doublet ceiling is not fixed by a
  renormalisable coupling, sec. 1.4); primary sizes.""",
    """- **V-capG.** As L-II with the cap doubled to M_3 <= 3.753094693888588e14 GeV (the doublet ceiling is not fixed by a
  renormalisable coupling, sec. 1.4); primary sizes.
- **V6-L (reported; no label on the decisive item).** As L-II with a complex vt: Test BAU's V6 chart (sec. 2.3 there:
  theta = arg vt = pi + (2 u_theta - 1) h over the existence window, h = pi if c* >= 1 and pi - arccos(c*) otherwise,
  c* = w_BAU sigma_1^2/(2|vt|) - 1, u_theta clipped to [1e-9, 1 - 1e-9]; |vt| log-uniform on [1e-14, vt_ceil]; the
  window fraction recorded), the eight branch classes (index 4 b_1 + 2 b_2 + b_3, 0-7), the f = 1 vertex, Test BAU's
  cap, variant sizes, both histories. What option 1's content could reach if complex dimension-five scalar operators
  linear in X_L are present (sec. 1.3).""")
rep("""  - Per row: inside the EW edge iff |vt| < vt_EW; w_L, sin^2 theta, y_t^PS; R_lo, R_hi, R_core_lo, R_c; Test BAU's pass
    and strict flags; the L-II pass (inside and passing) and L-II strict (inside and strict); RV-YT1.""",
    """  - Per row: inside the EW edge iff |vt| < vt_EW; inside the L-II domain iff |vt| <= vt_ceil (y_t^PS <= sqrt(4 pi));
    w_L, sin^2 theta, y_t^PS; R_lo, R_hi, R_core_lo, R_c; Test BAU's pass and strict flags; the L-II pass (inside the
    L-II domain and passing) and L-II strict (inside the L-II domain and strict); RV-YT1.""")
rep("""- **Jobs.** Ten (five cards x two histories) in one pool of worker processes, longest first; card F-L in the main process.""",
    """- **Jobs.** Twelve (six cards x two histories) in one pool of worker processes, longest first; card F-L in the main
  process.""")
rep("""| V-capG | 4 | 0-7 | (16, 32, 8, 32, 4) | 3.753094693888588e14 |""",
    """| V-capG | 4 | 0-7 | (16, 32, 8, 32, 4) | 3.753094693888588e14 |
| V6-L | 5 | 0-7 (branch classes, complex vt) | (15, 16, 4, 16, 2) | 1.876547346944294e14 |""")

# ---- 3 --------------------------------------------------------------------------------------------------------------
rep("""  y_t^PS(m_R) = m_t(m_R)/(174 cos theta), and the flags inside the edge, y_t^PS <= 1, y_t^PS <= sqrt(4 pi) (reported
  only; sin^2 theta <= 0.98325), sin^2 theta > 1/2.""",
    """  y_t^PS(m_R) = m_t(m_R)/(174 cos theta), and the flags inside the EW edge, inside the L-II domain (|vt| <= vt_ceil,
  y_t^PS <= sqrt(4 pi)), y_t^PS <= 1, sin^2 theta > 1/2.""")
rep("""  ranges of sin^2 theta, w_L and y_t^PS and the numbers of strict passes with sin^2 theta > 1/2, with y_t^PS <= 1 and
  with y_t^PS <= sqrt(4 pi). (The chart reaches sin^2 theta = 1 - 1.1e-8, where y_t^PS ~ 4e3: the decisive label does
  not test perturbativity; RV-YT1 and the sqrt(4 pi) count report it.)""",
    """  ranges of sin^2 theta, w_L and y_t^PS and the numbers of strict passes with sin^2 theta > 1/2 and with y_t^PS <= 1
  (every exact point has y_t^PS <= sqrt(4 pi) by the chart ceiling); for V6-L also arg vt and the window fraction.""")
rep("""- **Card F-L**: the counts {n, inside edge, pass, strict, RV-YT1 pass, not reproduced, not evaluated}, and the rows.""",
    """- **Card F-L**: the counts {n, inside the EW edge, inside the L-II domain, pass, strict, RV-YT1 pass, not reproduced,
  not evaluated}, and the rows.""")
rep("""  <label> [H1, H2] ; V-capG <label> [H1, H2] ; F-L: {counts}". A failed control gives "Test BAU-L: BROKEN", a failed
  job "Test BAU-L: INCOMPLETE (...)".""",
    """  <label> [H1, H2] ; V-capG <label> [H1, H2] ; V6-L (complex vt) <label> [H1, H2] ; F-L: {counts}". A failed control
  gives "Test BAU-L: BROKEN", a failed job "Test BAU-L: INCOMPLETE (...)".""")

# ---- 4 controls ---------------------------------------------------------------------------------------------------
rep("""  derived constants of sec. 0.4 against their definitions (w_d, vt_EW, the RV-YT1 threshold, the V-capG cap, m_t(m_R))
  to 1e-12 relative; the 160 scan seeds of sec. 2 distinct and, with the calibration offsets + 7, disjoint from every""",
    """  derived constants of sec. 0.4 against their definitions (w_d, vt_EW, the RV-YT1 threshold, the V-capG cap, m_t(m_R),
  the sin^2 of the ceiling, vt_ceil and its log10) to 1e-12 relative; the 192 scan seeds of sec. 2 distinct and, with the
  calibration offsets + 7, disjoint from every""")
rep("""- **C3 the chart and the edge** (synthetic).
  - (a) L-II chart at u_vt in {0, 0.25, 0.5, 0.75, 1 - 1e-9, 1, 1.5}: every value exists, is negative and at most
    vt_EW (1 - 1e-9) in modulus, and the largest reaches vt_EW (1 - 1e-9)(1 - 1e-7); the mpmath chart equals the double
    one to 1e-12.
  - (b) vt < 0: all eight branches exist at 2000 of 2000 synthetic points (m_1 from 1e-7 eV, random u_vt); the mpmath
    reconstruction exists and stays inside the edge at 40 of 40.
  - (c) V-sgn chart (vt > 0): at 2000 synthetic points, every branch exists at the chart points and no chart value exceeds
    min(vt_EW (1 - 1e-9), w_BAU sigma_1^2/4); where w_BAU sigma_1^2/4 < vt_EW no branch exists at
    w_BAU sigma_1^2/4 (1 + 1e-6); at least 100 points of each kind.""",
    """- **C3 the chart and its ceiling** (synthetic).
  - (a) L-II chart at u_vt in {0, 0.25, 0.5, 0.75, 1 - 1e-9, 1, 1.5}: every value exists, is negative and at most vt_ceil
    in modulus, and the largest reaches vt_ceil (1 - 1e-7); the mpmath chart equals the double one to 1e-12; y_t^PS at
    vt_ceil equals sqrt(4 pi) to 1e-12, and vt_ceil < vt_EW (1 - 1e-9).
  - (b) vt < 0: all eight branches exist at 2000 of 2000 synthetic points (m_1 from 1e-7 eV, random u_vt); the mpmath
    reconstruction exists and stays within vt_ceil at 40 of 40.
  - (c) V-sgn chart (vt > 0): at 2000 synthetic points, every branch exists at the chart points and no chart value exceeds
    min(vt_ceil, w_BAU sigma_1^2/4); where w_BAU sigma_1^2/4 < vt_ceil no branch exists at w_BAU sigma_1^2/4 (1 + 1e-6);
    at least 100 points of each kind.""")
rep("""  - (e) Inside worker processes, each job installs the L-II chart, one M_Delta configuration with f = 1, its cap and the
    seeds, keeps the eight classes of its sign, and the frozen state is restored afterwards.""",
    """  - (e) Inside worker processes, each job installs the L-II chart, one M_Delta configuration with f = 1, its cap and the
    seeds, keeps the eight classes of its sign (V6-L: its eight branch classes), and the frozen state is restored
    afterwards.
  - (f) V6-L chart (complex vt) at 2000 synthetic points (one at u_vt = 1): |vt| <= vt_ceil, all eight branches exist at
    every chart point (arg vt in the existence window), and the mpmath chart equals the double one to 1e-12 (40 points).""")
rep("""- **C5 synthetic end-to-end.** The ten jobs at sizes (8, 2, 2, 2, 1) on the synthetic texture of rule 4, through the job""",
    """- **C5 synthetic end-to-end.** The twelve jobs at sizes (8, 2, 2, 2, 1) on the synthetic texture of rule 4, through the job""")
rep("""  chart, one configuration with f = 1 and its cap; every exact point has the card's sign, |vt| < vt_EW and its doublet
  record;""",
    """  chart, one configuration with f = 1 and its cap; every exact point has the card's sign (0 for V6-L), |vt| <= vt_ceil
  and its doublet record;""")

# ---- 5 priors ------------------------------------------------------------------------------------------------------
rep("""## 5. Expectations (priors, the author's, written after reading Test BAU run 1; sec. 0.3)

| outcome | prior |
|---|---|
| L-II: PASS | 45 % |
|   EW-DOMINATED, given PASS | 90 % |
|   H2 only, given PASS | 80 % |
| L-II: FINE-TUNED-ONLY | 10 % |
| L-II: THEORY-LIMITED or SEARCH-LIMITED | 30 % |
| L-II: FAIL | 15 % |
| RV-YT1 removes every strict pass | 60 % |
| V-sgn: PASS | 85 % |""",
    """## 5. Expectations (priors, the author's, written after reading Test BAU run 1; sec. 0.3)

| outcome | prior |
|---|---|
| L-II: PASS | 35 % |
|   EW-DOMINATED, given PASS | 90 % |
|   H2 only, given PASS | 80 % |
| L-II: FINE-TUNED-ONLY | 20 % |
| L-II: THEORY-LIMITED or SEARCH-LIMITED | 30 % |
| L-II: FAIL | 15 % |
| RV-YT1 removes every strict pass | 60 % |
| V-sgn: PASS | 85 % |
| V6-L: PASS | 70 % |

(Revised before the freeze from the brief's PASS 45 % and FINE-TUNED-ONLY 10 %, because the builder's synthetic runs
showed that TUNED is common for vt < 0: Delta > 10 at 66 % of synthetic branch points, sec. 0.3 and 1.8.)""")

# ---- 6 meanings ------------------------------------------------------------------------------------------------------
rep("""  breaks Test M's one-doublet matching; for option 2 it is a statement about mu_Phi. If RV-YT1 removes every strict pass,
  the pass needs a bidoublet top Yukawa above 1 at m_R. A MARGINAL PASS says the same with no margin for the neglected
  effects of Test BAU sec. 1.7.""",
    """  breaks Test M's one-doublet matching; for option 2 it is a statement about mu_Phi. Every pass has y_t^PS(m_R) <=
  sqrt(4 pi) by the ceiling; if RV-YT1 removes every strict pass, the pass needs a bidoublet top Yukawa between 1 and
  sqrt(4 pi) at m_R. A MARGINAL PASS says the same with no margin for the neglected effects of Test BAU sec. 1.7.""")
rep("""  or the EW edge as well (V-sgn not PASS). The doublet routes (options 1 and 2) would need another Dirac texture, a
  non-minimal completion (c_M != 0, a complex vt) or another history. A clean negative for T0 in the minimal doublet
  content, not for the construction.""",
    """  or the ceiling as well (V-sgn not PASS), and V6-L whether a free phase of vt (available only without the cone's
  symmetry) would change it. The doublet routes (options 1 and 2) would need another Dirac texture, a non-minimal
  completion (c_M != 0, a complex vt) or another history. A clean negative for T0 in the minimal doublet content, not
  for the construction.""")
rep("""- **V3-L, V4-L.** As Test BAU's V3 and V4: the oscillation angles and the ordering.""",
    """- **V3-L, V4-L.** As Test BAU's V3 and V4: the oscillation angles and the ordering.
- **V6-L.** What option 1's content could reach if complex dimension-five scalar operators linear in X_L are present
  (P allows them; the cone forbids them up to the soft mu_Phi breaking): a PASS there with L-II not PASS says the pass
  needs the phase that only the non-minimal content supplies. Reported, not decisive.""")

# ---- 7 budget ------------------------------------------------------------------------------------------------------
rep("""- Pool of 8 worker processes (tables; the ten jobs, longest first); card F-L in the main process.
- Budget (estimates, not rules; NOTES/build_report.txt sec. 6): controls ~12 min (tables ~5.5 min, C5 ~5 min); the run
  ~45 min wall (30-75 min; tables ~5.5 min), ~3-4 h CPU.""",
    """- Pool of 8 worker processes (tables; the twelve jobs, longest first); card F-L in the main process.
- Budget (estimates, not rules; NOTES/build_report.txt secs. 6 and 8): controls ~13 min (tables ~5.5 min, C5 ~6 min);
  the run ~50 min wall (35-90 min under contention; tables ~5.5 min), ~4-5 h CPU.""")

assert all(ord(c) < 128 for c in s)
(N / 'protocol_draft_v2.txt').write_bytes(s.encode('ascii'))
print('written', len(s))
