"""Make NOTES/protocol_draft_v4.txt: a copy of SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md (= draft v3) with
the author's decisions on referee round 2 (NOTES/referee_r2.txt, findings 1-8) written in.  Each replacement must match
exactly once."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

SR = pathlib.Path(str(_REPO / "code"))
SRC = SR / 'RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md'
DST = SR / "studies/test_bau_l_2026-09-30/protocol_draft_v4.txt"
MARK = '(Results follow below; nothing above this line was edited after the run.)'

s = SRC.read_text(encoding='ascii')
assert '\r' not in s
REPL = []


def R(old, new):
    REPL.append((old, new))


# ------------------------------------------------------------------------------------------------------------ header
R("""declarations are co-decisive cards (secs. 1.1-1.2), option 1's triplet content is card V6-L's (sec. 1.3), and two
sub-scans and new reports cover the ceiling (secs. 2-3). Everything above the marker line is frozen at the freeze;
results are appended below it, verdict first, deviations recorded there. SR = spectral_route_2026-09/,
NOTES = SR/notes/test_bau_l_2026-09-30/.*""",
  """declarations are co-decisive cards (secs. 1.1-1.2), option 1's triplet content is card V6-L's (sec. 1.3), and two
sub-scans and new reports cover the ceiling (secs. 2-3). A second round (NOTES/referee_r2.txt: READY AFTER FIXES) found
the label rules inconsistent where one card's domain contains another's; the author's decisions are written in (build
report sec. 10): L-II's union includes L-II-Y, V3-L, V-capG and V6-L take pooled labels (sec. 2), and the sub-flag
TUNE-EDGE marks a PASS at the tuning tolerance (sec. 3). Everything above the marker line is frozen at the freeze;
results are appended below it, verdict first, deviations recorded there. SR = spectral_route_2026-09/,
NOTES = SR/notes/test_bau_l_2026-09-30/.*""")

# ------------------------------------------------------------------------------------------------------------ 0.1
R("""  generically complex with an O(1) phase (sec. 1.3; referee r1 finding 2). It is covered by card V6-L, labelled and
  printed as "option 1 (Test M content)" (sec. 2); its label does not enter the doublet-content label. L-II and L-II+
  cover option 1 only with kappa_T = 0 declared.""",
  """  generically complex with an O(1) phase (sec. 1.3; referee r1 finding 2). It is covered by card V6-L, labelled and
  printed as "option 1 (Test M content)", with its label pooled with L-II's and L-II+'s points, which its domain
  contains (sec. 2); its label does not enter the doublet-content label. L-II and L-II+ cover option 1 only with
  kappa_T = 0 declared.""")

# ------------------------------------------------------------------------------------------------------------ 0.2
R("""  construction's P^2 = -1 on fermions gives vt = -w_L^2/(2 w_BAU) < 0 at every point under the X-parity P (card L-II)""",
  """  construction's P^2 = -1 on fermions gives vt = -|w_L|^2/(2 w_BAU) < 0 at every point under the X-parity P (card L-II)""")
R("""  and |vt| <= vt_ceil (L-II, whose label is taken over the union with its untuned sub-scan L-II-U), or to vt > 0 and
  |vt| <= min(vt_ceil, w_BAU sigma_1^2/4) (L-II+) (sec. 2).""",
  """  and |vt| <= vt_ceil (L-II, whose label is taken over the union with its sub-scans L-II-U and L-II-Y), or to vt > 0
  and |vt| <= min(vt_ceil, w_BAU sigma_1^2/4) (L-II+) (sec. 2).""")

# ------------------------------------------------------------------------------------------------------------ 0.3
R("""  boundary, as the tail boundary was in Test BAU's run 1). The Delta range of the strict passes is reported (sec. 3).""",
  """  boundary, as the tail boundary was in Test BAU's run 1). The Delta range of the strict passes is reported (sec. 3),
  and the sub-flag TUNE-EDGE was added (referee r2 finding 3). The same run showed V3-L, V-capG and V6-L below the L-II
  union (FINE-TUNED-ONLY against PASS on the synthetic texture), which led to the pooled labels of sec. 2 (referee r2
  finding 2).""")
R("""| NOTES/referee_scratch/ref1_checks.py | ref1_checks_output.txt | four-component parity identities, synthetic holomorphic 6 x 6 matrices, the p3 Clifford Pin lift, the vt < 0 cancellation measure on synthetic sigma, indicative Yukawa running; no T0 input |""",
  """| NOTES/referee_scratch/ref1_checks.py | ref1_checks_output.txt | four-component parity identities, synthetic holomorphic 6 x 6 matrices, the p3 Clifford Pin lift, the vt < 0 cancellation measure on synthetic sigma, indicative Yukawa running; no T0 input |
| NOTES/referee_scratch/ref2_checks.py | ref2_checks_output.txt | the union rules on hand-made records; the labels and Delta values of the synthetic dry-run-4 records; no T0 input |
| scratchpad smoke_r2.py (copy in NOTES/scratchpad_copies/) | console (not retained) | development test after referee round 2: C0's constants and seeds, C1 (d), C5 (b), and the new label assembly on the synthetic dry-run-4 job records |""")
R("""| SR/scripts/baul_controls.py (BAUL_DRY=1) | NOTES/dry/baul_controls_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code), _run4 (draft v3 code) | dry runs of the controls (C4 as above; everything else synthetic or unit-free) |
| SR/scripts/baul_run.py (BAUL_DRY=1 BAUL_SYNTH=1) | NOTES/dry/baul_run_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code), _run4 (draft v3 code) | synthetic end-to-end runs: synthetic Dirac block and V_L in every card, tiny sizes; card F-L with the synthetic texture and a synthetic u_vt (runs 1-3 wrote the recorded vt of the F-L points, see above; run 4 does not) |""",
  """| SR/scripts/baul_controls.py (BAUL_DRY=1) | NOTES/dry/baul_controls_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code), _run4 (draft v3 code), _run5 (draft v4 code) | dry runs of the controls (C4 as above; everything else synthetic or unit-free) |
| SR/scripts/baul_run.py (BAUL_DRY=1 BAUL_SYNTH=1) | NOTES/dry/baul_run_run1_output.txt, _run2 (draft v1 code), _run3 (draft v2 code), _run4 (draft v3 code), _run5 (draft v4 code) | synthetic end-to-end runs: synthetic Dirac block and V_L in every card, tiny sizes; card F-L with the synthetic texture and a synthetic u_vt (runs 1-3 wrote the recorded vt of the F-L points, see above; runs 4-5 do not) |""")

# ------------------------------------------------------------------------------------------------------------ 0.4
R("""  the rule variant RV-YT1, the sub-flags EW-DOMINATED and CEILING, the union labels, the doublet-content label, the
  sub-scans L-II-U and L-II-Y, the complex-vt card V6-L (option 1), card F-L.""",
  """  the rule variant RV-YT1, the sub-flags EW-DOMINATED, CEILING and TUNE-EDGE, the union and pooled labels, the
  doublet-content label, the sub-scans L-II-U and L-II-Y, the complex-vt card V6-L (option 1), card F-L.""")
R("""| y_t^PS bins | <= 1, (1, 2], > 2 | sec. 3 |""",
  """| y_t^PS bins | <= 1, (1, 2], > 2 | sec. 3 |
| TUNE-EDGE threshold | Delta > 9 at every strict pass of every PASS history (TUNED: Delta > 10) | sec. 3 |
| reported Delta count | strict passes with Delta <= 5 | sec. 3 |
| best R_pass | min(R_lo, 2 R_core_lo) over accepted, non-DL2, HIERARCHICAL, untuned points; a strict pass iff >= R_thr = 0.980392 | sec. 3 |""")

# ------------------------------------------------------------------------------------------------------------ 1.1
R("""    spacetime factor is i gamma^0 (eta = +-i). The same holds with every sign flipped; a base-only lift has P^2 = +1 but
    no real structure (J^2 = -1); Test LR's fibre-only lift Gamma6 Gamma7 Gamma8 squares to +1 and, paired with a real
    spacetime factor, would give the opposite sign. So the construction's fermion parity is the imaginary one (control
    C1 (d); sec. 1.8).""",
  """    spacetime factor is i gamma^0 (eta = +-i). i P_total anticommutes with J, so the J-compatible lift is unique up to
    sign: P^2 = -1 is forced, not chosen. The same holds with every sign flipped. With the base signature flipped and
    the fibre unchanged (Cl(3,1) x Cl(6,4), p - q = 4 mod 8) the lift squares to +1, but there is then no real structure
    with J^2 = +1 (J^2 = -1); Test LR's fibre-only lift Gamma6 Gamma7 Gamma8 squares to +1 and, paired with a real
    spacetime factor, would give the opposite sign. So the construction's fermion parity is the imaginary one (control
    C1 (d); sec. 1.8). This holds in the frame of the construction's Pin lift, in which the bosons built from D_F
    transform by conjugation; since composing P with a quarter turn of the U(1) of fermion number plus X number changes
    P^2 on fermions and P^2 on X together (sec. 1.2), only their product is frame-free (referee r2 finding 6).""")
R("""    fermions, D_F by conjugation, and J) and differ only on the declared soft term mu_Phi. Test LR itself recorded the
    doublet type II "with a free relative phase" (D7, R1).""",
  """    fermions, D_F by conjugation, and J) and differ only on the declared soft term mu_Phi. Relative to the frame of the
    Pin lift, P^2 on X is the declared factor; Test LR's X_L <-> X_R is P^2 = +1 there. Test LR itself recorded the
    doublet type II "with a free relative phase" (D7, R1).""")

# ------------------------------------------------------------------------------------------------------------ 1.2
R("""  With the construction's P^2 = -1 on fermions: card L-II (X-parity P, P^2 = +1 on X) has vt = -w_L^2/(2 w_BAU) < 0 at
  every point; card L-II+ (X-parity P o Z2^L, P^2 = -1 on X) has vt = +|w_L|^2/(2 w_BAU) > 0 at every point.""",
  """  With the construction's P^2 = -1 on fermions: card L-II (X-parity P, P^2 = +1 on X) has vt = -|w_L|^2/(2 w_BAU) < 0
  at every point; card L-II+ (X-parity P o Z2^L, P^2 = -1 on X) has vt = +|w_L|^2/(2 w_BAU) > 0 at every point.""")
R("""  sqrt(M^2 + d^2) when vt > 0. The construction fixes P^2 = -1 on fermions (sec. 1.1); P^2 on X is declared (L-II,
  L-II+).""",
  """  sqrt(M^2 + d^2) when vt > 0. The construction fixes P^2 = -1 on fermions in the frame of its Pin lift, where the
  bosons built from D_F transform by conjugation (sec. 1.1); relative to that frame P^2 on X is the declared factor
  (L-II, L-II+), and Test LR's X_L <-> X_R is P^2 = +1 there.""")

# ------------------------------------------------------------------------------------------------------------ 1.8
R("""  four-component identities for eta = 1 and i hold exactly (0); in the p3 basis the Clifford relations, P_total^2 = -1
  and [P_total, Gamma] = 0 hold to 0, the spacetime factor is i gamma^0, the fibre-only lift squares to +1, and both
  real structures (J^2 = +1) commute with Gamma and P_total; the operator route for the four combinations (P^2 on""",
  """  four-component identities for eta = 1 and i hold exactly (0); in the p3 basis the Clifford relations, P_total^2 = -1
  and [P_total, Gamma] = 0 hold to 0, the spacetime factor is i gamma^0, the fibre-only lift squares to +1, both real
  structures (J^2 = +1) commute with Gamma and P_total, and i P_total anticommutes with them (dry controls run 5: the
  J-compatible lift is unique up to sign); the operator route for the four combinations (P^2 on""")

# ------------------------------------------------------------------------------------------------------------ 2
R("""  - its label is taken over the union with the sub-scan L-II-U, and its RV-YT1 label over L-II-Y and the points with
    y_t^PS <= 1 of L-II and L-II-U (sec. 3).""",
  """  - its label is taken over the union with the sub-scans L-II-U and L-II-Y (the L-II union), and its RV-YT1 label over
    the points of that union with y_t^PS <= 1 (sec. 3; referee r2 finding 1).""")
R("""  search of its own region. Variant sizes, both histories. Its exact points enter L-II's RV-YT1 label (sec. 3); its own
  labels are reported.""",
  """  search of its own region. Variant sizes, both histories. Its exact points join L-II's union, and so its RV-YT1 label
  (sec. 3; referee r2 finding 1); its own labels are reported.""")
R("""- **V3-L.** As L-II with (delta, s23^2) free over their NuFIT 6.0 3 sigma ranges (Test BAU V3); variant sizes
  (15, 16, 4, 16, 2).
- **V4-L.** As L-II with inverted ordering (Test BAU V4); variant sizes.
- **V-capG.** As L-II with the cap doubled to M_3 <= 3.753094693888588e14 GeV (the doublet ceiling is not fixed by a
  renormalisable coupling, sec. 1.4); primary sizes.""",
  """- **V3-L.** As L-II with (delta, s23^2) free over their NuFIT 6.0 3 sigma ranges (Test BAU V3); variant sizes
  (15, 16, 4, 16, 2). Its label is pooled with the L-II union (below).
- **V4-L.** As L-II with inverted ordering (Test BAU V4); variant sizes. Its label is its own (no containment, below).
- **V-capG.** As L-II with the cap doubled to M_3 <= 3.753094693888588e14 GeV (the doublet ceiling is not fixed by a
  renormalisable coupling, sec. 1.4); primary sizes. Its label is pooled with the L-II union (below).""")
R("""  complex with an O(1) phase (sec. 1.3). Its label is printed as "option 1 (Test M content)" and does not enter the
  doublet-content label. The existence window closes at large |vt| (referee r1 finding 6, scratch F: at""",
  """  complex with an O(1) phase (sec. 1.3). Its label is pooled with the L-II union and L-II+ (below), printed as
  "option 1 (Test M content)", and does not enter the doublet-content label. The existence window closes at large |vt|
  (referee r1 finding 6, scratch F: at""")
R("""- V3-L, V4-L, V-capG and the two sub-scans are variants of L-II (vt < 0); V6-L extends L-II to a complex vt around
  arg vt = pi.""",
  """- V3-L, V4-L, V-capG and the two sub-scans are variants of L-II (vt < 0); V6-L extends L-II to a complex vt around
  arg vt = pi.
- **Pooled labels (referee r2 finding 2).** A card whose domain contains another card's takes its label over the union
  of both cards' exact points, with the union rule of sec. 3: every exact point of the contained card is a valid point
  of the containing one (the same texture, histories, vertex, chart form and ceiling, and evaluation), so without the
  pooling a containing card could come out worse than the card it contains, only because the sub-scans are L-II's.
  - V3-L's label is taken over V3-L and the L-II union: the NuFIT-central (delta, s23^2) of L-II lie inside V3-L's
    3 sigma box.
  - V-capG's over V-capG and the L-II union: M_3 <= cap lies inside M_3 <= 2 cap, and the evaluation is otherwise the
    same.
  - V6-L's (option 1) over V6-L, the L-II union and L-II+: arg vt = pi is always inside V6-L's existence window, arg
    vt = 0 is inside it exactly where |vt| <= w_BAU sigma_1^2/4, which is L-II+'s edge, and the ceiling vt_ceil is the
    same. (Option 1's parameter space contains the cone's real-vt cases, kappa_T = 0 with either X-parity.)
  - V4-L keeps its own label: the inverted ordering contains no other card's domain.
  Each pooled label is printed; each card's own label is recorded and printed in the log. A pooled label is never worse
  than the L-II union's (for V6-L, than the doublet-content label); a better one says that the angles, the cap or the
  complex phase matter.""")

# ------------------------------------------------------------------------------------------------------------ 3
R("""- **L-II's label** (per history) is taken over the union of the exact points of L-II and L-II-U, with Test BAU-S's union
  rule (its sec. 3, the P_F label over S and the profile together): PASS if some strict pass (Test BAU's pass rule,
  HIERARCHICAL and not TUNED) exists among the accepted points of the union; FINE-TUNED-ONLY if some pass but no strict
  one; with no pass, over the labels of L-II and L-II-U: FAIL only if both are FAIL or EMPTY with at least one FAIL,
  EMPTY only if both are EMPTY, otherwise THEORY-LIMITED if either is THEORY-LIMITED (with its reasons), else
  SEARCH-LIMITED. MARGINAL on the union: in every PASS history the best strict R_lo of the union is below 3 R_thr.
  RV-HIER10, RV-TUNE100 and RV-SEQ of L-II are taken over the same union with their pass rules. The component labels
  of L-II and L-II-U are printed.""",
  """- **L-II's label** (per history) is taken over the union of the exact points of L-II, L-II-U and L-II-Y (the L-II
  union; referee r2 finding 1), with Test BAU-S's union rule (its sec. 3, the P_F label over S and the profile
  together): PASS if some strict pass (Test BAU's pass rule, HIERARCHICAL and not TUNED) exists among the accepted
  points of the union; FINE-TUNED-ONLY if some pass but no strict one; with no pass, over the labels of the components:
  FAIL only if all are FAIL or EMPTY with at least one FAIL, EMPTY only if all are EMPTY, otherwise THEORY-LIMITED if
  any is THEORY-LIMITED (with its reasons), else SEARCH-LIMITED. MARGINAL on the union: in every PASS history the best
  strict R_lo of the union is below 3 R_thr. RV-HIER10, RV-TUNE100 and RV-SEQ of L-II are taken over the same union
  with their pass rules. The flags, the strict ranges and the strict records are the union's. The component labels
  are recorded and printed.
- **Pooled labels** of V3-L, V-capG and V6-L (sec. 2): the same union rule over the card's exact points and those of the
  L-II union (V6-L: and of L-II+), for the primary label, the rule variants (RV-YT1 over the pooled points with
  y_t^PS <= 1) and the sub-flags; the components' own labels are recorded, and the strict records carry their source
  card.""")
R("""  equally, the label then printed "<a>/<b>" if they differ at equal rank). Both labels are printed. V6-L does not enter
  it.""",
  """  equally, the label then printed "<a>/<b>" if they differ at equal rank). Both labels are printed. It carries the
  sub-flags of the card that gives it (under "both", the flags both carry; referee r2 finding 8). V6-L does not enter
  it.""")
R("""- The sub-flags (MARGINAL), EW-DOMINATED and CEILING are printed on every labelled card that carries them, the variants
  included (referee r1 finding 16).""",
  """- **TUNE-EDGE** (sub-flag on a PASS label; referee r2 finding 3): every strict pass of every history labelled PASS has
  Delta > 9 (the TUNED threshold is Delta > 10). With the Delta range of the strict passes and the number of strict
  passes with Delta <= 5, both in the verdict line, it says whether a PASS rests on points at the tuning tolerance.
- The sub-flags (MARGINAL), EW-DOMINATED, CEILING and TUNE-EDGE are printed on every labelled card that carries them, the
  variants included (referee r1 finding 16).""")
R("""  BAU's label rule with this pass rule. For L-II it is taken over the union of L-II-Y's exact points and the exact points
  with y_t^PS <= 1 of L-II and L-II-U, with the union rule above (the components' labels: L-II-Y's Test BAU label and the
  RV-YT1 labels of L-II and L-II-U). A THEORY-LIMITED RV-YT1 label carries the reason "yt" first when some accepted point
  passes Test BAU's rule but not RV-YT1's; "near-miss" (Test BAU's "no other reason") is then dropped (referee r1
  finding 8).""",
  """  BAU's label rule with this pass rule. For L-II (and for the pooled labels) it is taken over the exact points of the
  union with y_t^PS <= 1, with the union rule above (the components' labels: their RV-YT1 labels); its points are among
  the union's (L-II-Y included), so RV-YT1 is never better than L-II's label. A THEORY-LIMITED RV-YT1 label carries the
  reason "yt" first when some accepted point passes Test BAU's rule but not RV-YT1's; "near-miss" (Test BAU's "no other
  reason") is then dropped (referee r1 finding 8).""")
R("""- **Best R_lo** (per history; referee r1 finding 3): the largest R_lo among the accepted untuned hierarchical exact points
  (HIERARCHICAL and Delta <= 10) of L-II and L-II-U, and among the accepted exact points with y_t^PS <= 1 of L-II, L-II-U
  and L-II-Y.""",
  """- **Best R_pass** (per history; referee r1 finding 3, r2 finding 5): the largest R_pass = min(R_lo, 2 R_core_lo) over
  the accepted, non-DL2, HIERARCHICAL and untuned (Delta <= 10) exact points of the L-II union, and over those of them
  with y_t^PS <= 1. Such a point is a strict pass iff R_pass >= R_thr (Test BAU's pass rule: R_lo >= R_thr and
  R_core_lo >= R_thr/2), so R_pass says how close the search came to a strict pass.""")
R("""  the strict passes, the ranges of sin^2 theta, |w_L|, tan theta, mu_Phi/(kappa_L w_d) and y_t^PS, and the numbers of
  strict passes with sin^2 theta > 1/2, with y_t^PS <= 1, in each y_t^PS bin and at ceiling points (every exact point
  has y_t^PS <= sqrt(4 pi) by the chart ceiling); for V6-L also the ranges of |vt|, of arg vt and of the window fraction
  over the strict passes (Test BAU's report, as for its V6; referee r1 finding 6). For every card and history: the range
  of sin^2 theta over the accepted points, the largest |vt| of the exact points, and the two best R_lo values above.""",
  """  the strict passes, the ranges of sin^2 theta, |w_L|, tan theta, mu_Phi/(kappa_L w_d) and y_t^PS, and the numbers of
  strict passes with sin^2 theta > 1/2, with y_t^PS <= 1, in each y_t^PS bin, at ceiling points, with Delta <= 5 and
  with Delta > 9 (every exact point has y_t^PS <= sqrt(4 pi) by the chart ceiling); for V6-L also the ranges of |vt|,
  of arg vt and of the window fraction over the strict passes (Test BAU's report, as for its V6; referee r1 finding 6).
  For every card and history: the range of sin^2 theta over the accepted points, the largest |vt| of the exact points,
  and the card's own two best R_pass values.""")
R("""- **Verdict line:** "Test BAU-L: doublet content (cone) <label> under <parity> ; L-II (X-parity P, with L-II-U)
  <label>[ (MARGINAL)][ EW-DOMINATED][ CEILING] [H1 <label>, H2 <label>] ; L-II+ (X-parity P o Z2^L) <label>[flags]
  [H1 <label>, H2 <label>] ; strict ranges L-II H1 m1 [a, b] meV Sigma [c, d] meV mbb [e, f] meV sin2 [g, h] y_t [i, j]
  tan [k, l], H2 [...] ; RV-YT1 (L-II-Y + y_t <= 1 points) <label> [H1, H2] ; RV-HIER10 <label>, RV-TUNE100 <label>,
  RV-SEQ <label> ; best R_lo untuned hierarchical H1 <x> H2 <y>, y_t <= 1 H1 <x> H2 <y> ; V3-L <label>[flags] [H1, H2] ;
  V4-L (IO) <label>[flags] [H1, H2] ; V-capG <label>[flags] [H1, H2] ; option 1 (Test M content) V6-L <label>[flags]
  [H1, H2] ; F-L: {counts}" ("H<n> none" where a history has no strict pass; "-" for a missing R_lo). A failed control
  gives "Test BAU-L: BROKEN", a failed job "Test BAU-L: INCOMPLETE (...)"; if card F-L raises, "; card F-L FAILED" is
  appended.""",
  """- **Verdict line:** "Test BAU-L: doublet content (cone) <label>[flags] under <parity> ; L-II (X-parity P, with L-II-U
  and L-II-Y) <label>[ (MARGINAL)][ EW-DOMINATED][ CEILING][ TUNE-EDGE] [H1 <label>, H2 <label>] ; L-II+ (X-parity
  P o Z2^L) <label>[flags] [H1 <label>, H2 <label>] ; strict ranges L-II H1 m1 [a, b] meV Sigma [c, d] meV mbb [e, f] meV
  sin2 [g, h] y_t [i, j] tan [k, l] Delta [m, n] (Delta <= 5: <count> of <n_strict>), H2 [...] ; strict ranges L-II+
  H1 [...], H2 [...] ; RV-YT1 (y_t <= 1 points of the L-II union) <label> [H1, H2] ; RV-HIER10 <label>, RV-TUNE100
  <label>, RV-SEQ <label> ; best R_pass (hierarchical untuned, L-II union) H1 <x> H2 <y>, y_t <= 1 H1 <x> H2 <y> ; V3-L
  (+ L-II union) <label>[flags] [H1, H2] ; V4-L (IO) <label>[flags] [H1, H2] ; V-capG (+ L-II union) <label>[flags]
  [H1, H2] ; option 1 (Test M content) V6-L (+ L-II union + L-II+) <label>[flags] [H1, H2] ; F-L: {counts}" ("H<n>
  none" where a history has no strict pass; "-" for a missing R_pass). A failed control gives "Test BAU-L: BROKEN", a
  failed job "Test BAU-L: INCOMPLETE (...)"; if card F-L raises, "; card F-L FAILED" is appended.""")

# ------------------------------------------------------------------------------------------------------------ 4
R("""  derived constants of sec. 0.4 against their definitions (w_d, vt_EW, the RV-YT1 threshold in sin^2 and in |vt| (the
  L-II-Y ceiling), the V-capG cap, m_t(m_R), the sin^2 of the ceiling, vt_ceil and its log10, the L-II-U edge factor
  24.75) to 1e-12 relative; the 256 scan seeds of sec. 2 distinct and, with the calibration offsets + 7, disjoint from
  every scan seed Test BAU, BAU-E, BAU-S and BAU-D can have used; the control seeds disjoint from theirs.""",
  """  derived constants of sec. 0.4 against their definitions (w_d, vt_EW, the RV-YT1 threshold in sin^2 and in |vt| (the
  L-II-Y ceiling), the V-capG cap, m_t(m_R), the sin^2 of the ceiling, vt_ceil and its log10, the L-II-U edge factor
  24.75, the CEILING thresholds sin^2 0.9473861956 and 0.8849272553 and y_t^PS 1.352364, the TUNE-EDGE threshold 9
  and the Delta count threshold 5) to 1e-12 relative; the 256 scan seeds of sec. 2 distinct and, with the calibration
  offsets + 7, disjoint from every scan seed Test BAU, BAU-E, BAU-S and BAU-D can have used; the control seeds of rule 4
  (C1-C4, C1 (d) (iii), the synthetic texture and u_vt) disjoint from theirs.""")
R("""      imaginary gammas) with J^2 = +1, [J, Gamma] = 0 and [J, P_total] = 0; recorded: the spacetime factor
      (g1 g2 g3) Gamma_base = i g0 and the fibre-only lift (g6 g7 g8)^2 = +1.""",
  """      imaginary gammas) with J^2 = +1, [J, Gamma] = 0 and [J, P_total] = 0, and i P_total anticommuting with J (the
      J-compatible lift is unique up to sign; referee r2 finding 7); recorded: the spacetime factor
      (g1 g2 g3) Gamma_base = i g0 and the fibre-only lift (g6 g7 g8)^2 = +1.""")
R("""  - (a) The sixteen jobs at sizes (8, 2, 2, 2, 1) on the synthetic texture of rule 4, through the job runner of
    baul_common.py in the worker pool, then the labels, the verdict line and card F-L (synthetic texture and u_vt): no""",
  """  - (a) The sixteen jobs at sizes (8, 2, 2, 2, 1) on the synthetic texture of rule 4, through the job runner of
    baul_common.py in the worker pool, then the labels (the own, union and pooled ones), the verdict line and card F-L
    (synthetic texture and u_vt): no""")
R("""  - (b) The label logic on hand-made exact records (referee r1 finding 14; 17 cases): EW-DOMINATED true (every strict
    sin^2 theta > 1/2) and false (a mixed PASS); CEILING true and false; MARGINAL over two PASS histories (both
    marginal: true; one not: false); RV-YT1 with passes only at y_t^PS > 1 (THEORY-LIMITED, "yt" first, no
    "near-miss") and with a pass at y_t^PS <= 1 (PASS); the L-II union (a strict pass only in L-II-U makes it PASS;
    FAIL and EMPTY components give FAIL); the RV-YT1 union (a strict pass of L-II-Y makes it PASS; passes only at
    y_t^PS > 1 give THEORY-LIMITED with "yt" first); the doublet-content label and its parity (P, P o Z2^L, both); the
    F-L counts with a non-reproduced and a not-evaluated row; V6-L's strict record (|vt| and arg vt, no signed vt).""",
  """  - (b) The label logic on hand-made exact records (referee r1 finding 14, r2 findings 1-3, 5 and 8; 24 cases):
    EW-DOMINATED true (every strict sin^2 theta > 1/2) and false (a mixed PASS); CEILING true and false; TUNE-EDGE true
    (every strict Delta > 9) and false, and the count of strict passes with Delta <= 5; MARGINAL over two PASS histories
    (both marginal: true; one not: false); RV-YT1 with passes only at y_t^PS > 1 (THEORY-LIMITED, "yt" first, no
    "near-miss") and with a pass at y_t^PS <= 1 (PASS); the L-II union (a strict pass only in L-II-U makes it PASS; a
    strict pass only in L-II-Y makes it and RV-YT1 PASS; FAIL and EMPTY components give FAIL); RV-YT1 of the union
    (passes only at y_t^PS > 1 give THEORY-LIMITED with "yt" first); the pooled labels (V3-L's PASS through the L-II
    union with its own label recorded; V6-L's PASS through L-II+ alone); the doublet-content label, its parity (P,
    P o Z2^L, both) and its flags (the giving card's; under both, the common ones); best R_pass (min(R_lo, 2 R_core_lo);
    DL2, TUNED and non-hierarchical points excluded); the F-L counts with a non-reproduced and a not-evaluated row;
    V6-L's strict record (|vt| and arg vt, no signed vt).""")

# ------------------------------------------------------------------------------------------------------------ 6
R("""  about mu_Phi. Every pass has y_t^PS(m_R) <= sqrt(4 pi) by the ceiling. A CEILING PASS rests on points with
  |vt| >= 0.9 vt_ceil (y_t^PS >= 1.35): the bidoublet top Yukawa then has a one-loop Landau pole below the cutoff
  (indicatively for y_t^PS(m_R) >~ 1.9-2.35 below 1.35e15 GeV, and for >~ 1.2-1.5 below Mbar_Pl, sec. 1.4), and the
  trilinear must be a few kappa_L w_d (tan theta/sqrt2 >= 1.96 there, 5.4 at the ceiling, sec. 1.3); such a PASS does
  not support option 1, for which RV-YT1 is the relevant label. If RV-YT1 removes every strict pass, the strict passes""",
  """  about mu_Phi. Every pass has y_t^PS(m_R) <= sqrt(4 pi) by the ceiling. A CEILING PASS rests on points with
  |vt| >= 0.9 vt_ceil (y_t^PS >= 1.35): the bidoublet top Yukawa then has a one-loop Landau pole below Mbar_Pl for
  y_t^PS(m_R) >~ 1.2-1.5, and below Lambda = 1.35e15 GeV for y_t^PS(m_R) >~ 1.9-2.35 (indicative, sec. 1.4; see the
  y_t^PS bins; referee r2 finding 4), and the trilinear must be a few kappa_L w_d (tan theta/sqrt2 >= 1.96 there, 5.4
  at the ceiling, sec. 1.3); such a PASS does not support option 1, for which RV-YT1 is the relevant label. A
  TUNE-EDGE PASS rests on points at the tuning tolerance: at every strict pass the type-I and type-II terms cancel to
  about 10 % in the sigma_1 direction (Delta > 9); the number of strict passes with Delta <= 5 says whether any pass
  has a margin (referee r2 finding 3). If RV-YT1 removes every strict pass, the strict passes""")
R("""  diagnostic applies to FINE-TUNED-ONLY; the untuned sub-scan L-II-U (every point untuned) is part of L-II's union, so
  the label means that neither scan found an untuned hierarchical pass, and the best untuned hierarchical R_lo says how
  far they came. A search outcome, not a certificate (referee r1 finding 3).""",
  """  diagnostic applies to FINE-TUNED-ONLY; the sub-scans L-II-U (every point untuned) and L-II-Y are part of L-II's
  union, so the label means that no scan found an untuned hierarchical pass, and the best R_pass (sec. 3) says how
  close they came. A search outcome, not a certificate (referee r1 finding 3).""")
R("""- **V-capG.** A label different from L-II's says the doublet result depends on the ceiling, which the doublet content does
  not fix; the doubled cap's upper region is at the edge of the dimension-five description (sec. 1.4).
- **V3-L, V4-L.** As Test BAU's V3 and V4: the oscillation angles and the ordering.""",
  """- **V-capG.** Its label is pooled with the L-II union, so it is never worse; a better label says the doublet result
  depends on the heavy-mass cap, which the doublet content does not fix; the doubled cap's upper region is at the edge of
  the dimension-five description (sec. 1.4).
- **V3-L.** Pooled with the L-II union: a better label says the oscillation angles matter (as Test BAU's V3).
- **V4-L.** The ordering (as Test BAU's V4), with its own label: without sub-scans the TUNED search bias that L-II-U
  removes for L-II remains, so a FINE-TUNED-ONLY V4-L is not certified (referee r2 finding 2).""")
R("""  renormalisable level (sec. 1.3), so V6-L is option 1's card; L-II covers option 1 only with kappa_T = 0 declared. Its
  label is printed as "option 1 (Test M content)" and does not enter the doublet-content label. The phase window closes
  near the ceiling (sec. 2), so complex phases are reachable mainly at small |vt| and V6-L near the ceiling is almost
  L-II: a V6-L PASS whose strict passes lie near the ceiling says little beyond L-II. The EW-DOMINATED and CEILING
  readings above apply to option 1 in full.""",
  """  renormalisable level (sec. 1.3), so V6-L is option 1's card; L-II covers option 1 only with kappa_T = 0 declared. Its
  label is pooled with the L-II union and L-II+ (sec. 2), so it is never worse than the doublet-content label; a better
  label says that the pass needs the complex phase that option 1's triplet content supplies. It is printed as "option 1
  (Test M content)" and does not enter the doublet-content label. The phase window closes near the ceiling (sec. 2), so
  complex phases are reachable mainly at small |vt| and V6-L near the ceiling is almost L-II; the strict records carry
  their source card, so a V6-L PASS that rests only on L-II or L-II+ points says nothing beyond the doublet content.
  The EW-DOMINATED, CEILING and TUNE-EDGE readings above apply to option 1 in full.""")

# ------------------------------------------------------------------------------------------------------------ 7
R("""  vertex wrapper, the per-point quantities), the run-time overrides and their restore, the job runner, the labels
  (RV-YT1, the unions, the doublet-content label, EW-DOMINATED, CEILING), the verdict line and card F-L.""",
  """  vertex wrapper, the per-point quantities), the run-time overrides and their restore, the job runner, the labels
  (RV-YT1, the L-II union, the pooled labels, the doublet-content label, EW-DOMINATED, CEILING, TUNE-EDGE, best
  R_pass), the verdict line and card F-L.""")
R("""  its "doublet" record); "verdict" (per card, 'L-II union' with its strict passes under "strict_records", 'doublet
  content', 'bests'); "card_FL" (rows with the flags strict_L, passes_L, passes_yt1, and counts); "constants";
  "verdict_line". Test S reads set (a) from it: the strict passes of 'L-II|H1' and 'L-II|H2' and the F-L rows with
  strict_L (L-II-U's strict passes are under 'L-II-U|H1' and 'L-II-U|H2', and the union's under "strict_records").""",
  """  its "doublet" record); "verdict" (every card's own labels, with its strict passes under "strict_records"; 'L-II
  union', 'V3-L pooled', 'V-capG pooled' and 'V6-L pooled', with their components' own labels under "components" and
  their strict passes, each with its source card, under "strict_records"; 'doublet content' with its flags; 'bests');
  "card_FL" (rows with the flags strict_L, passes_L, passes_yt1, and counts); "constants"; "verdict_line". Test S reads
  its set (a) from verdict['L-II union']['strict_records'] (the strict passes of L-II, L-II-U and L-II-Y, each with its
  card) and verdict['L-II+']['strict_records'], and from the F-L rows with strict_L.""")

R("""- Budget (estimates, not rules; NOTES/build_report.txt secs. 6, 8 and 9): controls ~15-20 min (dry
  run 4, with other sessions loading the CPU: 1192 s, of which tables 301 s and C5 846 s for sixteen tiny jobs); the run""",
  """- Budget (estimates, not rules; NOTES/build_report.txt secs. 6, 8, 9 and 10): controls ~13-20 min (dry runs 4 and 5:
  1192 s with other sessions loading the CPU and 746 s with less load; C5's sixteen tiny jobs 846 s and 414 s); the run""")

for old, new in REPL:
    n = s.count(old)
    assert n == 1, (n, old[:140])
    s = s.replace(old, new)

assert s.count(MARK) == 1 and s.rstrip('\n').endswith(MARK)
s.encode('ascii')
long_lines = [(k + 1, len(x)) for k, x in enumerate(s.split('\n')) if len(x) > 122 and not x.startswith('|')]
DST.write_bytes(s.encode('ascii'))
print('written', DST, len(s), 'chars', s.count('\n'), 'lines; non-table lines over 122:', long_lines)
