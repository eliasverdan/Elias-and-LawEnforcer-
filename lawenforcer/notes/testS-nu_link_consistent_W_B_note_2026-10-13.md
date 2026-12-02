# Test S-nu: Test S's W_B criterion on heavy spectra whose leptogenesis is computed at their own link W_R mass -- protocol (13 October 2026)

*Written by the builder from the scoping note SR/notes/test_s_nu_2026-10-13/SCOPING.md (secs. 1.2 and 2), after Test S
(SR/RESULTS_2026-09-30_testS_superselected_D5.md, frozen 837e4481..., run 30 Sep: MARGINAL) and Test BAU-L
(SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md, frozen 9d02702f..., run 30 Sep: PASS under both X-parities);
the builder's draft is NOTES/protocol_draft_v1.txt. Decisions are marked [decision Dn]; NOTES/build_report.txt lists them
with their alternatives and costs. The orchestrator applied them on the author's instruction ("freeze and run it"): the
builder's proposals throughout, except that D12 makes the cell-consistent passes and the converged fixed points decide
together (the builder's recommendation), the fixed-point search is extended (sec. 2.6), D11 is refined (sec. 3.2) and
the recorded variant H2-FIXED is added (sec. 2.7); the priors (sec. 5) are the orchestrator's. Draft v2
(NOTES/protocol_draft_v2.txt) went to a referee (NOTES/referee_report.txt: freeze after fixes); its findings M1-M4,
S1-S8 and N6-N8 are adopted here (dispositions in NOTES/referee_disposition.txt). Frozen at the prefix sha256 recorded below the marker and in
tsn_common.EXPECTED_SHA. Everything above the
marker line at the end is frozen at the freeze; results are appended below it, verdict first, deviations recorded there.
SR = spectral_route_2026-09/, NOTES = SR/notes/test_s_nu_2026-10-13/.*

## 0. Question, status and rules

### 0.1 The question

- **Why Test S is undecided.** Test S's label A (MARGINAL) rests only on entries with r = m_WR(L1)/m_R < 1, whose
  leptogenesis Test BAU-L computed at M_WR = m_R = 4.5179895474961920e13 GeV, a W_R mass the spectral link does not give
  them (Test S secs. 1.1, 1.6 (iv): on the cone the leptogenesis input M_WR = m_R is inadmissible for r < 1; the 28 entries
  with r >= 1 have sigma <= 0.557 < sigma_lo by the pre-run bound).
- **Q.** Is there a cone (doublet-content) heavy spectrum that passes T0 leptogenesis strictly under Test BAU-L's rules when
  the leptogenesis is computed at its own link W_R mass M_WR = sqrt(sum M^2/8), and what is its sigma?
- **The test.** A grid of W_R masses M_WR,k. At each, Test BAU-L's four cone cards (L-II, L-II-U, L-II-Y under the
  X-parity P; L-II+ under P o Z2^L) run in both histories with Test BAU-L's rules, sizes, seeds and pass predicate, and
  with every M_WR-dependent input re-derived at M_WR,k. A strict pass found at M_WR,k is cell-consistent if its own
  sqrt(sum M^2/8) lies in the grid cell of M_WR,k. Every strict pass is also followed, by exact re-evaluation of its chart
  point, to a W_R mass M* at which its leptogenesis W_R mass and its link mass agree (a converged fixed point). The sigma
  of either is Test S's, evaluated with Test S's frozen machinery at the W_R mass of its leptogenesis (M_WR,k or M*).
  Test S's label rule on the L1-consistent set, the cell-consistent passes and the converged strict fixed points
  together, decides.
- **What the run can decide (fact (v), sec. 1.6).** At a grid point M_k the sigma of an L1-consistent entry is fixed up to
  a factor of at most 4.7 by x_k = mu_*(M_k)/M_k alone, whatever the spectrum. Computed before the run on Test S's frozen
  chain:
  - at M_WR = m_R every L1-consistent strict pass has sigma <= 0.515 < sigma_lo;
  - at M_WR <= 1.85e13 GeV (grid points 4-7) every L1-consistent entry has sigma > 4.448 > sigma_hi;
  - between them the band straddles: (0.35, 1.21] at 3.61e13 GeV, (0.81, 2.82] at 2.89e13 GeV, (1.90, 6.60] at
    2.31e13 GeV (strict passes).
  So the label is decided by where L1-consistent strict passes exist. FAIL needs every consistent pass at the top of the
  grid (cells of grid points 0-1, fixed points at M* >= 3.33e13 GeV) with sigma <= sigma_lo; a cell-consistent pass at
  2.89e13 GeV or below gives at least MARGINAL and one at 1.85e13 GeV or below OVERLAP; a converged strict fixed point is
  at or above sigma_hi whenever M* <= 2.41e13 GeV and at or below sigma_lo whenever M* >= 4.11e13 GeV (sec. 1.6). The
  leptogenesis scan at the grid points and the search that follows its passes, not the sigma arithmetic, are what the run
  measures.

### 0.2 Not blind

- **The author** designed the question after Test S's results, which publish the spectra nearest the threshold: the five
  entries with sigma >= 1 (all X-parity P, history H2, at Test BAU-L's chart ceiling y_t^PS = sqrt(4 pi)) have
  M = (4e4-1e9, 3.0e12, 8.0e13-8.2e13) GeV, m_WR(L1) = 2.83e13-2.90e13 GeV, sigma 1.01-1.11 and r = 0.63-0.64; the
  P o Z2^L entries have M_3 >= 1.04e14 GeV and sigma <= 0.40. The scoping's prior was FAIL 40 %, MARGINAL 35 %,
  OVERLAP 25 %.
- **The builder** read: the scoping note; Test S's protocol and results; Test BAU-L's protocol and results; Test BAU's
  protocol secs. 0.4-1.9; the code of bau_common.py, bau_run.py, baul_common.py, baul_run.py, tss_common.py, tss_run.py,
  tss_controls.py, bau_edge_common.py (the rebinding pattern), dip_common.py (the running of the inputs) and pt_engine.py
  (its RGE helpers); Test TT's protocol (the latest freeze practice). Records read: the structure (keys) of Test BAU-L run
  1's record (results/baul_run_run1.json) and its published strict counts per job; the per-job seconds of Test BAU-L run
  1 from the job header lines of its log (for the budget); the structure of Test S run 1's record and controls record;
  Test BAU-L's synthetic dry record notes/test_bau_l_2026-09-30/dry/baul_run_run5.json (synthetic texture; one synthetic
  spectrum printed).
- **Computed by the builder before the freeze** (NOTES/builder_scratch/, logs kept; the build report lists every run):
  1. grid_inputs.py: the M_WR-dependent inputs at the grid points with DIP's own running (inputs only; it also showed
     that DIP's derivation at m_R reproduces Test BAU's frozen inputs bit for bit);
  2. grid_band.py: mu_*(M_k) at the eight grid points with Test S's frozen primary chain, and the spectrum-independent
     sigma band of L1-consistent entries per grid point (fact (v)). No spectrum of any scan enters; it is the analogue of
     Test S's fact (iv), computed from its chain at other W_R masses;
  3. while reading the band the builder noted that a spectrum like Test S's near-threshold entries would be
     L1-consistent at grid point 2 (2.89e13 GeV) with sigma about 1.06, if it were a strict pass with its leptogenesis
     computed there. This restates Test S's own recorded sigma (1.01-1.11 at m_WR(L1) = 2.83e13-2.90e13 GeV); no
     leptogenesis was computed at that W_R mass;
  4. the builder's inference, not computed [I]: at the chart ceiling the type-II term (vt/w) M_R^* grows as 1/w^2 as w
     falls, so the heavy masses of the ceiling family may scale roughly with w, keeping r near Test S's 0.63 at every grid
     point (never L1-consistent); type-I-dominated spectra (M_3 near 1e14 GeV whatever w is) are L1-consistent near the top
     of the grid, where sigma < sigma_hi; whether intermediate spectra pass strictly at grid points 2 and below is what the
     run decides (the referee notes that at a fixed chart coordinate a type-II-dominated spectrum scales as w^(1+u_vt),
     so as w^2 at the ceiling: sec. 2.6);
  5. development runs: tsn_controls.py (TSN_DRY=1), which reproduces Test S run 1's recorded sigma values (R2: the 49
     set-(a) rows at L1 and the 28 label-B rows at m_R, all recorded in Test S's record) and checks the grid inputs and
     fact (v) (R3); tsn_run.py (TSN_DRY=1 TSN_SYNTH=1): Test BAU-L's synthetic texture at tiny sizes, Test S's synthetic
     pins, R0 against Test BAU-L's synthetic dry record; full synthetic grids and runs forcing the EMPTY, R0-failure and
     INCOMPLETE branches and the 'link' cap (the build report lists them). On the synthetic texture a quarter to a half of
     the strict passes sit at the cap (M_3 = cap_k to 1e-6), which with K_A7 = 8 and the primary cap would put them at
     r >= 1.46, outside every cell; this synthetic observation (no T0 quantity) led to the fixed-point iteration of
     sec. 2.6. The builder read the synthetic runs' labels and spectra (Test BAU-L's synthetic texture and Test S's
     synthetic pins: not physics);
  6. guard tests (no output files).
- **The orchestrator** (who applied the decisions and wrote the priors) read the scoping note, the builder's draft and
  build report, the controls and synthetic dry-run logs (their verdict lines and, in synthetic dry runs 7 and 9, the
  fixed-point iterates: synthetic chart points whose r = m_L1/M stayed at 0.3-0.5 while M fell by three decades), the
  referee's report, and Test S's and Test BAU-L's published results. It inferred, without computing, that at the chart
  ceiling (vt proportional to 1/w) a type-II-dominated heavy spectrum scales as w^2, so that its fixed point repels the
  map step; this led to the secant, the bracket and the mirror point of sec. 2.6 and to the refinement of D11
  (sec. 3.2). After the referee it added the flat step, the map fallback, the downward sweep and the backtrack of
  sec. 2.6, tested on toy maps only (session scratchpad, no physics: power laws, a type-I floor plus a type-II part,
  existence windows and near-linear maps, 2500 maps per family: no family misses an in-range root, and no false fixed
  point), and recomputed the fixed-point thresholds of sec. 1.6 on Test S's chain (NOTES/builder_scratch/fp_thresholds.py,
  spectrum-independent). It saw no T0 quantity at a W_R mass other than m_R. Its dry runs of the final code are listed in
  the freeze record.
- **Control R1 (d)** builds a T0-P(real) card at every grid point inside the rebinding and evaluates its light-neutrino
  construction and vt chart at one chart point (u = 0.37 in every coordinate): no heavy mass, no leptogenesis; nothing
  printed but pass or fail.
- **The referee** read the drafts, the build report, the scoping note, the scripts, the controls logs and synthetic dry
  run 9 (with its fixed-point step traces), Test S's protocol and results, Test BAU-L's results and Test BAU secs.
  1.7-1.9; it computed toy-map tests of the search and x(M) on Test S's chain at non-grid W_R masses
  (spectrum-independent): no T0 quantity at any W_R mass, no record of Test BAU-L run 1 (referee report, last section).
- **Not computed before the freeze:** any T0 leptogenesis at a W_R mass other than m_R; any sigma for a spectrum that such
  a scan would produce; stage R0 at real sizes (it is the first stage of the run).

### 0.3 Premises (declared; inherited, not re-tested)

- **Test S** (frozen 837e4481...): the declared setting (its sec. 0.3: M^4 x L(3,1), W_B, the bulk density, no
  brane-localised X terms); its frozen numbers chat4 = 1/2, K_A7 = 8, t_K = 0.632944031532, DELTA_MS = 3/(12 pi),
  sigma_hi = 2.0408163265, sigma_lo = 0.5917159763; its scale chain (MS-bar matching, two loops) and evaluate_entry; its
  label rule (sec. 3.1 there, thresholds inclusive); its S1 structural conditions, certified in its controls run 1 and
  spectrum-independent (its sec. 1.5: they hold for every spectrum with sigma >= sigma_hi); its P_U card (held in its
  run 1). [decision D7: S1 and the card are read from Test S's records, not recomputed.]
- **Test BAU-L** (frozen 9d02702f...): the minimal doublet content; the two X-parity declarations (L-II: P, vt < 0;
  L-II+: P o Z2^L, vt > 0); the cone cards L-II, L-II-U, L-II-Y, L-II+; the EFT vertex f = 1; the charts and ceilings;
  sizes, seeds, the strict pass predicate (Test BAU's), the job runner. [decision D8: card F-L (a determination on
  Test BAU's recorded points at m_R) and the variants V3-L, V4-L, V-capG, V6-L are not run.]
- **Test BAU** (frozen 08e76264...): the single-scale convention (every leptogenesis quantity at the W_R mass), the
  histories H1 and H2 (H2's T_RH scaled with M_WR, decision D2), the tail rule, the staging, the neglected effects and
  their factor-3 margin.
- **The link L1** (Test S sec. 1.3(a)): sum_i (M_Ni/M_WR)^2 = 8, applied to the physical masses at the W_R mass.

### 0.4 Pins

| item | sha256 |
|---|---|
| Test BAU protocol prefix (recomputed from SR/RESULTS_2026-09-29_testBAU_baryogenesis.md) | 2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63 |
| Test BAU-L protocol prefix (recomputed) | 1ac71075bad30068f79052ccf57fb20816e229fb743f3dc32881ce1a071df50f |
| Test S protocol prefix (recomputed) | dcc2a728550243b07841246c53ef789eca727adfbaea9d8612c15aad2f766d71 |
| SR/scripts/bau_common.py (imported) | 06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da |
| SR/scripts/bau_run.py (imported) | ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621 |
| SR/scripts/baul_common.py (imported) | 80d0ef4b8d426307029fb7673db501b7bf598e93229855f8bc9d6cdfd7984515 |
| SR/scripts/tss_common.py (imported) | 5d07f39107b063e9c6045d82a87764d05fe60f13e03016061c80d537580a1164 |
| SR/scripts/dip_common.py (imported by R3 and the fixed-point search) | b14b37baaaad80f80e40e84634212b9e0b5f73d5b236625d4d46ba33240cdc43 |
| SR/scripts/pt_engine.py (imported by dip_common) | 726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777 |
| SR/scripts/bau_controls.py, baul_run.py, baul_controls.py, tss_run.py, tss_controls.py (recorded) | ea33a0ea..., 506ed950..., ed961544..., 5a11450e..., 042e092f... (full values in tsn_common.py) |
| SR/results/baul_run_run1.json (R0 reference) | eff19d797afe2f31aa589b1386aff42931c832a7a070ccf1f13b97af9088e467 |
| SR/results/tss_run_run1.json (R2; the P_U card) | 099abaa3d12617c619dc624371d63eaf2770c0bcac2491294e943219f6135376 |
| SR/results/tss_controls_run1.json (S1) | e6d0ad565a14ced8d183490b47396f375b100c000e2ae7f383876fc03229ae9b |
| SR/results/dip_run.json (Test BAU's K0) | 78a64d1a6f8032e622e37e7a761008012063d4d6755d7c74e74a76639d9c1da4 |
| SR/notes/test_bau_l_2026-09-30/dry/baul_run_run5.json (R0 in synthetic development runs: written by the frozen baul_run.py 506ed950... and by baul_common.py 2f233369..., which is the frozen file with its EXPECTED_L_SHA line reset to 'TO_BE_FROZEN') | 30122b6d4028b49cb0bfcf715c3f0c02192ecc4c8f0e8e1479625b64f96ca919 |

### 0.5 Rules

1. **Freeze.** The prefix is the raw bytes of this file up to and including the marker line that ends the frozen text;
   the marker occurs once. Every script recomputes the sha256 and aborts unless it equals EXPECTED_SHA in
   SR/scripts/tsn_common.py; with EXPECTED_SHA = 'TO_BE_FROZEN' every real run is refused before any file is written. At
   the freeze, after the final edit of this text, one dry tsn_controls run confirms that the marker occurs once and prints
   the prefix sha256, which is then set as EXPECTED_SHA (and PROTOCOL set to this file's final path).
2. **Runtime and logs.** Codex CPython 3.12.14 with SR/scripts/_deps (numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0; sympy
   1.14.0 for dip_common), BLAS threads 1, PYTHONIOENCODING=utf-8; ASCII logs; one log per script and run,
   SR/results/tsn_<name>_runN_output.txt, never overwritten (failed runs are kept); records tsn_<name>.json and
   tsn_<name>_runN.json; the run's per-job checkpoint SR/results/tsn_run_runN_checkpoint.jsonl (every exact point; its
   sha256 is recorded). Every script prints its own sha256 and that of tsn_common.py.
3. **Order.** tsn_controls.py --run N, then tsn_run.py --run N, which aborts unless tsn_controls.json of the same run,
   prefix and mode records every control of sec. 4 passing. Stage R0 is the first stage of the run.
4. **INCONCLUSIVE, INCOMPLETE, INVALID.** A failed control (sec. 4), a pin that differs at the start of the run, or a
   failed R0 (a mismatch, or a job of stage R0 that fails or does not restore its state) gives "Test S-nu: INCONCLUSIVE
   (controls: ...)"; after an R0 failure nothing else runs. A job of the grid stage that fails, or whose worker does not
   restore its state, gives "Test S-nu: INCOMPLETE (...)" and no label (a failed job of the recorded variant H2-FIXED is
   recorded only). The fixed-point search is part of the decisive stage (sec. 2.6): its crash, or a search worker that
   does not restore its state, gives "Test S-nu: INCOMPLETE (...)" as well. An evaluation of the search that raises or
   returns non-finite heavy masses ends that chart point's search with status 'error'; any such error turns a decisive
   label FAIL, EMPTY or MARGINAL into "INCONCLUSIVE (search errors)" ("INCONCLUSIVE (grid short; search errors)" with
   sec. 3.2), the computed label recorded; OVERLAP and FULL stand. A crash of the script is INVALID; its log is kept.
5. **Fixed after the freeze:** the grid, the cells, the inputs, the tolerances, the seeds, the sizes, the rules and the
   workload. A slower run is not cut.
6. **Development guards.** TSN_DRY=1: the prefix is reported, not enforced; outputs only in NOTES/dry/; a real run writes
   only into SR/results. tsn_run.py refuses TSN_DRY without TSN_SYNTH and TSN_SYNTH without TSN_DRY. The synthetic run
   uses Test BAU-L's synthetic texture (Haar V_L of seed 20260930960 + 50, D = (2e-3, 1, 60) GeV, D scaled by the grid
   point's Dirac-mass ratios, exactly 1 at grid point 0) at Test BAU-L's tiny sizes (8, 2, 2, 2, 1), compares grid point
   0 with Test BAU-L's synthetic dry record (stage R0's code path), and evaluates sigma with Test S's synthetic pins
   (chat4 0.61, t_K 0.71, K_A7 11) on Test S's chain, whose mu_*(M_k) is fact (v) (Test S's synthetic SM couplings would
   put the corner at 1.7e12 GeV and cap every grid point, leaving the uncapped path unexercised); it adds a coverage pass
   of the decisive stage with a relaxed predicate (accepted, R_hi > 0). Synthetic runs only: TSN_SYNTH_EMPTY=1 removes
   every strict pass before the decisive stage (the EMPTY branch); TSN_SYNTH_GRID restricts the grid (grid point 0 always
   runs); TSN_SYNTH_CAP_MODE exercises an alternative cap of D3; TSN_SYNTH_R0_FAIL=1 perturbs the R0 reference in memory
   (the R0-failure branch); TSN_SYNTH_JOB_FAIL=j makes job j raise in its worker (the INCOMPLETE branch);
   TSN_SYNTH_FP_ERROR=1 makes every evaluation of the first searched chart point raise (the search-error branch). So no T0
   leptogenesis at a new W_R mass and no physical sigma of a new spectrum exist before the freeze.
7. **Reporting.** The verdict under the frozen rules first; every label with the numbers it rests on; deviations below
   the marker.
8. **Implementation choices** (where this text is silent) are listed in tsn_common.py and printed at the top of every
   log.

## 1. Derivations and conventions (frozen)

### 1.1 The link as a fixed-point condition

- A heavy spectrum p = (M_1, M_2, M_3) produced by Test BAU-L's reconstruction at W_R mass M_WR depends on M_WR through
  the inputs of sec. 1.3. The link L1 asks that M_WR = m_L1(p) = sqrt(sum M_i^2/8). A scan over a grid of M_WR solves
  this fixed-point condition to the grid's resolution: a strict pass found at M_WR,k is L1-consistent if m_L1(p) lies in
  the cell of M_WR,k (sec. 1.2); the search of sec. 2.6 solves it exactly for the passes it follows.
- **Branch-admissible** (recorded, not decisive): m_L1(p) >= M_WR,k. With elementary gauge kinetic terms the cone admits
  M_WR <= m_WR(L1) (Test S sec. 1.6), so a leptogenesis at M_WR,k is admissible for such a spectrum, but M_WR,k is then
  not the link's value (a hand-chosen m_WR is the record's Habit B).
- **Lighter** (m_L1(p) below the cell of M_WR,k): the leptogenesis W_R mass lies above the link's; inadmissible on the
  cone, as Test S's r < 1 entries. Recorded with the cell where m_L1(p) falls.

### 1.2 The grid and its cells [decision D1]

- **Grid:** M_k = m_R x 1.25^-k, k = 0, ..., 7 (computed as 45179895474961.92 x 1.25 ** (-k) in double precision):

| k | M_k (GeV) | cell [lower, upper) (GeV) |
|---|---|---|
| 0 | 4.5179895474961920e13 (m_R, the reproduction point) | [4.041013e13, 5.051266e13) |
| 1 | 3.614391637996954e13 | [3.232810e13, 4.041013e13) |
| 2 | 2.891513310397563e13 | [2.586248e13, 3.232810e13) |
| 3 | 2.3132106483180504e13 | [2.068999e13, 2.586248e13) |
| 4 | 1.8505685186544402e13 | [1.655199e13, 2.068999e13) |
| 5 | 1.4804548149235523e13 | [1.324159e13, 1.655199e13) |
| 6 | 1.1843638519388418e13 | [1.059327e13, 1.324159e13) |
| 7 | 9.474910815510734e12 | [8.474618e12, 1.059327e13) |

- **Cells:** the edges are the geometric midpoints sqrt(M_(k-1) M_k) between neighbours; the top edge is m_R sqrt(1.25),
  the bottom edge M_7/sqrt(1.25). Cell k is [lower, upper): the lower edge belongs to the cell. A value at or above the
  top edge is ABOVE-GRID; below the bottom edge, BELOW-GRID.
- **Range.** The top is m_R. The next grid point up, 1.25 m_R = 5.65e13 GeV, lies above the MS-bar corner (4.727e13 GeV),
  so mu_* = corner there and x = 0.837: an L1-consistent entry there would have sigma <= 0.41 < sigma_lo (the bounds of
  sec. 1.6; Test S's fact (iv) is the same statement at m_R for its r >= 1 entries). Such grid points could turn EMPTY into
  FAIL and change no reading. The bottom (9.5e12 GeV) is three grid points below the last point where the band straddles
  (fact (v)): an L1-consistent pass anywhere at or below 1.85e13 GeV gives OVERLAP, so the lower grid points only need to
  establish whether consistent passes exist there. The resolution (ratio 1.25, cells +-11.8 % in m_L1) is the cells'
  tolerance on the fixed point (in the W_R mass of the exact fixed point it is +-0.112/|1 - a| in log M for heavy masses
  scaling as M^a: unbounded for near-linear chart points); the fixed-point search of sec. 2.6, which decides together
  with the cells, removes it for the passes whose search converges and follows passes whose link mass lies below the
  grid (sec. 3.2).

### 1.3 What depends on M_WR, and how each input is re-derived

The pinned files mention the rebound names on exactly these lines (control R1 (e) re-reads them); every reader at call
time is listed.

| name (module) | at m_R | at M_k | read at call time by (file line) |
|---|---|---|---|
| IN['mR'] (bau_common l.350) | m_R | M_k | l.1561 (eps_total's M_Delta argument: ignored by the f = 1 vertex); l.1618 (central M_Delta key); baul_common l.355 (install: M_DELTA = (IN['mR'],)) |
| IN['w'] (l.351) | w = 1.18155675e14 GeV | w_k = sqrt2 M_k/g_2(M_k) | l.1525 (vt chart), l.1543 (reconstruction, fast), l.1551 (heavy basis, fast), l.1600, l.1605 (reconstruction and heavy basis, exact), l.1607, l.1719 (recorded ratios) |
| IN['MD'] (l.355) | T0 Dirac masses at m_R | DIP's t0_dirac at M_k | l.1487 (Card) |
| IN['eta'] (l.354) | eta(m_R -> M_Z) | eta(M_k -> M_Z) | l.1522 (mhat = m_nu/eta at the W_R mass) |
| IN['cap'] (l.353) | f_max w | f_max w_k [D3] | l.1552 (fast acceptance), l.1606 (exact acceptance); baul_common l.359 (install) |
| M_WR (l.377) | m_R | M_k | l.773, 775 (gauge dilution for M_i > M_WR) |
| G_R (l.378) | sqrt2 m_R/w | sqrt2 M_k/w_k | l.777 (gauge dilution) |
| T_G (l.379) | m_R/13 | M_k/13 | l.382 (H1 at import; rebuilt) |
| HISTORIES (l.382-384) | H1 band (T_g/1.4, T_g, 1.4 T_g), T_c = T_g; H2 T_RH = 1e12 | H1 from M_k/13; H2 T_RH = 1e12 M_k/m_R [D2] | l.1485 (Card), l.1599 (exact evaluator) |
| TAIL_M (l.386) | m_R/3 | M_k/3 | l.1564 (fast), l.1623 (exact) |
| M_DELTA (l.380) | (m_R/3, m_R, 3 m_R) | (M_k,) via baul_common.install | l.1616 (one configuration with f = 1) |
| VT_HI (l.375) | log10(5e-10) | set by baul_common.install from VT_HI_L or VT_HI_Y | l.607, 615, 619, 631, 638 (charts) |
| W_BAU (baul_common l.46) | w | w_k | l.395 (w_L) |
| VT_EW (l.50) | 174^2/w | 174^2/w_k | l.391, 396 (sin^2 theta, EW edge) |
| MT_MR (l.51) | m_t(m_R) | m_t(M_k) = m_D3(M_k) | l.392 (y_t^PS) |
| SIN2_PERT, VT_CEIL, VT_HI_L (l.53-55) | the y_t^PS = sqrt(4 pi) ceiling at m_R | the same formula with m_t(M_k), w_k | l.350 (install), l.394, 397 (doublet record) |
| SIN2_YT1, VT_YT1, VT_HI_Y (l.56-58) | the y_t^PS = 1 threshold at m_R | the same formula at M_k | l.350, 397-399, 424 (RV-YT1) |
| CAP, CAP_G (l.65-66) | Test BAU's cap | cap_k (the job's cap argument) | l.359, 462-469 (job specs; the job's cap is passed explicitly) |
| CHART_CEIL (l.343) | (vt_ceil, vt_ceil, vt_yt1) | the grid point's | l.408 (annotate: the ceiling check), l.594 (log) |
| W_D (l.47) | sqrt2 w | sqrt2 w_k | not read in a job |

- **The running (DIP's own; [decision D4]).** At M_k: g_R(M_k) = g_2^SM(M_k), y_t(M_k), s(M_k) =
  exp(-(3/2) int y_t^2 dt/16 pi^2) and eta(M_k) = exp(-int gamma_W dt) to M_Z, all on DIP's two-loop SM trajectory
  (dip_common.SMTraj, parity root unchanged), m_t(M_k) = y_t(M_k) 246.22/sqrt2 and m_D = (r_u s m_t, r_c s m_t, m_t)
  (dip_common.t0_dirac), w_k = sqrt2 M_k/g_R(M_k) (carrier M2). At m_R this reproduces Test BAU's frozen inputs bit for
  bit (control R3). This keeps Test BAU's single-scale convention: T0 (M_nuD = M_u) is imposed at the W_R mass. In the
  scale chain of Test S the Pati-Salam scale is mu_* > M_k, and T0 would hold there; between M_k and mu_* the up-quark and
  neutrino Dirac Yukawas run apart (one-loop QCD minus the B-L term: about 1.2-1.6 % per e-fold of mu_*/M_k [E]), so the
  neutrino Dirac masses at M_k would be lower by about 0.1 % (k = 0) to about 4 % (k = 7), and type-I heavy masses lower
  by about twice that. Not included; a caveat on the cell assignment at the lowest grid points.
- **Inputs at the grid points** (typed in tsn_common.py, recomputed by R3; row 0 is Test BAU's IN):

| k | w_k (GeV) | g_R | m_t(M_k) (GeV) | eta | cap_k (GeV) | T_g (GeV) | H2 T_RH (GeV) | vt_ceil (GeV) |
|---|---|---|---|---|---|---|---|---|
| 0 | 1.181556750073e14 | 0.540761 | 79.823193 | 0.767442 | 1.876547e14 | 3.475377e12 | 1.0000e12 | 2.519469e-10 |
| 1 | 9.440214684487e13 | 0.541462 | 80.117607 | 0.767826 | 1.499294e14 | 2.780301e12 | 8.0000e11 | 3.153022e-10 |
| 2 | 7.542368106138e13 | 0.542166 | 80.414385 | 0.768218 | 1.197878e14 | 2.224241e12 | 6.4000e11 | 3.945898e-10 |
| 3 | 6.026041788101e13 | 0.542873 | 80.713566 | 0.768619 | 9.570554e13 | 1.779393e12 | 5.1200e11 | 4.938163e-10 |
| 4 | 4.814543419791e13 | 0.543582 | 81.015187 | 0.769029 | 7.646453e13 | 1.423514e12 | 4.0960e11 | 6.179962e-10 |
| 5 | 3.846596423548e13 | 0.544294 | 81.319287 | 0.769447 | 6.109161e13 | 1.138811e12 | 3.2768e11 | 7.734050e-10 |
| 6 | 3.073241429056e13 | 0.545009 | 81.625906 | 0.769875 | 4.880919e13 | 9.110491e11 | 2.6214e11 | 9.678964e-10 |
| 7 | 2.455360513829e13 | 0.545726 | 81.935084 | 0.770313 | 3.899601e13 | 7.288393e11 | 2.0972e11 | 1.211299e-09 |

- **H2 [decision D2].** Test BAU declared H2 as T_RH = 1e12 GeV < T_g (zero initial abundance needs the reheating
  below gauge decoupling). Here T_RH,k = 1e12 x M_k/m_R, which keeps T_RH/T_g = 0.2877 (Test BAU's ratio) at every grid
  point. Reasons: (i) H2's defining property, reheating below gauge decoupling, holds with the same margin at every grid
  point; (ii) the neglected W_R-mediated 2 -> 2 scatterings (Test BAU sec. 1.7, ~1.4e-39 (T/GeV)^3 H at m_R) are
  negligible on either choice: in H2 the plasma never exceeds T_RH, where the rate is 1.4e-3 x 1.25^k H scaled and
  1.4e-3 x 1.25^(4k) H fixed (0.05 H at k = 4) (the builder's draft evaluated it at T ~ M_2, above T_RH; corrected by the
  referee, S1); (iii) at m_R the factor is exactly 1 (R0 unaffected); (iv) Test BAU-E found the m_R result robust to T_RH
  within a factor 2 (triplet content); (v) the choice is a convention: H2 passes sit at the tail boundary z_start = 3, so
  scaling T_RH lowers their producing mass and CP asymmetry by M_k/m_R relative to Test BAU's T_RH = 1e12 GeV, which can
  only remove H2 passes at the lower grid points (a bias towards FAIL or EMPTY). Hence the recorded variant H2-FIXED
  (sec. 2.7: T_RH = 1e12 GeV at grid points 1-4, where 1e12 GeV <= T_g/1.4) and the flag D2-SENSITIVE.
- **H1** is defined by T_g = M_WR/13 and moves with it (band T_g/1.4, T_g, 1.4 T_g; T_c = T_g).
- **Cap [decision D3].** Test BAU's cap is f_max w (DIP B3); here cap_k = f_max w_k with f_max = 1.588199082971082
  held. cap_k/M_k = 4.12-4.15 > sqrt(8 x 1.25) = 3.16, so the cap never removes an L1-consistent spectrum (control R3).
  But a pass that the search pushes to the cap has r >= 1.46 and lies in no cell (in the synthetic runs a quarter to a
  half of the strict passes sit at the cap); the fixed-point search (sec. 2.6) follows such passes to their own link
  mass (a pass whose heavy masses grow faster than the cap lies above it at its map point; that evaluation still gives its
  link mass and the search returns below: sec. 2.6).
  Alternatives (Test BAU-L's cap kept at m_R for R0 in each): Test BAU-L's number 1.876547346944294e14 GeV at every
  grid point; the link value sqrt(8) M_k, which puts cap-pinned hierarchical passes at r close to 1, inside the cell,
  but leaves the cell's upper half (r between 1 and 1.118) unsearched at M_k; the cell top sqrt(10) M_k, which searches
  the whole cell but leaves cap-pinned passes just above it. Either link-based cap confines the search to spectra that
  can be L1-consistent and raises the power of a FAIL reading.

### 1.4 What does not depend on M_WR

- The kappa tables (bau_common.build_tables: table_row and omega_table read no M_WR-dependent name; control R1 (f)), the
  flavour regime boundaries (5e11, 5e8 GeV), m_* = 1.08e-12 GeV, the conversion 0.96e-2, eta_B, R_thr, TUNE, HIER,
  HIER_HEAVY, TAIL_Z, ZMAX_STAGE, the chart's lower edge 1e-14 GeV, the light-neutrino data and ranges, the sizes, the
  seeds and the pass predicate.
- **Seeds [decision D9].** Test BAU-L's scan seeds at every grid point (S_A = 20260930400000, S_B =
  20260930900000; rule 4 there). Stage R0 needs them; the searches at different grid points therefore share their Sobol
  designs and are correlated, not independent samples.

### 1.5 sigma [decision D5]

- Per entry p found at grid point k: tss_common.evaluate_entry(p, chain, corner, m_fixed = M_k, m_gen = M_k) with Test
  S's primary chain (MS-bar matching, two loops) and its corner, K_A7 = 8, t_K = 0.632944031532, chat4 = 1/2:
  sigma_p = mu_*(M_k)^2/(2 t_K^2 M_eff,p^2), M_eff,p^2 = sum M^4/sum M^2, r = m_L1(p)/M_k; capped at the corner as Test
  S does (never at these grid points: the MS-bar corner is 4.727e13 GeV > m_R). The W_R mass is the one at which the
  entry's leptogenesis was computed, so the leptogenesis and Test S use one W_R mass.
- A converged fixed point at M* (sec. 2.6): evaluate_entry(p(M*), chain, corner, m_fixed = m_gen = M*), the W_R mass of
  its leptogenesis, which is also its link mass to 0.2 %.
- Recorded: sigma at the entry's own m_L1 (Test S's label-A convention).

### 1.6 Fact (v): the band of an L1-consistent entry at each grid point (computed before the run, control R3)

- An L1-consistent entry at grid point k has 8 M_k^2/1.25 <= sum M^2 < 10 M_k^2. With M_eff^2 <= sum M^2, sigma >
  x_k^2/(20 t_K^2), x_k = mu_*(M_k)/M_k. With M_eff^2 >= sum M^2/3 (Cauchy-Schwarz), sigma <= x_k^2/(4.2667 t_K^2). For
  strict passes (HIERARCHICAL: at most the two heaviest states near-degenerate) M_eff^2 >= 0.45 sum M^2 (Test S sec. 1.6
  (iv)(d)), so sigma <= x_k^2/(5.76 t_K^2).

| k | M_k (GeV) | x_k = mu_*/M_k | sigma > | sigma <= (strict) | sigma <= (any) | reading |
|---|---|---|---|---|---|---|
| 0 | 4.518e13 | 1.090178665471 | 0.1483 | 0.5150 | 0.6953 | every consistent strict pass <= sigma_lo |
| 1 | 3.614e13 | 1.667654169403 | 0.3471 | 1.2052 | 1.6270 | straddles sigma_lo; never sigma_hi |
| 2 | 2.892e13 | 2.551052769868 | 0.8122 | 2.8202 | 3.8073 | always > sigma_lo; sigma_hi possible |
| 3 | 2.313e13 | 3.902454937829 | 1.9007 | 6.5997 | 8.9096 | almost always >= sigma_hi |
| 4 | 1.851e13 | 5.969819962220 | 4.4480 | 15.444 | 20.850 | every consistent entry >= sigma_hi |
| 5 | 1.480e13 | 9.132492705557 | 10.409 | 36.143 | 48.793 | every consistent entry >= sigma_hi |
| 6 | 1.184e13 | 13.970825940790 | 24.360 | 84.585 | 114.19 | every consistent entry >= sigma_hi |
| 7 | 9.475e12 | 21.372698821782 | 57.011 | 197.95 | 267.24 | every consistent entry >= sigma_hi |

- Consequences, fixed before the run: an L1-consistent strict pass at grid point 0 is never above sigma_lo; one at grid
  point 1 is never at or above sigma_hi; one at grid point 2 or below is always above sigma_lo (the label is then at
  least MARGINAL); one at grid point 4 or below is always at or above sigma_hi (the label is then OVERLAP, or FULL). The
  FAIL reading needs every cell-consistent strict pass at grid points 0 and 1, with sigma <= sigma_lo; EMPTY needs none.
- **Fixed points [referee S2].** A converged strict fixed point at M* has sum M^2 = 8 r^2 M*^2 with |r - 1| <= 2e-3, so
  x*^2/(16.06 t_K^2) < sigma <= x*^2/(7.17 t_K^2) (any spectrum: <= x*^2/(5.31 t_K^2)), x* = mu_*(M*)/M* on the same
  chain, which decreases as M* rises on [1e10 GeV, 1.25 m_R]. On Test S's primary chain (computed before the run by the
  referee and by the orchestrator, NOTES/builder_scratch/fp_thresholds.py; typed in tsn_common.FP_THRESHOLDS and
  rechecked by control R3; at r = 1, the tolerance moving each by under 0.3 %): sigma >= sigma_hi for every strict fixed
  point at M* <= 2.407e13 GeV (x* >= 3.617); sigma > sigma_lo at M* < 3.332e13 GeV (x* > 1.948); sigma < sigma_hi at
  M* > 2.969e13 GeV (x* < 2.426); sigma <= sigma_lo at M* >= 4.109e13 GeV (x* <= 1.306). The FAIL reading needs every
  converged strict fixed point at M* >= 3.332e13 GeV (a necessary condition).

## 2. What is computed

### 2.1 Stage R0 (first, alone) [decision D10]

- Grid point 0 (M_WR = m_R): the eight cone jobs through the rebinding, compared with Test BAU-L run 1's eight cone jobs
  (results/baul_run_run1.json): per job the exact points in order (every recorded number to 1e-12 relative, expected 0;
  flags, classes, seeds, tags and lists exactly; the doublet records), the scan statistics per class and seed, the strict
  count and the summary labels. At grid point 0 every rebound value equals the import-time value bit for bit (control R1
  (a)), so R0 proves that the rebinding is a no-op there on the real cone cards. In synthetic development runs the
  reference is Test BAU-L's synthetic dry record (the same code path).

### 2.2 The grid scans

- Grid points 1-7, eight jobs each (L-II, L-II+ at primary sizes (16, 32, 8, 32, 4); L-II-U, L-II-Y at variant sizes
  (15, 16, 4, 16, 2); both histories; seeds of sec. 1.4), through Test BAU-L's job runner (baul_common.run_l_job) with
  the job's cap cap_k, inside the rebinding of sec. 1.3, in one pool of eight worker processes, longest first. Every job
  returns whether its worker restored both Test BAU-L's overrides and the rebinding. Queued with them: the 16 jobs of the
  recorded variant H2-FIXED (sec. 2.7).

### 2.3 Entries

- Per grid point: the strict passes (Test BAU's predicate: accepted, R_lo >= R_thr, R_core_lo >= R_thr/2, not DL2,
  HIERARCHICAL, Delta <= 10) among the exact points of the eight jobs; each tagged with its card, history and X-parity
  (L-II, L-II-U, L-II-Y: P; L-II+: P o Z2^L); deduplicated by spectrum within the grid point (sorted |M| to 10 significant
  digits, as Test S), X-parities and sources merged [D15].

### 2.4 The link classification

- m_L1 = sqrt(sum M^2/8); cell = the grid cell containing m_L1 (or ABOVE-GRID, BELOW-GRID); L1-CONSISTENT iff the cell is
  the entry's grid point; BRANCH-ADMISSIBLE iff m_L1 >= M_k; LIGHTER iff m_L1 is below the cell's lower edge; r = m_L1/M_k.

### 2.5 sigma rows

- sigma at M_k (sec. 1.5) for every L1-consistent and every branch-admissible entry; sigma at its own m_L1 for every entry
  (recorded). The link-cap row of grid point k: the spectrum (0, 0, sqrt(8 x 1.25) M_k), the heaviest the link admits in
  the cell, at M_k. The cap row of grid point k: (0, 0, cap_k) at M_k (for the recorded branch label).

### 2.6 The fixed-point search (decisive with the cells) [decision D12]

- **Start.** Every strict pass of every grid point starts a search for a W_R mass M* with m_L1(p(M*)) = M* for its chart
  point (u, class, card, history). At each evaluated M the same chart point is evaluated exactly (Test BAU's mpmath
  evaluator, full bracket) with every input derived at M by DIP's running (sec. 1.3), through the rebinding and Test
  BAU-L's chart and cap at M. The first evaluation is at the map point M = m_L1 (the fixed point of a spectrum whose heavy
  masses do not move with M) when it lies in [1e10 GeV, the grid's top edge), else at the mirror point M_k^2/m_L1 = M_k/r
  (the fixed point of a spectrum whose heavy masses grow as M^2) when that does; else the pass is not searched. If the
  chart point does not exist at the map point, the mirror point (when in that range) is evaluated next. A chart point
  found at several grid points (the grid shares Test BAU-L's Sobol designs) is searched once, from its first occurrence
  in grid order that has a start.
- **Steps.** With g(M) = log(m_L1(p(M))/M), the pass at its grid point is the first known point (M_k, log r). After the
  first evaluation:
  - once two known points have g of opposite signs, the next M is Illinois false position in log M inside the bracket
    (initially the newest point and the newest earlier point of the opposite sign);
  - otherwise it is the secant root through the last two known points in (log M, g), moved by at most a factor 4; when
    |dg/dlog M| < 1e-3 between them, a factor-4 step towards the link mass (the sign of g), or the map step
    M <- m_L1(p(M)) if that is longer;
  - a point that exists but lies above the cap at M is a known point (its heavy masses are computed before the cap
    test): it steers the search but is never a fixed point (f_max w(M) >= 3.9 M exceeds sqrt(8) (1 + 2e-3) M on the whole
    range, so a fixed point never violates the cap);
  - a point that does not exist (at the start: after the mirror point, when there is one) is followed by at most three
    halvings in a row, in log M, back towards the newest known point;
  - when an unbracketed step would leave the range, the map point of the newest evaluation is evaluated once first (when
    in range and not yet evaluated); when an unbracketed search would then leave at the top, it sweeps down instead from
    its lowest known point by a factor 4 per evaluation (bracketing as above), once.
- **Statuses.** Converged when |m_L1(p(M))/M - 1| <= 2e-3 at an evaluated M where the point is accepted (p(M*) is
  L1-consistent at M* = M to 0.2 %); lost when the point does not exist at M after the retries above; error when the
  evaluation raises or returns non-finite heavy masses (rule 4); left the range when the next M lies outside
  [1e10 GeV, 1.25 m_R] (its exit, bottom or top, its lowest evaluated W_R mass and the zero of the line through its two
  lowest known points are recorded); not converged after 32 evaluations. Every reported fixed point is an evaluated
  point; the step rules only choose where to evaluate.
- **Why these steps.** The map step reaches attracting fixed points (|dm_L1/dM| < 1 at M*: a type-I-like spectrum, whose
  heavy masses do not move with M, converges in one step) but moves away from repelling ones (heavy masses growing faster
  than M; at the chart ceiling vt is proportional to 1/w, so a type-II-dominated spectrum scales as w^2 [I], as
  w^(1+u_vt) at a fixed chart coordinate) and cycles around oscillating ones; the secant and the mirror point reach the
  former and the bracket the latter. Near-linear chart points (r nearly constant in M: synthetic dry run 9 showed r moving
  by about 0.01 per decade) need the secant down to small slopes and steps that do not crawl. A type-I floor plus a
  growing type-II part makes g U-shaped (the generic shape of the doublet seesaw: two roots, the lower one with the
  larger sigma); the map fallback and the downward sweep reach the lower root, which the secant from the type-II side
  walks away from. On toy maps (sec. 0.2) draft v2's search missed 14.5 % of the in-range roots of generic families and
  25 % of near-linear ones, about 90 % of them below 2.41e13 GeV where a strict fixed point is OVERLAP (referee M2); the
  steps above miss none in the orchestrator's toy families. The builder's draft iterated the map step alone (at most 8
  steps, from passes with m_L1 in range) as a recorded extra and the cells decided; making the union decisive removes the
  cells' tolerance and the dependence on where the cap puts the passes (build report sec. 9: in the synthetic runs a
  quarter to a half of the strict passes sit at the cap; with K_A7 = 8 and D3's cap such passes have
  r >= cap_k/(sqrt 8 M_k) = 1.46, so that no cell can contain them).
- **Recorded per entry:** every evaluation (M, the step type, the spectrum, r, R_lo, Delta, y_t^PS), the status, the exit
  and its line root, and at M* the strictness, the spectrum, sigma at M* (sec. 1.5) and the link-cap row
  (0, 0, sqrt(8) M*) at M* (for FULL, sec. 3.1). The fixed-point label (recorded): Test S's rule on the converged strict
  fixed points alone. Recorded flags: FIXED-POINT-FRAGILE (the cell-consistent label is OVERLAP or FULL and the
  fixed-point label is not) and FIXED-POINT-CANDIDATES (the fixed-point label is OVERLAP or FULL and the cell-consistent
  label is not).

### 2.7 Recorded extras (no label depends on them)

- The cell-consistent label alone, and the label of each grid point's cell-consistent entries.
- The branch-admissible set with its label (Test S's rule; FULL condition with the cap rows).
- The X-parity subsets of the L1-consistent set (cells and fixed points), P and P o Z2^L, with their labels.
- Variants of the cell-consistent label: sigma at the entry's own m_L1; tree matching (Test S's brief literal); one-loop
  running; t_K of scalar towers only (0.631760542951) [decision D16]. (FULL is not tested in the variants.)
- **The variant H2-FIXED [referee S1].** The four cone cards in H2 with T_RH = 1e12 GeV (Test BAU's literal H2) at grid
  points 1-4 (where 1e12 GeV <= T_g/1.4; control R3), Test BAU-L's sizes and seeds, queued with the grid stage (a failed
  variant job is recorded, not INCOMPLETE); its strict passes classified by the cells only (no fixed-point search: the
  fixed T_RH stays below the H1 band only down to M_WR = 1.82e13 GeV); Test S's rule on its cell-consistent passes, sigma
  at M_k: the recorded label "H2-FIXED (cells, k1-4)". Flag D2-SENSITIVE: that label is OVERLAP or FULL while the
  decisive label is not, or MARGINAL while the decisive label is FAIL or EMPTY.
- Per grid point: the strict counts per card and history, unique entries, the numbers L1-consistent, branch-admissible,
  lighter, below and above the grid, the best consistent sigma, the lightest M_3 and M_eff, the range of r, x_k, the
  link-cap and cap sigma.

## 3. Labels and verdict line

### 3.1 The decisive label: the L1-consistent set [decisions D6, D12, D17]

- Test S's rule (its sec. 3.1, thresholds inclusive) on the L1-consistent set: the cell-consistent entries of every grid
  point (sigma at M_k) and the converged strict fixed points (sigma at M*) together. A chart point that is both enters
  twice (n counts rows); the label depends only on the extreme sigma values, so the double count changes no label.
  - **FULL:** every entry has sigma >= sigma_hi, and so does the link-cap row of every grid point that carries a
    cell-consistent entry and of every converged strict fixed point ((0, 0, sqrt(8) M*) at M*; referee S7): the
    smallest of them is the cap-level value;
  - **OVERLAP:** not FULL, and some entry has sigma >= sigma_hi;
  - **FAIL:** every entry has sigma <= sigma_lo;
  - **MARGINAL:** otherwise;
  - **EMPTY:** no L1-consistent entry.
- FULL and OVERLAP need Test S's S1 structural conditions (read from its controls run 1; else MARGINAL (S1 STRUCTURAL
  FAIL)). Entries flagged ABOVE-PLANCK or NO-CROSSING are excluded and counted (not expected).

### 3.2 Grid short [decision D11, refined]

- A search leaves the range at the bottom when its next W_R mass falls below 1e10 GeV; its line root is the zero of the
  straight line through its two lowest known points in (log M, g). A strict pass is unresolved if (i) its link mass lies
  below the grid's bottom edge (8.474618e12 GeV) and its chart point's search was not started, was lost or did not
  converge; or (ii) its search left the range at the bottom with the line root between 1e8 GeV and the search's lowest
  evaluated W_R mass (a fixed point below everything the search saw, within two decades of the range). A search that
  converged (strict or not), left the range at the top, or left it at the bottom with the line root at or below 1e8 GeV
  (no fixed point near the range: heavy masses nearly proportional to M_WR) or above its lowest evaluated W_R mass (the
  line places the root where the search saw no sign change) resolves its passes. If some strict pass is unresolved, the
  test does not cover every W_R mass at which a spectrum that the search finds could be L1-consistent: a decisive label
  FAIL, EMPTY or MARGINAL is then reported as "INCONCLUSIVE (grid short)" with the computed label recorded ("labels
  computed (not a verdict)"); OVERLAP and FULL stand. Search errors are counted apart (rule 4).
- The builder's draft counted every pass below the grid; draft v2 counted 'lost' and every exit as resolving. Refined
  (referee M3) because the search now follows those passes, a search that left the range has seen no sign change among
  its evaluated points (which does not exclude a root between its last evaluated point and the edge of the range: hence
  the line-root criterion), and a search lost at one W_R mass says nothing about others (hence (i)).

### 3.3 Recorded labels

- The cell-consistent label alone, the branch-admissible label, the X-parity labels, the per-grid-point labels, the
  variants, the fixed-point label and the two flags of sec. 2.6, the label of the variant H2-FIXED and the flag
  D2-SENSITIVE (sec. 2.7), all printed in the verdict line or the log.

### 3.4 P_U [decision D14]

- Test S sec. 3.3 with the L1-consistent set in the role of label B (the leptogenesis and sigma at one W_R mass, which is
  the link's): **P_U SUPERSELECTED** iff the head label is FULL or OVERLAP (the card held in Test S run 1); **P_U
  REFORMULATION** iff it is FAIL or EMPTY; **P_U INCONCLUSIVE** otherwise (every INCONCLUSIVE head of rule 4 and
  sec. 3.2). The parity labels name the X-parity declaration(s) under which a pass holds.

### 3.5 Verdict line

"Test S-nu: <head> (L1-consistent set: cells and fixed points) [n entries at {k: n, 'fixed points': n}, sigma
min/median/max, link-cap sigma, capped n, excluded n] ; cells alone (recorded): <label> (n) ; X-parity P: <label> (n) ;
X-parity P o Z2^L: <label> (n) ; grid: k<k> M_WR <M>: strict n [L-II n, L-II-U n, L-II-Y n, L-II+ n] unique n,
consistent n, branch n, lighter n (below grid n) (above grid n), best sigma x ; ... ; R0 PASS (n exact points, max
deviation d) ; grid short: yes|no (n strict passes below E GeV ; unresolved: n below the grid, n bottom exits with the
line root above 1e+08 GeV) ; search errors: n ; fixed points: <label> (n converged strict fixed points, sigma max, n
converged of m searched, repeated chart points merged, n passes with no start in range, statuses) ; recorded: H2-FIXED
(cells, k1-4) <label> (n) ; branch-admissible <label> (n) ; sigma at own L1 <label> ; tree matching <label> ; one-loop
<label> ; t_K scalar towers <label> ; <P_U> ; reading: <sec. 6>" [; labels computed (not a verdict): L1-consistent
<label>] [; FIXED-POINT-FRAGILE] [; FIXED-POINT-CANDIDATES] [; D2-SENSITIVE]. "Test S-nu: INCONCLUSIVE (controls: ...)"
and "Test S-nu: INCOMPLETE (...)" as rule 4.

## 4. Controls (tsn_controls.py, all must pass before tsn_run.py; R0 is the run's first stage)

- **C0 pins:** the sha256 of every file of sec. 0.4; the prefixes of Test BAU, Test BAU-L and Test S recomputed (one
  marker each); this protocol's prefix (enforced in a real run; one marker in a dry run); runtime versions; Test BAU's K0
  (dip_run.json and the typed inputs); provenance: Test BAU-L run 1 (run 1, not dry or synthetic, its prefix, written by
  the frozen baul_common, every cone job present), its dry run 5 (dry and synthetic, the writers of sec. 0.4), Test S run 1
  (not dry or synthetic, its prefix, the P_U card holds) and Test S controls run 1 (every control and S1 PASS).
- **R1 the rebinding:** (a) at grid point 0 every rebound name equals its import-time value bit for bit; (b) at every
  grid point every name carries the grid value during a job and the import-time object afterwards; (c) it composes with
  Test BAU-L's install and restore for the charts L, U and Y (VT_HI, M_DELTA = (M_k,), the cap, the f = 1 vertex,
  CHART_CEIL; y_t^PS = sqrt(4 pi) at vt_ceil and 1 at vt_yt1 to 1e-12; the untuned chart for U); (d) a Card built inside it
  has the grid point's H1 band and T_c, H2 T_RH, Dirac masses, mhat with eta(M_k) and the chart ceiling, and the gauge
  dilution uses M_k and g_R(M_k) (1e-15); (e) the static audit: the lines of bau_common.py, baul_common.py and bau_run.py
  that mention a rebound name are exactly those of sec. 1.3 (33 file-name pairs); (f) a kappa table row is identical with
  the rebinding of grid point 7 installed; (g) (a)-(d) in spawned worker processes.
- **R2 Test S through the import path:** Test S run 1's 49 set-(a) rows at their L1 m_WR and 28 label-B rows at
  m_WR = m_R reproduced (sigma, mu_*, m_WR, r, M_eff, sum M^2, M_eff*, g_R, g4 to 1e-12 relative; flags equal); the
  primary corner equal to the recorded one.
- **R3 the grid inputs:** the typed table equal to DIP's running at M_k (1e-12; row 0 equal to Test BAU's IN bit for
  bit); M_k = m_R 1.25^-k bit for bit; cap = f_max w, T_g = M/13, TAIL_M = M/3, T_RH/T_g constant and below the H1 band,
  vt_ceil < vt_EW (1 - 1e-9), y_t^PS at the ceilings; cap_k > sqrt(10) M_k; cross-checks: g_2(M_k) from Test S's chain
  (1e-4), m_t(M_k)/m_t(m_R) against the chain's one-loop y_t ratio (5e-3), eta rising as M_k falls; fact (v): x_k on Test
  S's primary chain equal to sec. 1.6 (1e-9), with the band printed; the variant H2-FIXED (its inputs equal to the grid
  point's except T_RH = 1e12 GeV <= T_g/1.4 at grid points 1-4, installed as H2 and restored; T_g/1.4 < 1e12 GeV at grid
  point 5); the fixed-point thresholds of sec. 1.6 (x at the typed masses to 1e-9, the band edges equal to sigma_hi and
  sigma_lo to 1e-9, x decreasing on a 41-point grid over [1e10, 5.65e13] GeV).
- **S2N the decisive-stage arithmetic** (synthetic pins on Test S's chain, hand-built cases): (a) the cells and their edges
  (inclusive below, exclusive above, ABOVE and BELOW); (b) the link classification of nine hand-built spectra; (c) sigma
  at m_WR = M_k equals mu_*(M_k)^2/(4 chat4 t_K^2 M_eff^2) and r = m_L1/M_k, every grid point uncapped, a W_R mass above
  the corner single-scale capped (mu_* = corner); the link-cap spectrum; (d) 320 synthetic hierarchical spectra in
  their cells lie inside the band of sec. 1.6 (synthetic pins); (e) 19 label cases over grid points (Test S's 13 cases,
  EMPTY, the smallest link-cap row for FULL, excluded flags, cells and fixed points together); (f) the grid-short rule,
  the head with unresolved passes and search errors (rule 4), the flag D2-SENSITIVE; (g) the P_U mapping; (h)
  deduplication with X-parity merging; (i) the verdict line on eight hand-built results (with unresolved passes of both
  kinds, the variant H2-FIXED, search errors and D2-SENSITIVE) and the two fixed-point flags; (j) the R0 comparison on
  Test BAU-L's synthetic dry record: itself passes (deviation 0); a spectrum changed by 1e-9, a dropped exact point, a
  strict-count change and a missing job are refused; (k) the chart-point key, the fixed-point search on hand-built
  results (converged in one step and in two; a runaway leaving the range; a lost point; a discontinuous oscillation not
  converged in 32 evaluations; a continuous map that cycles under the map step, bracketed and converged; a repelling
  root reached by the secant; a flat descent leaving the range after 6 evaluations; a cap-pinned pass whose chart point
  does not exist at its map point, converged at its mirror point; a map point above the cap bracketing the root;
  near-linear maps converged by the secant; a U-shaped g reached by the map fallback and the downward sweep; a backtrack
  inside an existence window; worker errors and non-finite masses), the start rule (map point, mirror point, not
  searched) and the unresolved passes of sec. 3.2 on hand-built search states.
- **R0** (tsn_run.py, first stage): sec. 2.1.

## 5. Priors

Written by the orchestrator on the author's instruction, after reading fact (v) (sec. 1.6) and the disclosures (sec. 0.2),
before the freeze (revised after the referee, S5). The consistent-pass rows count cells and fixed points together, by
the W_R mass of the pass.

| outcome | prior |
|---|---|
| R0 PASS | 97 % |
| L1-consistent strict passes only at the top (cells of grid points 0-1, fixed points at M* >= 3.33e13 GeV) | 42 % |
| some L1-consistent strict pass at 2.07e13-3.33e13 GeV and none lower | 28 % |
| some L1-consistent strict pass below 2.07e13 GeV (OVERLAP by fact (v)) | 19 % |
| no L1-consistent strict pass (EMPTY) | 3 % |
| INCONCLUSIVE (controls), INCOMPLETE, INVALID or INCONCLUSIVE (search errors) | 8 % |
| head label: FAIL 25 % / EMPTY 3 % / MARGINAL 28 % / OVERLAP 27 % / FULL < 1 % / INCONCLUSIVE (grid short) 9 % | |
| X-parity of an OVERLAP: P 70 % / P o Z2^L 10 % / both 20 % | |
| FIXED-POINT-FRAGILE given OVERLAP | 20 % |
| FIXED-POINT-CANDIDATES given OVERLAP | 35 % |
| D2-SENSITIVE given FAIL, EMPTY or MARGINAL | 15 % |

(The scoping's prior, written before fact (v): FAIL 40 %, MARGINAL 35 %, OVERLAP 25 %. The builder's stated expectation
(build report sec. 10) leaned to FAIL or MARGINAL. Draft v2's priors: FAIL 27, EMPTY 4, MARGINAL 30, OVERLAP 27, grid
short 7, failure 5 %.)

## 6. What the outcomes mean

- **Scope of every label.** The entries are the strict passes that Test BAU-L's search, run unchanged at the grid points,
  finds, and the continuations of their chart points (u, class, card, history held fixed; u_vt relative to the chart
  ceiling at each M) to a W_R mass where the link holds (sec. 2.6).
  The search maximises the asymmetry, not the link: an EMPTY or FAIL says that no L1-consistent strict pass was
  found, not that none exists, and it is scoped by Test BAU-L's own scope (minimal doublet content, c_M = 0, real vt, the
  two histories, T0 at the W_R mass, sec. 1.3). The X-parity is a declared input; a label carried by one parity subset
  holds only under that declaration.
- **FAIL or EMPTY** (not grid short). Under the spectral link no doublet-content spectrum that the search finds making the
  baryon asymmetry is stabilised by the W_B twisted gap: Test S becomes FAIL under the link; the W_B mechanism is closed in
  this scope; D5 stays a declared hard constraint; P_U is closed as REFORMULATION. By fact (v), this happens only if the
  consistent passes sit at the top of the grid (cells of grid points 0-1, fixed points at M* >= 3.33e13 GeV) or nowhere.
  EMPTY is the weaker negative (search-limited: the scans never landed in a cell and no search converged to a strict
  pass). With D2-SENSITIVE the negative holds only under D2's scaled reheating.
- **OVERLAP** (or FULL). Some spectrum makes the baryon asymmetry with its leptogenesis computed at its own link W_R mass
  and has sigma >= sigma_hi: D5 is kinematically stabilisable in the W_B sector for those spectra (Test S sec. 6: a
  metastable choice of sector, kinematics not dynamics; the input count does not fall: minus the D5 bit, the leptoquark
  sign and the hard constraint, plus the sector, K, its stabilisation, brane families and a bulk finite triple for X;
  Test M's 4D Pati-Salam running is lost). P_U SUPERSELECTED under the X-parity declaration(s) that carry it. Remaining
  caveats: one-loop corrections to the twisted masses (3-10 %, scoping sec. 1.1(a)), brane-localised X terms (scoping
  sec. 3), the moduli of K and the tunnelling out of the W_B sector (Test S R7), the cell tolerance when the OVERLAP rests
  on cells alone (FIXED-POINT-FRAGILE), and T0 at the W_R mass rather than at mu_* (sec. 1.3).
- **MARGINAL.** The margin (a factor about 2 in sigma) decides nothing, now on L1-consistent entries: the precision items
  of the scoping (sec. 1.1: sigma within about +-15 % at the next order) are what would remain.
- **INCONCLUSIVE (grid short).** Some strict pass may be L1-consistent at a W_R mass the test does not cover (below the
  grid and not resolved by its search, or below 1e10 GeV by its search's own extrapolation); a FAIL, EMPTY or MARGINAL
  label does not cover it. The grid or the search range would have to be extended (a new frozen test).
- **INCONCLUSIVE (search errors).** Some evaluation of the fixed-point search raised or gave non-finite heavy masses; a
  FAIL, EMPTY or MARGINAL label may miss a fixed point. The errors are listed in the record.
- **D2-SENSITIVE.** With Test BAU's literal H2 reheating (T_RH = 1e12 GeV) at grid points 1-4, cell-consistent passes reach
  a better label than the decisive one: the decisive FAIL, EMPTY or MARGINAL holds only under D2's convention.
- **FIXED-POINT-FRAGILE.** The OVERLAP (or FULL) rests on cell-consistent entries; no converged strict fixed point
  reaches sigma_hi: the pass is resolved only to the cells' tolerance (+-11.8 % in m_L1), not at an exact fixed point.
  Reported with the label, which stands.
- **FIXED-POINT-CANDIDATES.** The OVERLAP (or FULL) rests on converged strict fixed points (leptogenesis at the
  spectrum's own link mass to 0.2 %); no cell of the grid holds a pass with sigma >= sigma_hi (typically passes the cap
  pushed out of their cell). Reported with the label, which stands.
- **The search's limits** (every label). A pass with neither its map point nor its mirror point in range is not
  searched; a chart point is followed while it exists (above the cap it still gives its link mass), and one that stops
  existing is lost after three backtracks; a repelling fixed point is reached only when the mirror point or the secant
  leads to it; a second fixed point of the same chart point is not looked for once one is found (a U-shaped g has two).
  The cells do not recover what the search misses: only other passes that the scans find inside a cell enter. A FAIL or
  EMPTY is scoped accordingly.
- **The branch-admissible label** (recorded) evaluates spectra at a W_R mass below their link mass (elementary gauge
  kinetic terms of the right size: Habit B unless a principle fixes m_WR); it neither closes nor opens P_U.

## 7. Scripts, outputs, budget

- SR/scripts/tsn_common.py: pins, start-up, guards, records; the grid, its typed inputs and the derivation by DIP's
  running; the rebinding (install, restore, state, the static audit, the R1 checks); the job wrappers (cone jobs, the
  fixed-point evaluation and the search steps); the R0 comparison; the decisive stage (cells, classification, sigma
  rows, labels, grid short, P_U, readings, the verdict line).
- SR/scripts/tsn_controls.py: C0, R1, R2, R3, S2N -> SR/results/tsn_controls_runN_output.txt, tsn_controls.json,
  tsn_controls_runN.json.
- SR/scripts/tsn_run.py: the kappa tables; stage R0; the grid stage (with the variant H2-FIXED); the cells; the
  variant's label; the fixed-point search; the decisive label; the verdict line
  -> SR/results/tsn_run_runN_output.txt, tsn_run.json, tsn_run_runN.json, tsn_run_runN_checkpoint.jsonl.
- Budget (estimates, not rules): Test BAU-L run 1's cone jobs took 11,188 CPU-s at m_R (L-II 2788 + 2091 s, L-II+ 1657 +
  1273 s, L-II-U 969 + 513 s, L-II-Y 1252 + 645 s, H1 + H2, eight workers busy); its tables 345 s. Stage R0 is bounded by
  its longest job (about 2800 s); the grid stage is 7 x 11,188 = 78,300 CPU-s on eight workers, about 9,800-10,500 s;
  the variant H2-FIXED about 18,100 CPU-s more (Test BAU-L run 1's H2 cone jobs: 4522 CPU-s per grid point), about
  40 min wall; the decisive stage a few minutes; the fixed-point search about 30-90 min (every strict pass is searched:
  Test BAU-L run 1 had 48 strict cone passes at m_R, so perhaps 300-500 chart points; one exact evaluation of 2.5-10 s;
  type-I-like passes converge in one or two evaluations, passes that run out of the range take a few, at most 32). In all
  about 5-6 h wall (about 32 h CPU), up to 7-8 h if other sessions load the CPU; job
  times at lower W_R masses are not measured before the freeze (the dry runs use tiny sizes). Controls about 20 s.

(Results follow below; nothing above this line was edited after the run.)

## Freeze record (13 October 2026, about 16:10)

- **Frozen** from NOTES/protocol_draft_v3.txt by NOTES/freeze_tsn.py (the status sentence set). Prefix sha256
  f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1 (one marker), printed by freeze_tsn.py and confirmed by dry tsn_controls run 16 (prefix source: this file),
  then set as tsn_common.EXPECTED_SHA.
- **Scripts at the freeze (sha256):** tsn_common.py ad653c4c5f652cdcb7bd54227aeee1ea24634c6352d6d5a6a58d665c128c49de (EXPECTED_SHA set; with that line reset to 'TO_BE_FROZEN' it is
  a7e92ee1e49395eb717fe93c21eb6eb26f9aeeb30bd31ef7031ffbe7b52e3856, the file of the dry runs below), tsn_run.py 5777977dfba8edc49ff5954ba5096ea5d130b08a52bf20bf2fbc291b8bb233fc,
  tsn_controls.py c32c4ba9854dc2b4c11865819cbfc693d225bb9c88b68321332138250b9bdade. Pinned imports unchanged (C0 MATCH in every run below).
- **Referee:** NOTES/referee_report.txt (FREEZE AFTER FIXES); dispositions NOTES/referee_disposition.txt (every Major and
  Minor finding adopted; N1 and N2 not adopted, noted).
- **Dry runs of the final code** (NOTES/dry/; synthetic texture and pins, not physics):
  - tsn_controls runs 14, 15 and 16: ALL PASS (C0; R1 (a)-(g); R2 77 rows; R3 with the variant H2-FIXED's inputs and
    the fixed-point thresholds, x to 1e-9; S2N (a)-(k) with 16 hand-built search cases and the unresolved-pass cases).
  - tsn_run run 14 (all eight grid points, primary cap, the variant at grid points 1-4): R0 PASS (303 exact points, max
    deviation 0); 72 jobs (56 grid + 16 variant), none failed; decisive set: 16 chart points searched (mirror starts 9,
    secant 9, bracket 6, downward sweep 24 evaluations, 34 evaluations above the cap), 11 converged, 5 left the range
    at the bottom, unresolved 0, search errors 0; synthetic head OVERLAP; H2-FIXED computed (synthetic EMPTY); timing
    R0 392 s, grid 2352 s, decisive 42 s, search 95 s (tiny sizes, with run 15 running alongside).
  - tsn_run run 15 (grid points 0, 4, 7; TSN_SYNTH_FP_ERROR=1): R0 PASS (303, deviation 0); the forced error recorded
    as status 'error' and counted (search errors 1); synthetic head OVERLAP stands (rule 4); mirror starts, secant,
    bracket, downward sweep and the map fallback exercised; H2-FIXED computed at grid point 4.
  - Not computed end to end: the flat step and the backtrack (not met on the synthetic texture; S2N (k) covers them);
    "INCONCLUSIVE (search errors)" with a FAIL-side head (S2N (f) covers decide_head).
  - tsn_run runs 10 and 11 stopped at the control gate (the controls record of another run number) and run 13 was
    stopped by the orchestrator before its grid stage, to correct the printed implementation notes: no computation;
    logs kept. Synthetic runs 2-9 used earlier code (build report sec. 8 bis and dry run 9 of the draft-v2 code).
- **Superseded:** build report sec. 8 bis's list of final scripts (pre-referee); the draft-v2 freeze plan.
- **Next:** tsn_controls.py --run 1, then tsn_run.py --run 1 (real), Codex CPython 3.12.14, eight workers.

## Results (run 1, 13 October 2026)

**Verdict (frozen rules):**

Test S-nu: OVERLAP (L1-consistent set: cells and fixed points) [116 entries at {0: 8, 1: 8, 2: 6, 3: 7, 4: 3, 5: 1, 6: 2, 7: 4, 'fixed points': 77}, sigma min 0.1173 median 0.9977 max 87.34, link-cap sigma 0.1095, capped 13, excluded 0] ; cells alone (recorded): OVERLAP (n 39) ; X-parity P: OVERLAP (n 77) ; X-parity P o Z2^L: OVERLAP (n 39) ; grid: k0 M_WR 4.5180e+13: strict 48 [L-II 9, L-II-U 14, L-II-Y 7, L-II+ 18] unique 48, consistent 8, branch 28, lighter 17 (above grid 23), best sigma 0.2333 ; k1 M_WR 3.6144e+13: strict 52 [L-II 12, L-II-U 13, L-II-Y 6, L-II+ 21] unique 52, consistent 8, branch 25, lighter 23 (above grid 18), best sigma 0.5717 ; k2 M_WR 2.8915e+13: strict 41 [L-II 10, L-II-U 13, L-II-Y 6, L-II+ 12] unique 41, consistent 6, branch 20, lighter 19, best sigma 1.264 ; k3 M_WR 2.3132e+13: strict 37 [L-II 5, L-II-U 17, L-II-Y 3, L-II+ 12] unique 37, consistent 7, branch 22, lighter 13, best sigma 2.624 ; k4 M_WR 1.8506e+13: strict 20 [L-II 0, L-II-U 12, L-II-Y 0, L-II+ 8] unique 20, consistent 3, branch 16, lighter 2 (below grid 1), best sigma 5.796 ; k5 M_WR 1.4805e+13: strict 14 [L-II 0, L-II-U 14, L-II-Y 0, L-II+ 0] unique 14, consistent 1, branch 10, lighter 3 (below grid 1), best sigma 14.32 ; k6 M_WR 1.1844e+13: strict 11 [L-II 0, L-II-U 10, L-II-Y 0, L-II+ 1] unique 11, consistent 2, branch 9, lighter 2, best sigma 29.9 ; k7 M_WR 9.4749e+12: strict 15 [L-II 0, L-II-U 14, L-II-Y 0, L-II+ 1] unique 15, consistent 4, branch 9, lighter 3 (below grid 3), best sigma 87.34 ; R0 PASS (1301 exact points, max deviation 0.0e+00) ; grid short: no (5 strict passes below 8.4746e+12 GeV ; unresolved: 0 below the grid, 0 bottom exits with the line root above 1e+08 GeV) ; search errors: 0 ; fixed points: OVERLAP (77 converged strict fixed points, sigma max 52.75 ; 165 converged of 238 searched, 0 repeated chart points merged, 0 passes with no start in range ; statuses {'converged': 165, 'left the range': 68, 'not converged': 5}) ; recorded: H2-FIXED (cells, k1-4) OVERLAP (n 9) ; branch-admissible OVERLAP (n 139) ; sigma at own L1 OVERLAP ; tree matching OVERLAP ; one-loop OVERLAP ; t_K scalar towers OVERLAP ; P_U SUPERSELECTED ; reading: consistent candidate spectra: some L1-consistent strict pass has sigma >= sigma_hi, so D5 is kinematically stabilisable in the W_B sector for them (kinematics, not dynamics; the input count does not fall; Test S sec. 6 caveats)

### Run

- tsn_controls run 1 (real): ALL PASS, prefix check PASS. tsn_run run 1 (real): started 16:15:31, ended 20:28; stage R0
  1939 s, grid stage 12,641 s (80 jobs: 8 R0, 56 grid, 16 variant; none failed, every worker restored), decisive stage
  8 s, fixed-point search 323 s. Record SR/results/tsn_run_run1.json; log tsn_run_run1_output.txt; checkpoint
  tsn_run_run1_checkpoint.jsonl (sha256 cc16fe687eb779ed653d991953359838c24f78b34a81325f1a484ee9404f54d9).
- **R0 PASS:** the eight cone jobs at m_R through the rebinding reproduce Test BAU-L run 1 exactly (1301 exact points,
  every recorded number at relative deviation 0).

### The decisive set (cells and fixed points)

- 116 L1-consistent strict entries: 39 cell-consistent passes (k0 8, k1 8, k2 6, k3 7, k4 3, k5 1, k6 2, k7 4) and 77
  converged strict fixed points; sigma min 0.117, median 0.998, max 87.3; 13 rows single-scale capped (fixed points
  above the MS-bar corner, sigma <= 0.41), none excluded.
- At or above sigma_hi: 17 cell entries (k3: 7, sigma 2.14-2.62; k4: 3, 4.65-5.80; k5: 1, 14.3; k6: 2, 27.5 and 29.9;
  k7: 4, 61.2-87.3) and 25 strict fixed points (M* = 1.03e13-2.36e13 GeV, sigma 2.24-52.7). Every cell entry lies inside
  the band of fact (v) at its grid point; every strict fixed point at or above sigma_hi lies at M* <= 2.36e13 GeV
  (< M_A = 2.407e13) and every one below it at M* >= 2.45e13 GeV, as sec. 1.6 requires.
- Carriers of sigma >= sigma_hi: card L-II-U (the untuned sub-scan of Test BAU-L's co-decisive card L-II; X-parity P),
  in history H1 (15 of the 17 cell entries, 23 of the 25 fixed points) and H2 (2 and 2); and one cell entry of L-II+
  (X-parity P o Z2^L, H1, k3, sigma 2.148). Their spectra: the producing state at the tail boundary (3 T_g in H1,
  3 T_RH in H2, so moving with M_WR), M_3 = 2.4e13-6.9e13 GeV; y_t^PS 0.51-0.56; Delta up to 10 (L-II-U's untuned
  edge).
- Per grid point (cells): k0 FAIL, k1 FAIL, k2 MARGINAL, k3 OVERLAP, k4-k7 FULL.

### The fixed-point search

- 238 chart points searched (every strict pass had a start: 197 at the map point, 41 at the mirror point; no repeated
  chart points), 1024 evaluations (map 197, mirror 41, secant 304, bracket 104, map fallback 56, downward sweep 322; 195
  evaluations above the cap used as known points). Statuses: converged 165 (77 strict), left the range 68 (all at the
  bottom), not converged 5 (k0 2, k3 2, k7 1; none below the grid), lost 0, error 0.
- Grid short: no. The 5 strict passes below the grid are all resolved. Of the 68 bottom exits, 44 have the line root at
  or below 1e8 GeV and 24 above their lowest evaluated W_R mass (U-shaped g with r > 1 near its minimum and r of order
  1e2-1e3 at the bottom of the range: no root below); none is unresolved.

### Labels

- Decisive: OVERLAP. Cells alone: OVERLAP (n 39). Fixed points alone: OVERLAP (77, sigma max 52.7). X-parity P: OVERLAP
  (n 77). X-parity P o Z2^L: OVERLAP (n 39). Branch-admissible: OVERLAP (n 139). Variants (sigma at own L1, tree
  matching, one-loop running, t_K scalar towers): all OVERLAP. H2-FIXED (cells, k1-4): OVERLAP (n 9; sigma max 6.52 at
  k4). Flags: none. P_U: SUPERSELECTED.

### Reading (sec. 6)

- **OVERLAP.** Spectra of the minimal doublet content make the baryon asymmetry with their leptogenesis computed at
  their own link W_R mass (M_WR = 1.0e13-2.4e13 GeV) and have sigma >= sigma_hi, by up to a factor 26 at an exact fixed
  point and 43 in a cell. D5 is kinematically stabilisable in the W_B sector for these spectra: a metastable choice of
  sector, kinematics not dynamics. The input count does not fall (minus the D5 bit, the leptoquark sign and the hard
  constraint; plus the sector, K, its stabilisation, brane families and a bulk finite triple for X), and Test M's 4D
  Pati-Salam running is lost. Test S's MARGINAL becomes OVERLAP under the link; P_U SUPERSELECTED.
- The margin is far beyond Test S's precision items (one-loop corrections to the twisted masses 3-10 %, the chain about
  10 %), and the OVERLAP holds in all four variants and in H2-FIXED. The caveats of sec. 6 remain: brane-localised X
  terms (the radiative stability of the W_B setting), the moduli of K and the tunnelling out of the W_B sector (Test S
  R7), T0 imposed at the W_R mass rather than at mu_* (sec. 1.3: up to about -4 % in m_D at k7), and Test BAU-L's scope
  (minimal doublet content, c_M = 0, real vt, the two histories, the tail rule).

### Observations (recorded; the verdict stands)

1. **X-parity P o Z2^L.** Its OVERLAP rests on one cell entry (k3, L-II+|H1, sigma 2.148, 5 % above sigma_hi). Followed
   to its exact fixed point (M* = 2.442e13 GeV), that chart point is not a strict pass and has sigma 1.95; every strict
   fixed point under P o Z2^L has sigma <= 1.39 (M* >= 2.77e13 GeV). Within this parity it is the situation that
   FIXED-POINT-FRAGILE describes; the frozen flags are defined on the overall labels, so none fires. P_U SUPERSELECTED
   is robust under X-parity P; under P o Z2^L it rests on the cells' tolerance.
2. **The tail boundary.** The passes at or above sigma_hi have their producing state at z = 3, where Test BAU-L's search
   polishes (Test BAU-L caveat 1); their margin at that edge is inherited, not tested here.
3. **The W_R masses.** The OVERLAP is carried at M_WR = 1.0e13-2.4e13 GeV, a factor 2-4.4 below the record's
   m_R = 4.52e13 GeV; there H1's gauge decoupling T_g = M_WR/13 is 0.8e12-1.8e12 GeV.
4. **The refinement of sec. 3.2.** Draft v2's rule (every bottom exit with a line root above 1e8 GeV unresolved) would
   have counted the 24 exits of the Grid-short bullet above as unresolved; with a decisive OVERLAP the grid-short rule
   changes nothing either way.

### Deviations

- None from the frozen rules. Below the marker, before the run: the freeze record's time was corrected (16:40 -> 16:10).
  Outside the test: the orchestrator's keep-awake helper had no effect at its first launch (a PowerShell constant); it
  was relaunched at 16:16 and held until the run ended; the run was not interrupted (its stage times add up to its wall
  time).

### Correction (14 October 2026): Observation 2 overstated

- Observation 2 ("the passes at or above sigma_hi have their producing state at z = 3") holds for the 17 grid-cell
  carriers only: their largest non-tail state sits at z = M/T_c = 3.000 (the tail boundary), where Test BAU-L's search
  polishes. The 25 strict fixed points at or above sigma_hi have their producing state inside the boundary at their
  own link W_R mass: z = 2.06-2.98, 21 of them below 2.9 (the producing mass barely moves while T_c = M*/13 rises).
- Since the tail threshold enters the frozen evaluator only through the tail set (static audit: bau_common lines 1564
  and 1623), a carrier whose tail set does not change under a lower threshold keeps its strictness and its sigma. So
  the OVERLAP already survives a threshold of 2.9 (21 fixed points, sigma 2.24-52.7) and of 3/1.4 = 2.14, the H1 band
  edge (7 fixed points, sigma 6.97-19.5), with no new evaluation. Only Test BAU-E's thresholds 2 and 1 remain open:
  there every carrier's producer becomes a tail state.
- Source: the tail-boundary scoping of 14 Oct (SR/notes/test_s_nu_tail_2026-10-14/: SCOPING.txt, build_report.txt,
  builder_scratch/carriers_z.py and its output), arithmetic on this run's published spectra; no evaluation under a
  varied tail rule. The verdict and every label above are unchanged.

### Addendum (15 October 2026): Test S-nu-T, the tail rule

- Test S-nu-T (SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md, frozen 077846e2, refereed, run 1) lowered Test BAU's
  tail threshold from z_start = 3 to 2 (decisive) and 1 (recorded), re-searched grid points 2-7 and followed every pass
  to its fixed point. Verdict: EDGE-ROBUST, qualifier "edge-robust at z_tail = 2 and 1".
  - At z_tail = 2: 12 cells and 8 fixed points at or above sigma_hi (sigma up to 35 and 25; fixed points at
    1.26e13-2.32e13 GeV), 6 of them with interior producers.
  - At z_tail = 1: four fixed points at or above sigma_hi (sigma 4.7-15.1), their producers relativistic at the start
    (z_start <= 0.71).
- So Observation 2's caveat (the tail edge) is retired. P_U SUPERSELECTED is cited under X-parity P; under P o Z2^L
  the stricter rule leaves only fixed points below sigma_hi (MARGINAL), as Observation 1 anticipated.
- The carriers of this run do not themselves survive the stricter rule (none stays strict at z_tail 2 or 1); the
  OVERLAP survives through new passes and fixed points. The verdict and every label above are unchanged.
