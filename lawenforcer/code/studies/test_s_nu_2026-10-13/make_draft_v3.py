"""Protocol draft v3 = draft v2 + the referee's findings as adopted (NOTES/referee_report.txt; dispositions in
NOTES/referee_disposition.txt) + the orchestrator's extensions of the fixed-point search.  protocol_draft_v2.txt ->
protocol_draft_v3.txt.  Every anchor must occur exactly once."""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'protocol_draft_v2.txt').read_bytes().decode('ascii')
assert '\r' not in src
R = []

# ---- header ------------------------------------------------------------------------------------------------------
R.append(("""with their alternatives and costs. The orchestrator applied them on the author's instruction ("freeze and run it"): the
builder's proposals throughout, except that D12 makes the cell-consistent passes and the converged fixed points decide
together (the builder's recommendation), the fixed-point search gains a secant and a bracket (sec. 2.6) and D11 is
refined (sec. 3.2); the priors (sec. 5) are the orchestrator's. NOT REFEREED, NOT FROZEN. Everything above the marker line at the end
is frozen at the freeze; results are appended below it, verdict first, deviations recorded there.
SR = spectral_route_2026-09/, NOTES = SR/notes/test_s_nu_2026-10-13/.*""",
"""with their alternatives and costs. The orchestrator applied them on the author's instruction ("freeze and run it"): the
builder's proposals throughout, except that D12 makes the cell-consistent passes and the converged fixed points decide
together (the builder's recommendation), the fixed-point search is extended (sec. 2.6), D11 is refined (sec. 3.2) and
the recorded variant H2-FIXED is added (sec. 2.7); the priors (sec. 5) are the orchestrator's. Draft v2
(NOTES/protocol_draft_v2.txt) went to a referee (NOTES/referee_report.txt: freeze after fixes); its findings M1-M4,
S1-S8 and N6-N8 are adopted here (dispositions in NOTES/referee_disposition.txt). NOT FROZEN. Everything above the
marker line at the end is frozen at the freeze; results are appended below it, verdict first, deviations recorded there.
SR = spectral_route_2026-09/, NOTES = SR/notes/test_s_nu_2026-10-13/.*"""))

# ---- sec. 0.1 ----------------------------------------------------------------------------------------------------
R.append(("""  - at M_WR <= 1.85e13 GeV (grid points 4-7) every L1-consistent entry has sigma >= 4.45 > sigma_hi;""",
          """  - at M_WR <= 1.85e13 GeV (grid points 4-7) every L1-consistent entry has sigma > 4.448 > sigma_hi;"""))
R.append(("""  So the label is decided by where L1-consistent strict passes exist. Consistent passes only at the top of the grid give
  FAIL; any at 2.89e13 GeV or below give at least MARGINAL; any at 1.85e13 GeV or below give OVERLAP. A converged fixed
  point at M* obeys the same bounds with x(M*), tightened by sum M^2 = 8 M*^2. The leptogenesis scan at the grid points
  and the search that follows its passes, not the sigma arithmetic, are what the run measures.""",
"""  So the label is decided by where L1-consistent strict passes exist. FAIL needs every consistent pass at the top of the
  grid (cells of grid points 0-1, fixed points at M* >= 3.33e13 GeV) with sigma <= sigma_lo; a cell-consistent pass at
  2.89e13 GeV or below gives at least MARGINAL and one at 1.85e13 GeV or below OVERLAP; a converged strict fixed point is
  at or above sigma_hi whenever M* <= 2.41e13 GeV and at or below sigma_lo whenever M* >= 4.11e13 GeV (sec. 1.6). The
  leptogenesis scan at the grid points and the search that follows its passes, not the sigma arithmetic, are what the run
  measures."""))

# ---- sec. 0.2 ----------------------------------------------------------------------------------------------------
R.append(("""     of the grid, where sigma < sigma_hi; whether intermediate spectra pass strictly at grid points 2 and below is what the
     run decides;""",
"""     of the grid, where sigma < sigma_hi; whether intermediate spectra pass strictly at grid points 2 and below is what the
     run decides (the referee notes that at a fixed chart coordinate a type-II-dominated spectrum scales as w^(1+u_vt),
     so as w^2 at the ceiling: sec. 2.6);"""))
R.append(("""- **The orchestrator** (who applied the decisions and wrote the priors) read the scoping note, the builder's draft and
  build report, the controls and synthetic dry-run logs (their verdict lines and, in synthetic dry run 7, the fixed-point
  iterates of the coverage pass: synthetic chart points whose r = m_L1/M stayed at 0.3-0.5 while M fell by three
  decades), and Test S's and Test BAU-L's published results. It inferred, without computing, that at the chart ceiling
  (vt proportional to 1/w) a type-II-dominated heavy spectrum scales as w^2, so that its fixed point repels the map step;
  this led to the secant and the bracket of sec. 2.6 and to the refinement of D11 (sec. 3.2). It saw no T0 quantity at a
  W_R mass other than m_R. Its synthetic dry runs of the final code are listed in the freeze record.""",
"""- **The orchestrator** (who applied the decisions and wrote the priors) read the scoping note, the builder's draft and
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
  (spectrum-independent): no T0 quantity at any W_R mass, no record of Test BAU-L run 1 (referee report, last section)."""))

# ---- sec. 0.3 ----------------------------------------------------------------------------------------------------
R.append(("""- **Test BAU** (frozen 08e76264...): the single-scale convention (every leptogenesis quantity at the W_R mass), the
  histories H1 and H2, the tail rule, the staging, the neglected effects and their factor-3 margin.""",
"""- **Test BAU** (frozen 08e76264...): the single-scale convention (every leptogenesis quantity at the W_R mass), the
  histories H1 and H2 (H2's T_RH scaled with M_WR, decision D2), the tail rule, the staging, the neglected effects and
  their factor-3 margin."""))

# ---- sec. 0.5 rules 4 and 6 --------------------------------------------------------------------------------------
R.append(("""4. **INCONCLUSIVE, INCOMPLETE, INVALID.** A failed control (sec. 4), a pin that differs at the start of the run, or a
   failed R0 gives "Test S-nu: INCONCLUSIVE (controls: ...)"; after an R0 failure nothing else runs. A job of the grid
   stage that fails, or whose worker does not restore its state, gives "Test S-nu: INCOMPLETE (...)" and no label. The
   fixed-point search is part of the decisive stage (sec. 2.6): its crash, or a search worker that does not restore its
   state, gives "Test S-nu: INCOMPLETE (...)" as well. A crash of the script is INVALID; its log is kept.""",
"""4. **INCONCLUSIVE, INCOMPLETE, INVALID.** A failed control (sec. 4), a pin that differs at the start of the run, or a
   failed R0 (a mismatch, or a job of stage R0 that fails or does not restore its state) gives "Test S-nu: INCONCLUSIVE
   (controls: ...)"; after an R0 failure nothing else runs. A job of the grid stage that fails, or whose worker does not
   restore its state, gives "Test S-nu: INCOMPLETE (...)" and no label (a failed job of the recorded variant H2-FIXED is
   recorded only). The fixed-point search is part of the decisive stage (sec. 2.6): its crash, or a search worker that
   does not restore its state, gives "Test S-nu: INCOMPLETE (...)" as well. An evaluation of the search that raises or
   returns non-finite heavy masses ends that chart point's search with status 'error'; any such error turns a decisive
   label FAIL, EMPTY or MARGINAL into "INCONCLUSIVE (search errors)" ("INCONCLUSIVE (grid short; search errors)" with
   sec. 3.2), the computed label recorded; OVERLAP and FULL stand. A crash of the script is INVALID; its log is kept."""))
R.append(("""   (the R0-failure branch); TSN_SYNTH_JOB_FAIL=j makes job j raise in its worker (the INCOMPLETE branch). So no T0""",
          """   (the R0-failure branch); TSN_SYNTH_JOB_FAIL=j makes job j raise in its worker (the INCOMPLETE branch);
   TSN_SYNTH_FP_ERROR=1 makes every evaluation of the first searched chart point raise (the search-error branch). So no T0"""))

# ---- sec. 1.1 and 1.2 --------------------------------------------------------------------------------------------
R.append(("""  this fixed-point condition to the grid's resolution: a strict pass found at M_WR,k is L1-consistent if m_L1(p) lies in
  the cell of M_WR,k (sec. 1.2).""",
"""  this fixed-point condition to the grid's resolution: a strict pass found at M_WR,k is L1-consistent if m_L1(p) lies in
  the cell of M_WR,k (sec. 1.2); the search of sec. 2.6 solves it exactly for the passes it follows."""))
R.append(("""  establish whether consistent passes exist there. The resolution (ratio 1.25, cells +-11.8 % in m_L1) is the cells'
  tolerance on the fixed point; the fixed-point search of sec. 2.6, which decides together with the cells, removes it for
  the passes found and follows passes whose link mass lies below the grid (sec. 3.2).""",
"""  establish whether consistent passes exist there. The resolution (ratio 1.25, cells +-11.8 % in m_L1) is the cells'
  tolerance on the fixed point (in the W_R mass of the exact fixed point it is +-0.112/|1 - a| in log M for heavy masses
  scaling as M^a: unbounded for near-linear chart points); the fixed-point search of sec. 2.6, which decides together
  with the cells, removes it for the passes whose search converges and follows passes whose link mass lies below the
  grid (sec. 3.2)."""))

# ---- sec. 1.3 ----------------------------------------------------------------------------------------------------
R.append(("""- **H2 [decision D2].** Test BAU declared H2 as T_RH = 1e12 GeV < T_g (zero initial abundance needs the reheating
  below gauge decoupling). Here T_RH,k = 1e12 x M_k/m_R, which keeps T_RH/T_g = 0.2877 (Test BAU's ratio) at every grid
  point. Reasons: (i) H2's defining property, reheating below gauge decoupling, holds with the same margin; (ii) the
  neglected W_R-mediated 2 -> 2 scatterings at T ~ M_2 (Test BAU sec. 1.7: off-shell rate ~1.4e-39 (T/GeV)^3 H at m_R,
  i.e. about 0.04 H at T = 3e12 GeV) grow only as 1/M_WR along the scaled history (to about 0.18 H at k = 7 [E]), whereas
  with T_RH fixed at 1e12 GeV and M_2 near 3 T_RH they would grow as M_WR^-4 (about 1.4 H at k = 4 [E]); (iii) at m_R the
  factor is exactly 1 (R0 unaffected); (iv) Test BAU-E found the m_R result robust to T_RH within a factor 2 (triplet
  content). Alternative: T_RH = 1e12 GeV fixed, H2 run only where 1e12 <= T_g/1.4 (k <= 4).""",
"""- **H2 [decision D2].** Test BAU declared H2 as T_RH = 1e12 GeV < T_g (zero initial abundance needs the reheating
  below gauge decoupling). Here T_RH,k = 1e12 x M_k/m_R, which keeps T_RH/T_g = 0.2877 (Test BAU's ratio) at every grid
  point. Reasons: (i) H2's defining property, reheating below gauge decoupling, holds with the same margin at every grid
  point; (ii) the neglected W_R-mediated 2 -> 2 scatterings (Test BAU sec. 1.7, ~1.4e-39 (T/GeV)^3 H at m_R) are
  negligible on either choice: in H2 the plasma never exceeds T_RH, where the rate is 1.4e-3 x 1.25^k H scaled and
  1.4e-3 x 1.25^(4k) H fixed (0.05 H at k = 4) (the builder's draft evaluated it at T ~ M_2, above T_RH; corrected by the
  referee, S1); (iii) at m_R the factor is exactly 1 (R0 unaffected); (iv) Test BAU-E found the m_R result robust to T_RH
  within a factor 2 (triplet content); (v) the choice is a convention: H2 passes sit at the tail boundary z_start = 3, so
  scaling T_RH lowers their producing mass and CP asymmetry by M_k/m_R relative to Test BAU's T_RH = 1e12 GeV, which can
  only remove H2 passes at the lower grid points (a bias towards FAIL or EMPTY). Hence the recorded variant H2-FIXED
  (sec. 2.7: T_RH = 1e12 GeV at grid points 1-4, where 1e12 GeV <= T_g/1.4) and the flag D2-SENSITIVE."""))
R.append(("""  mass (a pass whose heavy masses grow faster than the cap is lost at its map point and searched from its mirror point:
  sec. 2.6). Alternatives""",
"""  mass (a pass whose heavy masses grow faster than the cap lies above it at its map point; that evaluation still gives its
  link mass and the search returns below: sec. 2.6).
  Alternatives"""))

# ---- sec. 1.6 ----------------------------------------------------------------------------------------------------
R.append(("""  least MARGINAL); one at grid point 4 or below is always at or above sigma_hi (the label is then OVERLAP, or FULL). The
  FAIL reading needs every L1-consistent strict pass at grid points 0 and 1, with sigma <= sigma_lo; EMPTY needs none.""",
"""  least MARGINAL); one at grid point 4 or below is always at or above sigma_hi (the label is then OVERLAP, or FULL). The
  FAIL reading needs every cell-consistent strict pass at grid points 0 and 1, with sigma <= sigma_lo; EMPTY needs none.
- **Fixed points [referee S2].** A converged strict fixed point at M* has sum M^2 = 8 r^2 M*^2 with |r - 1| <= 2e-3, so
  x*^2/(16.06 t_K^2) < sigma <= x*^2/(7.17 t_K^2) (any spectrum: <= x*^2/(5.31 t_K^2)), x* = mu_*(M*)/M* on the same
  chain, which decreases as M* rises on [1e10 GeV, 1.25 m_R]. On Test S's primary chain (computed before the run by the
  referee and by the orchestrator, NOTES/builder_scratch/fp_thresholds.py; typed in tsn_common.FP_THRESHOLDS and
  rechecked by control R3; at r = 1, the tolerance moving each by under 0.3 %): sigma >= sigma_hi for every strict fixed
  point at M* <= 2.407e13 GeV (x* >= 3.617); sigma > sigma_lo at M* < 3.332e13 GeV (x* > 1.948); sigma < sigma_hi at
  M* > 2.969e13 GeV (x* < 2.426); sigma <= sigma_lo at M* >= 4.109e13 GeV (x* <= 1.306). The FAIL reading needs every
  converged strict fixed point at M* >= 3.332e13 GeV (a necessary condition)."""))

# ---- sec. 2.2 ----------------------------------------------------------------------------------------------------
R.append(("""  the job's cap cap_k, inside the rebinding of sec. 1.3, in one pool of eight worker processes, longest first. Every job
  returns whether its worker restored both Test BAU-L's overrides and the rebinding.""",
"""  the job's cap cap_k, inside the rebinding of sec. 1.3, in one pool of eight worker processes, longest first. Every job
  returns whether its worker restored both Test BAU-L's overrides and the rebinding. Queued with them: the 16 jobs of the
  recorded variant H2-FIXED (sec. 2.7)."""))

# ---- sec. 2.6 ----------------------------------------------------------------------------------------------------
i0 = src.index("- **Start.** Every strict pass of every grid point starts a search")
i1 = src.index("### 2.7 Recorded extras (no label depends on them)")
OLD26 = src[i0:i1]
NEW26 = """- **Start.** Every strict pass of every grid point starts a search for a W_R mass M* with m_L1(p(M*)) = M* for its chart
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

"""
R.append((OLD26, NEW26))

# ---- sec. 2.7 ----------------------------------------------------------------------------------------------------
R.append(("""- Variants of the cell-consistent label: sigma at the entry's own m_L1; tree matching (Test S's brief literal); one-loop
  running; t_K of scalar towers only (0.631760542951) [decision D16]. (FULL is not tested in the variants.)""",
"""- Variants of the cell-consistent label: sigma at the entry's own m_L1; tree matching (Test S's brief literal); one-loop
  running; t_K of scalar towers only (0.631760542951) [decision D16]. (FULL is not tested in the variants.)
- **The variant H2-FIXED [referee S1].** The four cone cards in H2 with T_RH = 1e12 GeV (Test BAU's literal H2) at grid
  points 1-4 (where 1e12 GeV <= T_g/1.4; control R3), Test BAU-L's sizes and seeds, queued with the grid stage (a failed
  variant job is recorded, not INCOMPLETE); its strict passes classified by the cells only (no fixed-point search: the
  fixed T_RH stays below the H1 band only down to M_WR = 1.82e13 GeV); Test S's rule on its cell-consistent passes, sigma
  at M_k: the recorded label "H2-FIXED (cells, k1-4)". Flag D2-SENSITIVE: that label is OVERLAP or FULL while the
  decisive label is not, or MARGINAL while the decisive label is FAIL or EMPTY."""))

# ---- sec. 3.1 ----------------------------------------------------------------------------------------------------
R.append(("""  - **FULL:** every entry has sigma >= sigma_hi, and so does the link-cap row of every grid point that carries a
    cell-consistent entry (the smallest of them is the cap-level value; fixed points carry no link-cap row, so that with
    fixed points alone FULL is not reached);""",
"""  - **FULL:** every entry has sigma >= sigma_hi, and so does the link-cap row of every grid point that carries a
    cell-consistent entry and of every converged strict fixed point ((0, 0, sqrt(8) M*) at M*; referee S7): the
    smallest of them is the cap-level value;"""))

# ---- sec. 3.2 ----------------------------------------------------------------------------------------------------
i0 = src.index("- A strict pass with m_L1 below the grid's bottom edge (8.474618e12 GeV) has its link mass below every cell.")
i1 = src.index("### 3.3 Recorded labels")
R.append((src[i0:i1],
"""- A search leaves the range at the bottom when its next W_R mass falls below 1e10 GeV; its line root is the zero of the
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

"""))

# ---- sec. 3.3 - 3.5 ----------------------------------------------------------------------------------------------
R.append(("""- The cell-consistent label alone, the branch-admissible label, the X-parity labels, the per-grid-point labels, the
  variants, the fixed-point label and the two flags of sec. 2.6, all printed in the verdict line or the log.""",
"""- The cell-consistent label alone, the branch-admissible label, the X-parity labels, the per-grid-point labels, the
  variants, the fixed-point label and the two flags of sec. 2.6, the label of the variant H2-FIXED and the flag
  D2-SENSITIVE (sec. 2.7), all printed in the verdict line or the log."""))
R.append(("""  REFORMULATION** iff it is FAIL or EMPTY; **P_U INCONCLUSIVE** otherwise. The parity labels name the X-parity
  declaration(s) under which a pass holds.""",
"""  REFORMULATION** iff it is FAIL or EMPTY; **P_U INCONCLUSIVE** otherwise (every INCONCLUSIVE head of rule 4 and
  sec. 3.2). The parity labels name the X-parity declaration(s) under which a pass holds."""))
i0 = src.index('"Test S-nu: <head> (L1-consistent set: cells and fixed points)')
i1 = src.index("## 4. Controls")
R.append((src[i0:i1],
""""Test S-nu: <head> (L1-consistent set: cells and fixed points) [n entries at {k: n, 'fixed points': n}, sigma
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

"""))

# ---- sec. 4 ------------------------------------------------------------------------------------------------------
R.append(("""  (1e-4), m_t(M_k)/m_t(m_R) against the chain's one-loop y_t ratio (5e-3), eta rising as M_k falls; fact (v): x_k on Test
  S's primary chain equal to sec. 1.6 (1e-9), with the band printed.""",
"""  (1e-4), m_t(M_k)/m_t(m_R) against the chain's one-loop y_t ratio (5e-3), eta rising as M_k falls; fact (v): x_k on Test
  S's primary chain equal to sec. 1.6 (1e-9), with the band printed; the variant H2-FIXED (its inputs equal to the grid
  point's except T_RH = 1e12 GeV <= T_g/1.4 at grid points 1-4, installed as H2 and restored; T_g/1.4 < 1e12 GeV at grid
  point 5); the fixed-point thresholds of sec. 1.6 (x at the typed masses to 1e-9, the band edges equal to sigma_hi and
  sigma_lo to 1e-9, x decreasing on a 41-point grid over [1e10, 5.65e13] GeV)."""))
i0 = src.index("  EMPTY, the smallest link-cap row for FULL, excluded flags, cells and fixed points together); (f) the grid-short rule;")
i1 = src.index("- **R0** (tsn_run.py, first stage): sec. 2.1.")
R.append((src[i0:i1],
"""  EMPTY, the smallest link-cap row for FULL, excluded flags, cells and fixed points together); (f) the grid-short rule,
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
"""))

# ---- sec. 5 ------------------------------------------------------------------------------------------------------
i0 = src.index("Written by the orchestrator on the author's instruction, after reading fact (v)")
i1 = src.index("(The scoping's prior, written before fact (v)")
R.append((src[i0:i1],
"""Written by the orchestrator on the author's instruction, after reading fact (v) (sec. 1.6) and the disclosures (sec. 0.2),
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

"""))
R.append(("""(The scoping's prior, written before fact (v): FAIL 40 %, MARGINAL 35 %, OVERLAP 25 %. The builder's stated expectation
(build report sec. 10) leaned to FAIL or MARGINAL.)""",
"""(The scoping's prior, written before fact (v): FAIL 40 %, MARGINAL 35 %, OVERLAP 25 %. The builder's stated expectation
(build report sec. 10) leaned to FAIL or MARGINAL. Draft v2's priors: FAIL 27, EMPTY 4, MARGINAL 30, OVERLAP 27, grid
short 7, failure 5 %.)"""))

# ---- sec. 6 ------------------------------------------------------------------------------------------------------
R.append(("""- **Scope of every label.** The entries are the strict passes that Test BAU-L's search, run unchanged at the grid points,
  finds. The search maximises the asymmetry, not the link:""",
"""- **Scope of every label.** The entries are the strict passes that Test BAU-L's search, run unchanged at the grid points,
  finds, and the continuations of their chart points (u, class, card, history held fixed; u_vt relative to the chart
  ceiling at each M) to a W_R mass where the link holds (sec. 2.6).
  The search maximises the asymmetry, not the link:"""))
R.append(("""  this scope; D5 stays a declared hard constraint; P_U is closed as REFORMULATION. By fact (v), this happens only if the
  consistent passes, in the cells and among the fixed points, sit at the top of the grid (the W_R masses of grid points
  0-1) or nowhere.""",
"""  this scope; D5 stays a declared hard constraint; P_U is closed as REFORMULATION. By fact (v), this happens only if the
  consistent passes sit at the top of the grid (cells of grid points 0-1, fixed points at M* >= 3.33e13 GeV) or nowhere.
  EMPTY is the weaker negative (search-limited: the scans never landed in a cell and no search converged to a strict
  pass). With D2-SENSITIVE the negative holds only under D2's scaled reheating."""))
R.append(("""- **INCONCLUSIVE (grid short).** Spectra lighter than the grid's bottom cell make the baryon asymmetry and the
  fixed-point search did not resolve some of them; a FAIL, EMPTY or MARGINAL label does not cover the W_R masses where
  they could be L1-consistent. The grid would have to be extended (a new frozen test).""",
"""- **INCONCLUSIVE (grid short).** Some strict pass may be L1-consistent at a W_R mass the test does not cover (below the
  grid and not resolved by its search, or below 1e10 GeV by its search's own extrapolation); a FAIL, EMPTY or MARGINAL
  label does not cover it. The grid or the search range would have to be extended (a new frozen test).
- **INCONCLUSIVE (search errors).** Some evaluation of the fixed-point search raised or gave non-finite heavy masses; a
  FAIL, EMPTY or MARGINAL label may miss a fixed point. The errors are listed in the record.
- **D2-SENSITIVE.** With Test BAU's literal H2 reheating (T_RH = 1e12 GeV) at grid points 1-4, cell-consistent passes reach
  a better label than the decisive one: the decisive FAIL, EMPTY or MARGINAL holds only under D2's convention."""))
R.append(("""- **The search's limits** (every label). A pass with neither its map point nor its mirror point in range is not
  searched, and a pass lost at both is not followed further; a repelling fixed point is reached only when the mirror
  point or the secant leads to it; a chart point is followed only while it stays accepted. The cells cover such spectra
  at the grid points, to the cells' tolerance. A FAIL or EMPTY is scoped accordingly.""",
"""- **The search's limits** (every label). A pass with neither its map point nor its mirror point in range is not
  searched; a chart point is followed while it exists (above the cap it still gives its link mass), and one that stops
  existing is lost after three backtracks; a repelling fixed point is reached only when the mirror point or the secant
  leads to it; a second fixed point of the same chart point is not looked for once one is found (a U-shaped g has two).
  The cells do not recover what the search misses: only other passes that the scans find inside a cell enter. A FAIL or
  EMPTY is scoped accordingly."""))

# ---- sec. 7 ------------------------------------------------------------------------------------------------------
R.append(("""- SR/scripts/tsn_run.py: the kappa tables; stage R0; the grid stage; the cells; the fixed-point search; the decisive
  label; the verdict line""",
"""- SR/scripts/tsn_run.py: the kappa tables; stage R0; the grid stage (with the variant H2-FIXED); the cells; the
  variant's label; the fixed-point search; the decisive label; the verdict line
 """))
R.append(("""  the decisive stage a few minutes; the fixed-point search about 20-60 min (Test BAU-L run 1 had 48 strict cone passes at
  m_R, so perhaps 300-400 entries in range, one exact evaluation of 2.5-10 s per entry and step; type-I-like passes
  converge in one or two steps, passes that run out of the range take up to 32). In all about 4-5 h wall (about 27 h
  CPU), up to 6-7 h if other sessions load the CPU; job""",
"""  the variant H2-FIXED about 18,100 CPU-s more (Test BAU-L run 1's H2 cone jobs: 4522 CPU-s per grid point), about
  40 min wall; the decisive stage a few minutes; the fixed-point search about 30-90 min (every strict pass is searched:
  Test BAU-L run 1 had 48 strict cone passes at m_R, so perhaps 300-500 chart points; one exact evaluation of 2.5-10 s;
  type-I-like passes converge in one or two evaluations, passes that run out of the range take a few, at most 32). In all
  about 5-6 h wall (about 32 h CPU), up to 7-8 h if other sessions load the CPU; job"""))

out = src
for old, new in R:
    n = out.count(old)
    assert n == 1, (n, old[:140])
    out = out.replace(old, new)
assert out.count('NOT FROZEN.') == 1
assert out.count('(Results follow below; nothing above this line was edited after the run.)') == 1
out.encode('ascii')
(HERE / 'protocol_draft_v3.txt').write_bytes(out.encode('ascii'))
long = [i + 1 for i, ln in enumerate(out.split('\n')) if len(ln) > 120 and not ln.startswith('|') and not ln.startswith('#')]
print('anchors applied: %d ; lines %d ; prose lines over 120 chars: %s' % (len(R), out.count('\n'), long))
