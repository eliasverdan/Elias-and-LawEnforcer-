"""Apply the author's decisions (applied by the orchestrator on the author's instruction) to the builder's draft v1:
protocol_draft_v1.txt -> protocol_draft_v2.txt.  Every anchor must occur exactly once."""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'protocol_draft_v1.txt').read_bytes().decode('ascii')
assert '\r' not in src

R = []

R.append(("""# Test S-nu: Test S's W_B criterion on heavy spectra whose leptogenesis is computed at their own link W_R mass -- protocol draft v1 (13 October 2026)

*Draft v1, written by the builder from the scoping note SR/notes/test_s_nu_2026-10-13/SCOPING.md (secs. 1.2 and 2), after
Test S (SR/RESULTS_2026-09-30_testS_superselected_D5.md, frozen 837e4481..., run 30 Sep: MARGINAL) and Test BAU-L
(SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md, frozen 9d02702f..., run 30 Sep: PASS under both X-parities).
NOT REFEREED, NOT FROZEN. The builder's proposed decisions are marked [AUTHOR DECISION Dn]; NOTES/build_report.txt lists
them with their alternatives and costs. Everything above the marker line at the end is frozen at the freeze; results are
appended below it, verdict first, deviations recorded there. SR = spectral_route_2026-09/,
NOTES = SR/notes/test_s_nu_2026-10-13/.*""",
"""# Test S-nu: Test S's W_B criterion on heavy spectra whose leptogenesis is computed at their own link W_R mass -- protocol (13 October 2026)

*Written by the builder from the scoping note SR/notes/test_s_nu_2026-10-13/SCOPING.md (secs. 1.2 and 2), after Test S
(SR/RESULTS_2026-09-30_testS_superselected_D5.md, frozen 837e4481..., run 30 Sep: MARGINAL) and Test BAU-L
(SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md, frozen 9d02702f..., run 30 Sep: PASS under both X-parities);
the builder's draft is NOTES/protocol_draft_v1.txt. Decisions are marked [decision Dn]; NOTES/build_report.txt lists them
with their alternatives and costs. The orchestrator applied them on the author's instruction ("freeze and run it"): the
builder's proposals throughout, except that D12 makes the cell-consistent passes and the converged fixed points decide
together (the builder's recommendation), the fixed-point search gains a secant and a bracket (sec. 2.6) and D11 is
refined (sec. 3.2); the priors (sec. 5) are the orchestrator's. STATUS_LINE Everything above the marker line at the end
is frozen at the freeze; results are appended below it, verdict first, deviations recorded there.
SR = spectral_route_2026-09/, NOTES = SR/notes/test_s_nu_2026-10-13/.*"""))

R.append(("""  with every M_WR-dependent input re-derived at M_WR,k. A strict pass found at M_WR,k is L1-consistent if its own
  sqrt(sum M^2/8) lies in the grid cell of M_WR,k. Its sigma is Test S's, evaluated with Test S's frozen machinery at the
  W_R mass of its leptogenesis, M_WR,k. Test S's label rule on the L1-consistent set decides.""",
"""  with every M_WR-dependent input re-derived at M_WR,k. A strict pass found at M_WR,k is cell-consistent if its own
  sqrt(sum M^2/8) lies in the grid cell of M_WR,k. Every strict pass is also followed, by exact re-evaluation of its chart
  point, to a W_R mass M* at which its leptogenesis W_R mass and its link mass agree (a converged fixed point). The sigma
  of either is Test S's, evaluated with Test S's frozen machinery at the W_R mass of its leptogenesis (M_WR,k or M*).
  Test S's label rule on the L1-consistent set, the cell-consistent passes and the converged strict fixed points
  together, decides."""))

R.append(("""  So the label is decided by where L1-consistent strict passes exist. Consistent passes only at the top of the grid give
  FAIL; any at 2.89e13 GeV or below give at least MARGINAL; any at 1.85e13 GeV or below give OVERLAP. The leptogenesis
  scan at the grid points, not the sigma arithmetic, is what the run measures.""",
"""  So the label is decided by where L1-consistent strict passes exist. Consistent passes only at the top of the grid give
  FAIL; any at 2.89e13 GeV or below give at least MARGINAL; any at 1.85e13 GeV or below give OVERLAP. A converged fixed
  point at M* obeys the same bounds with x(M*), tightened by sum M^2 = 8 M*^2. The leptogenesis scan at the grid points
  and the search that follows its passes, not the sigma arithmetic, are what the run measures."""))

R.append(("""- **Not computed before the freeze:** any T0 leptogenesis at a W_R mass other than m_R; any sigma for a spectrum that such
  a scan would produce; stage R0 at real sizes (it is the first stage of the run).""",
"""- **The orchestrator** (who applied the decisions and wrote the priors) read the scoping note, the builder's draft and
  build report, the controls and synthetic dry-run logs (their verdict lines and, in synthetic dry run 7, the fixed-point
  iterates of the coverage pass: synthetic chart points whose r = m_L1/M stayed at 0.3-0.5 while M fell by three
  decades), and Test S's and Test BAU-L's published results. It inferred, without computing, that at the chart ceiling
  (vt proportional to 1/w) a type-II-dominated heavy spectrum scales as w^2, so that its fixed point repels the map step;
  this led to the secant and the bracket of sec. 2.6 and to the refinement of D11 (sec. 3.2). It saw no T0 quantity at a
  W_R mass other than m_R. Its synthetic dry runs of the final code are listed in the freeze record.
- **Not computed before the freeze:** any T0 leptogenesis at a W_R mass other than m_R; any sigma for a spectrum that such
  a scan would produce; stage R0 at real sizes (it is the first stage of the run)."""))

R.append(("""   stage that fails, or whose worker does not restore its state, gives "Test S-nu: INCOMPLETE (...)" and no label. A crash
   of the script is INVALID; its log is kept. A crash of the recorded fixed-point iteration leaves the label standing and is
   reported.""",
"""   stage that fails, or whose worker does not restore its state, gives "Test S-nu: INCOMPLETE (...)" and no label. The
   fixed-point search is part of the decisive stage (sec. 2.6): its crash, or a search worker that does not restore its
   state, gives "Test S-nu: INCOMPLETE (...)" as well. A crash of the script is INVALID; its log is kept."""))

R.append(("""  establish whether consistent passes exist there. The resolution (ratio 1.25, cells +-11.8 % in m_L1) is the fixed point's
  tolerance; the fixed-point iteration of sec. 2.6 removes that tolerance for the passes found.""",
"""  establish whether consistent passes exist there. The resolution (ratio 1.25, cells +-11.8 % in m_L1) is the cells'
  tolerance on the fixed point; the fixed-point search of sec. 2.6, which decides together with the cells, removes it for
  the passes found and follows passes whose link mass lies below the grid (sec. 3.2)."""))

R.append(("""  half of the strict passes sit at the cap); the fixed-point iteration (sec. 2.6) follows such passes to their own link
  mass. Alternatives""",
"""  half of the strict passes sit at the cap); the fixed-point search (sec. 2.6) follows such passes to their own link
  mass (a pass whose heavy masses grow faster than the cap is lost at its map point and searched from its mirror point:
  sec. 2.6). Alternatives"""))

R.append(("""- Recorded: sigma at the entry's own m_L1 (Test S's label-A convention).""",
"""- A converged fixed point at M* (sec. 2.6): evaluate_entry(p(M*), chain, corner, m_fixed = m_gen = M*), the W_R mass of
  its leptogenesis, which is also its link mass to 0.2 %.
- Recorded: sigma at the entry's own m_L1 (Test S's label-A convention)."""))

R.append(("""### 2.6 Recorded extras (no label depends on them)

- The branch-admissible set with its label (Test S's rule; FULL condition with the cap rows).
- The X-parity subsets of the L1-consistent set, P and P o Z2^L, with their labels.
- The label of each grid point's L1-consistent entries.
- Variants of the decisive label: sigma at the entry's own m_L1; tree matching (Test S's brief literal); one-loop running;
  t_K of scalar towers only (0.631760542951) [D16]. (FULL is not tested in the variants.)
- **The fixed-point iteration [AUTHOR DECISION D12].** Every strict pass of every grid point whose m_L1 lies in
  [1e10 GeV, the grid's top edge) is iterated M <- m_L1(p(M)), starting at M = m_L1: at each iterate the same chart point
  (u, class, card, history) is evaluated exactly (Test BAU's mpmath evaluator, full bracket) with every input derived at
  M by DIP's running (sec. 1.3), through the rebinding and Test BAU-L's chart and cap at M. An entry converges when
  |m_L1(p(M))/M - 1| <= 2e-3 (then p(M*) is L1-consistent at M* = M to 0.2 %); it is lost when the point does not exist
  or is not accepted at M; it leaves the range when the next iterate falls outside [1e10 GeV, 1.25 m_R]; it is not
  converged after 8 steps. Recorded per entry: the iterates, the status, and at M* the strictness, the spectrum and
  sigma at M* (Test S's evaluate_entry with m_fixed = m_gen = M*). A chart point found at several grid points (the grid
  shares Test BAU-L's Sobol designs) is iterated once. The fixed-point label is Test S's rule on the converged strict
  fixed points (FULL not tested); also recorded, the same rule on the cell-consistent entries and the converged strict
  fixed points together (D12's alternative for the decisive label). Recorded flags: FIXED-POINT-FRAGILE (the head is
  OVERLAP or FULL, the fixed-point label is not) and FIXED-POINT-CANDIDATES (the fixed-point label is OVERLAP or FULL, the
  head is not). The grid's cells give the decisive label; the iteration removes the cells' tolerance and the dependence on where the cap
  puts the passes (sec. 9 of the build report: in the synthetic runs a quarter to a half of the strict passes sit at the
  cap; with K_A7 = 8 and D3's primary cap such passes have r >= cap_k/(sqrt 8 M_k) = 1.46, so that no cell can contain
  them).
- Per grid point:""",
"""### 2.6 The fixed-point search (decisive with the cells) [decision D12]

- **Start.** Every strict pass of every grid point starts a search for a W_R mass M* with m_L1(p(M*)) = M* for its chart
  point (u, class, card, history). At each evaluated M the same chart point is evaluated exactly (Test BAU's mpmath
  evaluator, full bracket) with every input derived at M by DIP's running (sec. 1.3), through the rebinding and Test
  BAU-L's chart and cap at M. The first evaluation is at the map point M = m_L1 (the fixed point of a spectrum whose heavy
  masses do not move with M) when it lies in [1e10 GeV, the grid's top edge), else at the mirror point M_k^2/m_L1 = M_k/r
  (the fixed point of a spectrum whose heavy masses grow as M^2) when that does; else the pass is not searched. If the
  chart point is lost at the map point, the mirror point (when in that range) is evaluated next. A chart point found at
  several grid points (the grid shares Test BAU-L's Sobol designs) is searched once, from its first occurrence in grid
  order that has a start.
- **Steps.** With g(M) = log(m_L1(p(M))/M), the pass at its grid point is the first known point (M_k, log r). After the
  first evaluation: once two known points have g of opposite signs, the next M is Illinois false position in log M inside
  the bracket (initially the newest point and the newest earlier point of the opposite sign); otherwise it is the secant
  root through the last two known points in (log M, g), moved by at most a factor 4, or the map step M <- m_L1(p(M)) when
  |dg/dlog M| < 0.05 between them.
- **Statuses.** Converged when |m_L1(p(M))/M - 1| <= 2e-3 at an evaluated M (p(M*) is L1-consistent at M* = M to 0.2 %);
  lost when the point does not exist or is not accepted at M; left the range when the next M lies outside
  [1e10 GeV, 1.25 m_R]; not converged after 32 evaluations. Every reported fixed point is an evaluated point; the step
  rules only choose where to evaluate.
- **Why these steps.** The map step reaches attracting fixed points (|dm_L1/dM| < 1 at M*: a type-I-like spectrum, whose
  heavy masses do not move with M, converges in one step) but moves away from repelling ones (heavy masses growing faster
  than M; at the chart ceiling vt is proportional to 1/w, so a type-II-dominated spectrum scales as w^2 [I]) and cycles
  around oscillating ones; the secant and the mirror point reach the former and the bracket the latter. A cap-pinned pass
  whose heavy masses grow faster than the cap is lost at its map point (above the cap); its mirror point lies below. The
  builder's draft iterated the map step alone (at most 8 steps, from passes with m_L1 in range) as a recorded extra; the
  cells decided. Making the union decisive removes the cells'
  tolerance and the dependence on where the cap puts the passes (build report sec. 9: in the synthetic runs a quarter to
  a half of the strict passes sit at the cap; with K_A7 = 8 and D3's cap such passes have r >= cap_k/(sqrt 8 M_k) = 1.46,
  so that no cell can contain them).
- **Recorded per entry:** every evaluation (M, the step type, the spectrum, r, R_lo, Delta, y_t^PS), the status, and at
  M* the strictness, the spectrum and sigma at M* (sec. 1.5). The fixed-point label (recorded): Test S's rule on the
  converged strict fixed points alone (FULL not tested). Recorded flags: FIXED-POINT-FRAGILE (the cell-consistent label is
  OVERLAP or FULL and the fixed-point label is not) and FIXED-POINT-CANDIDATES (the fixed-point label is OVERLAP or FULL
  and the cell-consistent label is not).

### 2.7 Recorded extras (no label depends on them)

- The cell-consistent label alone, and the label of each grid point's cell-consistent entries.
- The branch-admissible set with its label (Test S's rule; FULL condition with the cap rows).
- The X-parity subsets of the L1-consistent set (cells and fixed points), P and P o Z2^L, with their labels.
- Variants of the cell-consistent label: sigma at the entry's own m_L1; tree matching (Test S's brief literal); one-loop
  running; t_K of scalar towers only (0.631760542951) [decision D16]. (FULL is not tested in the variants.)
- Per grid point:"""))

R.append(("""### 3.1 The decisive label: the L1-consistent set [AUTHOR DECISION D6, D17]

- Test S's rule (its sec. 3.1, thresholds inclusive) on the union of the L1-consistent entries of every grid point:
  - **FULL:** every entry has sigma >= sigma_hi, and so does the link-cap row of every grid point that carries an entry
    (the smallest of them is the cap-level value);""",
"""### 3.1 The decisive label: the L1-consistent set [decisions D6, D12, D17]

- Test S's rule (its sec. 3.1, thresholds inclusive) on the L1-consistent set: the cell-consistent entries of every grid
  point (sigma at M_k) and the converged strict fixed points (sigma at M*) together. A chart point that is both enters
  twice (n counts rows); the label depends only on the extreme sigma values, so the double count changes no label.
  - **FULL:** every entry has sigma >= sigma_hi, and so does the link-cap row of every grid point that carries a
    cell-consistent entry (the smallest of them is the cap-level value; fixed points carry no link-cap row, so that with
    fixed points alone FULL is not reached);"""))

R.append(("""### 3.2 Grid short [AUTHOR DECISION D11]

- If some strict pass at some grid point has m_L1 below the grid's bottom edge (8.474618e12 GeV), the grid does not cover
  every W_R mass at which an observed spectrum could be L1-consistent. Then a decisive label FAIL, EMPTY or MARGINAL is
  reported as "INCONCLUSIVE (grid short)" with the computed label recorded ("labels computed (not a verdict)"); OVERLAP and
  FULL stand.""",
"""### 3.2 Grid short [decision D11, refined]

- A strict pass with m_L1 below the grid's bottom edge (8.474618e12 GeV) has its link mass below every cell. It is
  resolved if its chart point's search (sec. 2.6) ended converged (a strict fixed point then enters the decisive label),
  lost or left the range, and unresolved if the search ended not converged or was not started (m_L1 < 1e10 GeV). If some
  such pass is unresolved, the grid does not cover every W_R mass at which a spectrum that the search finds could be
  L1-consistent: a decisive label FAIL, EMPTY or MARGINAL is then reported as "INCONCLUSIVE (grid short)" with the computed
  label recorded ("labels computed (not a verdict)"); OVERLAP and FULL stand.
- The builder's draft counted every pass below the grid. Refined because the search now follows those passes: a pass
  whose search leaves the range (its link mass below its W_R mass at every evaluated M, since a sign change would have
  bracketed a root inside the range) or is lost is not L1-consistent anywhere the test covers."""))

R.append(("""- The branch-admissible label, the X-parity labels, the per-grid-point labels, the variants and the fixed-point
  iteration of sec. 2.6, all printed in the verdict line or the log.""",
"""- The cell-consistent label alone, the branch-admissible label, the X-parity labels, the per-grid-point labels, the
  variants, the fixed-point label and the two flags of sec. 2.6, all printed in the verdict line or the log."""))

R.append(("""### 3.4 P_U [AUTHOR DECISION D14]""", """### 3.4 P_U [decision D14]"""))

R.append(("""| SR/scripts/dip_common.py (imported by R3 and the fixed-point iteration) |""",
          """| SR/scripts/dip_common.py (imported by R3 and the fixed-point search) |"""))

R.append(("""### 3.5 Verdict line

"Test S-nu: <head> (L1-consistent set) [n entries at grid points {k: n}, sigma min/median/max, link-cap sigma, capped n,
excluded n] ; X-parity P: <label> (n) ; X-parity P o Z2^L: <label> (n) ; grid: k<k> M_WR <M>: strict n [L-II n, L-II-U n,
L-II-Y n, L-II+ n] unique n, consistent n, branch n, lighter n (below grid n) (above grid n), best sigma x ; ... ; R0 PASS
(n exact points, max deviation d) ; grid short: yes|no ; fixed points (recorded): <label> (n converged strict fixed
points, sigma max, n converged of m iterated, statuses) ; recorded: branch-admissible <label> (n) ; sigma at own L1
<label> ; tree matching <label> ; one-loop <label> ; t_K scalar towers <label> ; <P_U> ; reading: <sec. 6>" [; labels
computed (not a verdict): L1-consistent <label>] [; FIXED-POINT-FRAGILE] [; FIXED-POINT-CANDIDATES]. "Test S-nu:
INCONCLUSIVE (controls: ...)" and "Test S-nu: INCOMPLETE (...)" as rule 4.""",
"""### 3.5 Verdict line

"Test S-nu: <head> (L1-consistent set: cells and fixed points) [n entries at {k: n, 'fixed points': n}, sigma
min/median/max, link-cap sigma, capped n, excluded n] ; cells alone (recorded): <label> (n) ; X-parity P: <label> (n) ;
X-parity P o Z2^L: <label> (n) ; grid: k<k> M_WR <M>: strict n [L-II n, L-II-U n, L-II-Y n, L-II+ n] unique n,
consistent n, branch n, lighter n (below grid n) (above grid n), best sigma x ; ... ; R0 PASS (n exact points, max
deviation d) ; grid short: yes (n strict passes below E GeV, m not resolved by the fixed-point search) | no (n strict
passes below E GeV, all resolved by the fixed-point search) | no ; fixed points: <label> (n converged strict fixed points,
sigma max, n converged of m searched, repeated chart points merged, statuses) ; recorded: branch-admissible <label> (n) ;
sigma at own L1 <label> ; tree matching <label> ; one-loop <label> ; t_K scalar towers <label> ; <P_U> ; reading:
<sec. 6>" [; labels computed (not a verdict): L1-consistent <label>] [; FIXED-POINT-FRAGILE] [; FIXED-POINT-CANDIDATES].
"Test S-nu: INCONCLUSIVE (controls: ...)" and "Test S-nu: INCOMPLETE (...)" as rule 4."""))

R.append(("""  EMPTY, the smallest link-cap row for FULL, excluded flags, cells and fixed points together); (f) the grid-short rule;
  (g) the P_U mapping; (h) deduplication with X-parity merging; (i) the verdict line on six hand-built results and the
  two fixed-point flags; (j) the R0 comparison on Test BAU-L's synthetic dry record: itself passes (deviation 0); a
  spectrum changed by 1e-9, a dropped exact point, a strict-count change and a missing job are refused; (k) the
  chart-point key and the fixed-point update on hand-built results (converged in one step and in two, a runaway leaving
  the range, a lost point, an oscillation not converged in 8 steps).""",
"""  EMPTY, the smallest link-cap row for FULL, excluded flags, cells and fixed points together); (f) the grid-short rule;
  (g) the P_U mapping; (h) deduplication with X-parity merging; (i) the verdict line on seven hand-built results (with
  passes below the grid resolved and unresolved) and the two fixed-point flags; (j) the R0 comparison on Test BAU-L's
  synthetic dry record: itself passes (deviation 0); a spectrum changed by 1e-9, a dropped exact point, a strict-count
  change and a missing job are refused; (k) the chart-point key, the fixed-point search on hand-built results (converged
  in one step and in two; a runaway leaving the range; a lost point; a discontinuous oscillation not converged in 32
  evaluations; a continuous map that cycles under the map step, bracketed and converged; a repelling root reached by the
  secant; a slow descent at r = 0.8 leaving the range after 29 evaluations) and the grid-short count of sec. 3.2."""))

R.append(("""## 5. Priors

Left for the author, to be written after reading fact (v) (sec. 1.6) and the disclosures (sec. 0.2) and before the freeze:

| outcome | prior |
|---|---|
| R0 PASS | [author] |
| L1-consistent strict passes at grid points 0-1 only (FAIL or EMPTY reachable) | [author] |
| some L1-consistent strict pass at grid point 2 or 3 | [author] |
| some L1-consistent strict pass at grid point 4 or below (OVERLAP guaranteed by fact (v)) | [author] |
| head label: FAIL / EMPTY / MARGINAL / OVERLAP / FULL / INCONCLUSIVE (grid short) | [author] |
| X-parity of an OVERLAP: P / P o Z2^L / both | [author] |
| FIXED-POINT-FRAGILE given OVERLAP | [author] |
| INCONCLUSIVE (controls), INCOMPLETE or INVALID | [author] |

(The scoping's prior, written before fact (v): FAIL 40 %, MARGINAL 35 %, OVERLAP 25 %.)""",
"""## 5. Priors

Written by the orchestrator on the author's instruction, after reading fact (v) (sec. 1.6) and the disclosures (sec. 0.2),
before the freeze. The consistent-pass rows count cells and fixed points together, by the W_R mass of the pass.

| outcome | prior |
|---|---|
| R0 PASS | 95 % |
| L1-consistent strict passes only at W_R masses of grid points 0-1 (FAIL or MARGINAL; FAIL needs every sigma <= sigma_lo) | 45 % |
| some L1-consistent strict pass at the W_R masses of grid points 2-3 (2.07e13-3.23e13 GeV) and none lower | 30 % |
| some L1-consistent strict pass at 2.07e13 GeV or below (grid point 4 or lower: OVERLAP by fact (v)) | 15 % |
| no L1-consistent strict pass (EMPTY) | 5 % |
| head label: FAIL 27 % / EMPTY 4 % / MARGINAL 30 % / OVERLAP 27 % / FULL < 1 % / INCONCLUSIVE (grid short) 7 % | |
| INCONCLUSIVE (controls), INCOMPLETE or INVALID | 5 % |
| X-parity of an OVERLAP: P 70 % / P o Z2^L 10 % / both 20 % | |
| FIXED-POINT-FRAGILE given OVERLAP | 20 % |
| FIXED-POINT-CANDIDATES given OVERLAP | 30 % |

(The scoping's prior, written before fact (v): FAIL 40 %, MARGINAL 35 %, OVERLAP 25 %. The builder's stated expectation
(build report sec. 10) leaned to FAIL or MARGINAL.)"""))

R.append(("""  consistent passes sit at the top of the grid (grid points 0-1) or nowhere.""",
"""  consistent passes, in the cells and among the fixed points, sit at the top of the grid (the W_R masses of grid points
  0-1) or nowhere."""))

R.append(("""  caveats: one-loop corrections to the twisted masses (3-10 %, scoping sec. 1.1(a)), brane-localised X terms (scoping
  sec. 3), the moduli of K and the tunnelling out of the W_B sector (Test S R7), the cell tolerance (the fixed-point
  iteration), and T0 at the W_R mass rather than at mu_* (sec. 1.3).""",
"""  caveats: one-loop corrections to the twisted masses (3-10 %, scoping sec. 1.1(a)), brane-localised X terms (scoping
  sec. 3), the moduli of K and the tunnelling out of the W_B sector (Test S R7), the cell tolerance when the OVERLAP rests
  on cells alone (FIXED-POINT-FRAGILE), and T0 at the W_R mass rather than at mu_* (sec. 1.3)."""))

R.append(("""- **INCONCLUSIVE (grid short).** Spectra lighter than the grid's bottom cell make the baryon asymmetry; a FAIL, EMPTY or
  MARGINAL label does not cover the W_R masses where they could be L1-consistent. The grid would have to be extended
  (a new frozen test).
- **FIXED-POINT-FRAGILE.** The OVERLAP (or FULL) rests on cell-consistent entries, but the converged strict fixed points
  do not reach sigma_hi: the pass is a feature of the grid's discretisation, not of an exact fixed point; reported with
  the label, which stands.
- **FIXED-POINT-CANDIDATES.** Exact fixed points (leptogenesis at the spectrum's own link mass to 0.2 %) pass strictly
  with sigma >= sigma_hi although no cell of the grid holds such a pass: the frozen label stands, and the reading states
  that consistent candidates exist outside the cells' reach (typically passes the cap pushed out of their cell).""",
"""- **INCONCLUSIVE (grid short).** Spectra lighter than the grid's bottom cell make the baryon asymmetry and the
  fixed-point search did not resolve some of them; a FAIL, EMPTY or MARGINAL label does not cover the W_R masses where
  they could be L1-consistent. The grid would have to be extended (a new frozen test).
- **FIXED-POINT-FRAGILE.** The OVERLAP (or FULL) rests on cell-consistent entries; no converged strict fixed point
  reaches sigma_hi: the pass is resolved only to the cells' tolerance (+-11.8 % in m_L1), not at an exact fixed point.
  Reported with the label, which stands.
- **FIXED-POINT-CANDIDATES.** The OVERLAP (or FULL) rests on converged strict fixed points (leptogenesis at the
  spectrum's own link mass to 0.2 %); no cell of the grid holds a pass with sigma >= sigma_hi (typically passes the cap
  pushed out of their cell). Reported with the label, which stands.
- **The search's limits** (every label). A pass with neither its map point nor its mirror point in range is not
  searched, and a pass lost at both is not followed further; a repelling fixed point is reached only when the mirror
  point or the secant leads to it; a chart point is followed only while it stays accepted. The cells cover such spectra
  at the grid points, to the cells' tolerance. A FAIL or EMPTY is scoped accordingly."""))

R.append(("""  fixed-point evaluation); the R0 comparison; the decisive stage (cells, classification, sigma rows, labels, grid short,
  P_U, readings, the verdict line).""",
"""  fixed-point evaluation and the search steps); the R0 comparison; the decisive stage (cells, classification, sigma
  rows, labels, grid short, P_U, readings, the verdict line)."""))

R.append(("""- SR/scripts/tsn_run.py: the kappa tables; stage R0; the grid stage; the decisive stage; the fixed-point iteration; the
  verdict line""",
"""- SR/scripts/tsn_run.py: the kappa tables; stage R0; the grid stage; the cells; the fixed-point search; the decisive
  label; the verdict line"""))

R.append(("""  its longest job (about 2800 s); the grid stage is 7 x 11,188 = 78,300 CPU-s on eight workers, about 9,800-10,500 s;
  the decisive stage a few minutes; the fixed-point iteration about 10-20 min (Test BAU-L run 1 had 48 strict cone
  passes at m_R, so perhaps 300-400 entries in range, one exact evaluation of 2.5-5 s per entry and step, most entries
  done in one or two steps). In all about 4 h wall (about 26 h CPU), up to 5-6 h if other sessions load the CPU; job""",
"""  its longest job (about 2800 s); the grid stage is 7 x 11,188 = 78,300 CPU-s on eight workers, about 9,800-10,500 s;
  the decisive stage a few minutes; the fixed-point search about 20-60 min (Test BAU-L run 1 had 48 strict cone passes at
  m_R, so perhaps 300-400 entries in range, one exact evaluation of 2.5-10 s per entry and step; type-I-like passes
  converge in one or two steps, passes that run out of the range take up to 32). In all about 4-5 h wall (about 27 h
  CPU), up to 6-7 h if other sessions load the CPU; job"""))

out = src
for old, new in R:
    n = out.count(old)
    assert n == 1, (n, old[:120])
    out = out.replace(old, new)
n_ad = out.count('[AUTHOR DECISION ')
out = out.replace('[AUTHOR DECISION ', '[decision ')
assert 'AUTHOR DECISION' not in out
out = out.replace('STATUS_LINE', 'NOT REFEREED, NOT FROZEN.')
assert out.count('(Results follow below; nothing above this line was edited after the run.)') == 1
out.encode('ascii')
(HERE / 'protocol_draft_v2.txt').write_bytes(out.encode('ascii'))
print('anchors applied: %d ; [AUTHOR DECISION -> [decision: %d ; lines %d' % (len(R), n_ad, out.count('\n')))
