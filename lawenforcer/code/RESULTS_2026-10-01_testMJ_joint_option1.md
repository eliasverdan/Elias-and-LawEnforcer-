# Test M-J: the joint option-1 check -- an existential map of the multiple-point fit with an X_L share in the light Higgs -- frozen protocol (1-6 October 2026)

*Written from the author's design brief (`notes/test_mj_2026-10-01/design_brief.txt`) for "the next natural step" after
Tests M-Sigma, BAU-L and S (`notes/outside_dynamics_2026-09-30/SCOPING.md` sec. 4). The builder derived the new matching
(`notes/test_mj_2026-10-01/derivations.txt`, checked by `deriv_checks.py`) and built the scripts
(`notes/test_mj_2026-10-01/build_report.txt`: the design issues I-1 to I-17 and the referee's rounds in its secs. 3,
9-13). This text (v6, final before the freeze) carries the author's decisions on the referee's round 1
(`notes/test_mj_2026-10-01/referee_r1.txt`: C1-C3, M1-M3, m1-m12), round 2 (`referee_r2.txt`: C1, M1-M3, m1-m10) and
round 3 (`referee_r3.txt`: READY; m1-m6): the test is an existential map over the admissible declarations with frozen
robustness qualifiers; the seesaw target is the least-admixed pass's own third-family type-I share T_33, with the
heaviest-RH-neutrino reading T_M3 recorded as the variant VM3; both truncation readings of f_L are in the map; on the
FAIL and INCONCLUSIVE paths every map cell is censused, so that a JOINT-FAIL certifies the existential claim; and the
real run is driven by `scripts/msj_drive.py` (sec. 6). [ACCEPTED READING] marks a detail the decisions left open, as
the builder implemented it and the author confirmed it (6 October 2026), with I-17 (the anchor's continuation, sec.
1.1), the scheduling hint (sec. 6), the qualifier Q7, the target T_33, the revised priors and T_u3's record convention
(sec. 0.3); C-thr's estimate is an [ACCEPTED ESTIMATE].
Frozen before any computation of its decisive quantities.*

*It uses Test M-Sigma's central member, engine, fit rule and census unchanged, and adds one declared code path: the
two-doublet matching at the light-Higgs threshold (secs. 0.2 rule 4, 0.3). Everything above the marker line at the end
of this protocol is frozen. Results are appended below it.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Test M-Sigma** (`RESULTS_2026-09-30_testMSigma_mpp_sigma_closure.md`) SURVIVES: with the complex (15,2,2) Sigma that
  the fitted n needs, the multiple-point-plus-parity fit reproduces (M_h, M_t) on its central member (Sigma throughout
  the PS region) in W_exp = [10^15.25, 10^16.53] GeV (edge-limited), with n* = 1.26-1.73 and M_t = 172.29-173.11 GeV
  there. Its light Higgs is one doublet: the bidoublet column phi_u.
- **Test BAU-L** (`RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md`) passes in the doublet content only with a
  left-doublet vev w_L: the light Higgs is partly the lepton doublet chi of X_L, h = cos(theta) phi_u + sin(theta) chi,
  sin^2(theta) = |w_L|^2/v^2. Option 1's card is V6-L, pooled with the L-II union and L-II+. Its strict passes have
  sin^2(theta) >= s_min = 0.13169759452656368 (H1: 9 passes, 0.13169759452656368 to 0.5135206948707665; H2: 49 passes,
  0.1802-0.9833; `results/baul_run_run1.json`, verdict['V6-L pooled']['strict_records']; control K2). The least-admixed
  pass is H1's L-II+ point (class 11, w_L = 89.3 GeV). s_min is a **sampled** minimum: the next H1 pass lies at 0.2523,
  H2's least at 0.1802, and BAU-L's polish does not bound the minimal admixture (m4).
- **The question.** Is there an admissible declaration under which the multiple-point fit and BAU-L's least-admixed pass
  coexist -- the light Higgs carrying the pass's X_L share s_min, and the seesaw target set to the pass's own third-family
  type-I share T_33 -- and how robust is the answer across the admissible set? The admissible set is the heavy doublet's
  mass kappa_H on a frozen grid spanning BAU-L's allowed range, times the two truncation readings of f_L (sec. 0.3).
- **What the test isolates.** The cost of the X_L share in the (M_h, M_t) fit: the cos(theta) factor of the light Higgs's
  Yukawas, the quartic along the light direction (with the chi pieces and the modified exchange of the heavy radial
  mode), and the seesaw target with the physical Dirac mass and the pass's own third-family type-I share. It does not
  test the vacuum
  structure, which is a declared input (sec. 0.4), nor the stability of the X_L directions in the truncated model
  (caveat C-qL).
- **What a label is.** A JOINT-PASS says that some admissible declaration has a target; its qualifiers say which -- the
  joint is possible at least under those declarations, and the cells without a target are not excluded where no census
  ran (a curve follows one branch per point; dry run 19). A JOINT-FAIL says that no grid declaration has a target,
  certified by the census of every map cell (each cell's full scan over n); it excludes the least-admixed sampled pass,
  not every pass, and only on the kappa_H grid (between grid values a fold can move a root, F6 in dry run 18).

### 0.2 Rules

1. **Freezing.** The sha256 of this file's raw bytes up to and including the marker line is set in
   `scripts/msj_common.py` (EXPECTED_SHA) at the freeze. Every script checks it at start-up. Until then EXPECTED_SHA is
   'TO_BE_FROZEN', and every real run refuses to start. The sha256 of the four scripts (`msj_common.py`,
   `msj_controls.py`, `msj_run.py`, `msj_drive.py`) and of `qos_set.py` at the freeze is recorded with the results; any
   later change of one of them is a deviation (m11).
2. **Files.**
   - Scripts `scripts/msj_common.py`, `scripts/msj_controls.py`, `scripts/msj_run.py` and the real-run driver
     `scripts/msj_drive.py` (sec. 6; referee r3's m3).
   - Logs `results/msj_<job>_runN_output.txt`: a tee of stdout and stderr, in ASCII, one per run. An existing log of the
     same run number is never overwritten; failed runs are kept. Every log prints the sha256 of its script and of
     `msj_common.py`. The jobs: controls; curve_<key> (sec. 1.1); census_<cell>_<part> (stage 1b; sec. 1.5); plan<i> (the
     schedule's state, a driver's aid, numbered plan1, plan2, ... within a run; no label depends on it); collect (once
     per run number, at the end).
   - Records `results/msj_<job>_runN.json` (never overwritten) and `results/msj_<job>.json` (the latest run; the schedule
     and collect read these).
   - Checkpoints `results/msj_census_<cell>_<part>_runN_checkpoint.jsonl`: append-only, a header line and one line per
     finished census point.
   - The driver's files `results/msj_drive_runN_log.txt` (every launch and exit), `msj_drive_runN_events.jsonl`,
     `msj_drive_runN.json` (its summary) and `msj_drive_runN_<job>_console.txt` (each job's console output), never
     overwritten.
3. **Imported code, unchanged, with its sha256 checked at start-up (K1):**
   - `pt_engine.py` 726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777
   - `pl_common.py` d3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e
   - `jl_common.py` 125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69
   - `mp_common.py` 9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0
   - `pbm_common.py` 5fd41f32b0da041d764d86a754b832f4b0ab62e1887ad4ecf6c7e5aacaa49ef9
   - `msig_common.py` 284543b46dde90ad0eb36c9e462da50221cac385f8be94c12b16005280ae23e4: Test M-Sigma's shared code. Its
     import has no file access, no output and no hash check; it installs M-Sigma's disclosed rebindings R1-R7 and its
     content registration R4 (rule 4), which are M-Sigma's fit machinery. Used unchanged: the central member, the
     starting guess, the anchor attempts, the fit rule (the map's validated rule with the range [0.25, 6.0] and item 2,
     R7's damped solve), the census, the coverage rule, the windows and M-Sigma's label rules (member_summary). Its
     startup(), save(), out_path(), load_out(), checkpoint and control-gate functions are not called.
   - `dt2_quartics.py` fcc2e27f7d6a9fe832da39db59dd86e5e369eac7e1767be6025f0d2be9f1b859: T2's 46-field one-loop machinery.
   - `bau_common.py` 06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da: Test BAU's shared code (as pinned by
     Test BAU-L); imported by `msj_controls.py` only, for K14 (T_33, T_M3, the ladder's targets and T_u3's record). Its
     import has two process-local side effects (referee r2's m7): it opts the controls process out of Windows' power
     throttling (bau_common lines 34-51, POWER_THROTTLING_OFF) and sets single-thread BLAS environment pins (line 28)
     after numpy is loaded, which then have no effect. Neither changes a number.
   - The launcher utility `qos_set.py` (sec. 6, step 0; not imported by any script; its sha256 is recorded at the freeze):
     979e4dcbc872896e4ff8676d1bc882907ad1ffc956d1393d2e9ee3dcd6c8671e.
   - Pinned for provenance (not imported): `ld_run.py` 1a2813444a137cd4f5130f3cd85a2d5a66979a31dad9a700c0c7936df82026ed
     (the source of R7's verbatim copy inside msig_common) and `dt4_match.py`
     3dcbb0068e441c9b13d66e59c9401d7298a4acb0b7b0224f3dd0e14b9c153596 (the source of the copied 22-coupling integrator
     and cache loading).
   - None of the pinned modules' startup() is called.
   - **Copied, marked in `msj_common.py`:** dt4_match.run_quartics (as run22: T2's/T4's integrator, DOP853, rtol 1e-10,
     atol 1e-13, generalised to a given PS segment and f_L mode); dt4_match.machinery's cache loading (load only);
     msig_common's start-up, output guard, records, checkpoints and control gate (with M-J's names and switches);
     msig_run.py's curve and census loops.
   - **New code:** beta22, a vectorised copy of dt2_quartics.Beta.beta (K3); the matching (light_quartic); the
     light-direction multiple-point residual (R13); the map, the schedule, the labels and the qualifiers (sec. 1.3, 3:
     cell_info, census_cell_info, path_of, bstar_pass, bstar_fail, census_order, census_queue, census_label,
     joint_label, q1_map, q2_truncation, q4_phid, q4_census, q6_cells, ladder_coverage, schedule, plan_jobs; Q7:
     strain_roots, q7_kill, q7_window, q7_closest); annotate_roots (R11's log on item 2's and the census's root
     summaries); the rule variant RV-c-light; compare_curves; the anchor's continuation (I-17: target_path, kappa_path,
     _start_fit, _secant_step, anchor_continuation; sec. 1.1); the real-run driver `msj_drive.py` (sec. 6).
4. **Run-time rebindings** (this process only; disclosed in `msj_common.py`'s docstring):
   - Inherited from msig_common (M-Sigma's rule 0.2.4): R1 upper_start -> pl_upper_start; R2 swap_content; R3 the Sigma
     threshold wrapper (a pure pass-through for the central member, which has no threshold); R4 content keys; R5, R6
     record-only wrappers; R7 the damped solve.
   - **R8, the two-doublet matching** (sec. 0.3). pt_engine.down_run is replaced by down_run_mj, a pure pass-through
     unless an M-J matching context is set and the down-run is a Q down-run (planck quartics). In the context it is the
     engine's non-v3 branch line for line, except the SM boundary at the matching scale: y_t^SM = cos(theta) y_t^PS and
     lambda^SM = lambda_light(theta). The v3 branch and threshold members are refused.
   - **R9.** pt_engine.diagnostics: for an M-J trajectory, m_nu3 is multiplied by cos^2(theta) (the physical Dirac mass)
     and by 0.050 eV/target, so that Q's unchanged residual imposes m_nu3^phys = the declared target (T_33 for the map,
     0.050 eV for G0 and V050, T_M3 for VM3, the rung's T_33 for the ladder, the interpolated target for G1 and G2); the
     full-running
     diagnostics are added: on [m_R, k_tr) the minima of Phi's quartic and of the light-direction tree quartic (with
     log10 mu and ln(k_tr/mu) of the latter), the X_L directions' own minimum (c_tL + c_qL) and the ratio of the two (m6),
     Q4's phi_d diagonal mass^2 and the kappa_H at which it turns positive (m10), the minimum of lambda_s, max |c_k|.
   - **R10.** mp_common.consistency: for an M-J trajectory, (b), (c) and (d) as in sec. 0.3 ((c) on Phi's quartic); the
     light-direction flags of RV-c-light recorded; the engine's flags kept.
   - **R11, record only.** msig_common.point_record_x adds the matching record to every point record and logs each
     point's light-direction consistency, so that item 2's root summaries can be annotated for RV-c-light.
   - **R12, the coverage range.** msig_common.CAP_HI 18.25 -> 19.50: M-Sigma's coverage rule (the cap of 4 unexplored
     points, the neighbour rule) covers the census range 15.25-19.50 of the three-part census. K10 restores M-Sigma's
     range to reproduce M-Sigma's record. (Accepted by the author.)
   - **R13, the light-direction multiple-point residual** (VMPP-light only): pl_common.run_point -> run_point_mj, a pure
     pass-through unless the M-J context asks for the light-direction reading; then Q's fourth residual is
     -beta_light(k_tr)/box_h. K13 checks it.
   - No other rebinding is made.
5. **The control gate.** Every job of `msj_run.py` aborts unless the controls record of the same run number records
   every control (K1-K14) passing, and was made under the same prefix by the same `msj_common.py`.
   - K7b and K12 compute with Sigma at theta = 0; in a real run they run in the controls job, before the decisive jobs.
   - A K12 solve that does not converge is "not evaluable (solver)"; it passes the gate, and K12's status is printed
     next to the verdict.
6. **Deviations** from this protocol are recorded in the results, with the reason. Outputs outside secs. 1.1-1.5 may be
   reported, but they change no label.
   - A code failure (status 'exception', or a failed solve that recorded a code-type exception; M-Sigma's rule 0.2.6)
     in a map curve gives that cell no outcome (Q1 lists it); with no map target, any such failure makes the label
     INCONCLUSIVE unless the census of every map cell finds a target elsewhere (sec. 1.3; referee r3's m2). A code
     failure in a census makes that census declaration INCONCLUSIVE (M-Sigma's rules) and voids the cell's outcome,
     whatever the census found at its other points -- as a code failure does for a curve (referee r3's m1;
     msj_common.census_cell_info). A code failure in a stage-2 curve gives it no outcome (printed); it changes no label.
   - A job the schedule does not call for is refused by a pre-check before its log is opened, so its run number stays
     free (m3); the strict check after start-up repeats it.
   - A job that crashes is not retried under its run number: its log is kept. It is rerun with a new run number N'
     (after `msj_controls.py --run N'`): `msj_drive.py --run N' --resume N` launches only the jobs whose records are
     missing, a census part with a checkpoint of run N taking over its finished points (`--resume N`); each such launch
     is a recorded deviation. The schedule and collect read the latest record of each job (checked for the prefix, the
     mode, the k grid, the switches and the declaration) and print its run number; collect records job records from more
     than one run number as a deviation. A collect run made before every job had finished (verdict INCOMPLETE) is
     repeated with a new run number.
   - **In a real run no log, record, checkpoint or driver file is moved, renamed or deleted, least of all to reuse its
     run number** (referee r3's m5): a broken job is rerun under a new run number, after a controls run of that number.
     (Between dry runs the builder moved superseded latest records aside; build report secs. 11-13.)
7. **Runtime.** The Codex CPython 3.12 runtime (3.12.14; numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0 from
   `scripts/_deps`), run from `scripts/` with PYTHONIOENCODING=utf-8.
8. **Development switches** (a real run refuses all of them):
   - MSJ_DRY=1: output only to `notes/test_mj_2026-10-01/dry/`, never to `results/`;
   - MSJ_NO_SIGMA=1: Sigma removed (content LRT); a dry run of `msj_run.py` refuses to start without it;
   - MSJ_GRID: a subset of the k grid (curves and census);
   - MSJ_THETA0_SIGMA=1 (dry controls only): run K7b and K12 (Sigma at theta = 0);
   - MSJ_FORCE_PATH=pass|fail (dry only): the schedule takes that path after stage 1 whatever the map's outcomes (it acts
     on the schedule alone: curve and census records made under one forced path may be read under another).
   - The blindness guard: in a dry run, any Q down-run whose content carries a (15,2,2) multiplet raises (a
     BaseException) if the matching context has sin^2(theta) > 0, or if MSJ_THETA0_SIGMA is not set.
   - M-Sigma's own switches (MSIG_*) must be unset (they change msig_common at import); every script refuses them.
   - `msj_drive.py` refuses every development switch unless it is given `--dry`; with `--dry` it needs MSJ_DRY=1 and
     MSJ_NO_SIGMA=1 and refuses MSJ_THETA0_SIGMA (sec. 6).

### 0.3 The model (declared)

- **Content and engine.** Test M-Sigma's central member: LRT plus a complex Sigma throughout the PS region (content key
  'LRT+S', a plain content swap), Test M's engine with M-Sigma's rebindings, and M-Sigma's fit rule, census and coverage
  rule, unchanged except for the matching at the light-Higgs threshold and R12. M-Sigma's protocol secs. 0.3 (its
  truncations and caveats C-r, C-q, C-2L), 1.1-1.3 and 1.6 apply.
- **Fields and the light Higgs** (derivations sec. 1). phi_u is the bidoublet column paired with the nu_R direction of
  X_R (Test M's h_u); chi = X_L[3,:]^dag is the lepton row of X_L, the doublet with phi_u's quantum numbers. The light
  doublet is h = cos(theta) phi_u + sin(theta) chi and the heavy one H = -sin(theta) phi_u + cos(theta) chi, of mass M_H.
- **The two-doublet matching at the matching scale (m_R)** (derivations secs. 2-4; the referee re-derived it, P1-P5):
  1. **Yukawas.** X_L has no renormalisable Yukawa coupling, so y_t^SM(m_R) = cos(theta) y_t^PS(m_R), and the light
     Higgs's Dirac neutrino coupling is cos(theta) y_nu^PS.
  2. **The light quartic.** The 22 quartics of the LRT content run at one loop from zero at k_tr to the matching scale
     along each down-run's PS segment (T4's integrator, the declared f_L reading); then lambda_tree = c^4 c_Phi1 +
     s^4 (c_tL + c_qL) + c^2 s^2 (c_pi1L + c_pi2L); lambda_hs^eff = [c^2 (c_pi1R + c_pi2R) + s^2 (c_rho + c_rhop)]/2 -
     kappa_H c^2 s^2 g_R(m_R)^2/4; lambda_s = c_tR + c_qR; lambda_light = lambda_tree - (lambda_hs^eff)^2/lambda_s (the
     tree exchange of the heavy radial mode sigma of X_R; the last term of lambda_hs^eff is the sigma vertex of the mixing
     term itself; kappa_H = k M_H^2/m_R^2 with k = 1 for the trilinear mu_Phi).
  3. **Gauge couplings** and everything else: the engine's tree matching (the PS-segment Weinberg running keeps the
     engine's prescription; the author's I-14). The heavy doublet's exchange contributes O(v^2/M_H^2): neglected.
- **The seesaw target: T_33** (the author's correction of 6 October 2026, replacing v4's u3 projection; referee r1's C2).
  Test M's one-family target with the physical Dirac mass (m_nu3 = cos^2(theta) x the engine's formula) is set to the
  least-admixed pass's third-family type-I seesaw share:
  - T_33 = 0.050 eV x |(m_I)_33|/m3, with m_I = m_D (w G)^-1 m_D^T the type-I part of the pass's light matrix
    m_nu = m_I + m_II at m_R in Test BAU's P-type seesaw (T0's m_D at n = 1 -- the physical Dirac masses, already carrying
    cos(theta); m_II = vt G^*), (m_I)_33 taken in the basis where T0's m_D is diagonal (m_D = V^dag diag(D) V, so
    (V m_I V^T)_33 = D_3^2 [V (wG)^-1 V^T]_33, with D_3 the engine's one-family Dirac mass), and m3 the largest light mass
    of m_nu.
  - Why: the engine's one-family target exists to fix M_N through the third family's seesaw, m_D3^2 [(wG)^-1]_33. With
    T0's hierarchical m_D the type-I matrix is nearly rank one along the third direction, so the u3 projection multiplies
    that seesaw mass by the overlap |(V u3)_3|^2 = 0.549 (0.646 x 0.549 = 0.355, against |a_I| = 0.354 m3): a factor that
    says which light eigenstate carries the mass, not how large the third family's seesaw scale is. The u3 projection
    therefore undercounts M_N's target and inflates f. Referee r1's C2 asked for exactly this share -- "the type-I (3,3)
    share of m_3(m_R)" in "the engine's one-family reading" -- which v4's decision had mistranslated.
  - Derived before the freeze from the record with Test BAU's own code (Card, reconstruction, Takagi; control K14):
    **T_33 = 0.03230876735219541 eV** (|(m_I)_33|/m3 = 0.646175; m_D is diagonal in the rotated basis to 2e-41 and the
    (3,3) formula holds to 2e-41); m3(m_R) = 6.5906e-11 GeV. The reproduction: m_nu to 1e-16, the recorded heavy masses to
    7e-14.
  - T_33's n-dependence (record only, under C-T0; T0's Dirac matrix scaled by sqrt(n) as the engine scales y_nu, M_R
    fixed): 0.0374 eV at n = 1.26, 0.0396 at 1.40, 0.0416 at 1.556, 0.0435 at 1.73.
  - **Two one-family readings** (referee r2's M1). The engine's one-family M_N fixes the light mass and also sets the
    stand-in's f = M_N/w, whose box terms keep lambda_s positive (and so drive (d), Q5 and Q7); in the pass that box is
    dominated by the heaviest Majorana eigenvalue M_3. The pass's M = (9.19e12, 1.026e14, 1.877e14) GeV, with M_3 at
    Test BAU's cap; D_3^2/M_3 = 33.955 meV against |(m_I)_33| = 42.587 meV: in the m_D basis the terms of [M^-1]_33 from
    M_1, M_2 and M_3 have magnitudes 2.12, 0.92 and 0.39 (units 1/M_3) and partly cancel to 1.25, so
    1/|[M^-1]_33| = 0.797 M_3. The heaviest-state reading is T_M3 = 0.050 eV x (D_3^2/M_3)/m3 = 0.02576021926957981 eV
    = 0.797 T_33 (K14); at T_33 the engine's M_N = 0.797 M_3, f/f_3 = 0.80 and the box 0.40 of the pass's. **T_33 stays
    the primary target**, on its definitional grounds above; T_M3 is the recorded variant **VM3** at B*.
  - **The recorded target variants at B*** (stage 2): **V050**, Test M's 0.050 eV (the full heavy-direction mass), and
    **VM3**, T_M3. (The u3 projection T_u3 = 0.050 eV x |a_I|/m3 = 0.017714112462151623 eV, v4's first primary, is no
    longer run: dropped for its definitional error (sec. 0.3 above) and its cost -- 1-2 days of item-2 scans at roots on
    the stand-in's f bound; dry run 14 stays in the inventory as its Sigma-free proxy. K14 records T_u3 with a_X =
    u3^dag m_X u3^*, Test BAU's convention m = U Sigma U^T, in which a_I + a_II = m3 [ACCEPTED READING, for T_u3's
    record only].)
  - **The referee's numbers** (correcting v4's "agrees with the referee's scale"): both of the referee's round-1 numbers
    were this pass's heaviest-state scale, not an independent check of T_33. R1's 0.034 eV was D_3^2/M_3 = 33.96 meV at
    m_R used without the 0.050/m3 normalisation -- normalised it is 0.0258 eV, essentially R4's 0.026; and 0.026 eV =
    0.050 x 34/65.3 is T_M3 (the pass's M_3 sits at the cap, so S1 B2's "34 meV at the cap" is this pass's own
    D_3^2/M_3).
- **The map** (the author's decision on C1 (ii)(a)): twelve curves at s_min with target T_33, run in parallel:
  - **kappa_H in {0.1280, 1/3, 1, 3, 7.9, 15.8}**, as fixed numbers. kappa_H = 2 k kappa_L/(c^2 g_R(m_R)^2) converts
    from Test LR's and Test BAU-L's normalisation (m_chi^2 = kappa_L w_d^2/2 = c^2 M_H^2, w_d = 2 m_R/g_R), here at
    g_R = 0.541 (K9): 0.1280 = 1/(9c^2) is BAU-L's lower limit m_chi = m_R/3 (heavier than every non-tail state); 7.9 is
    Test LR's kappa_L = 1; 15.8 is BAU-L's m_chi ~ w_d (kappa_L ~ 2). M_H is set by the soft D-parity splitting
    (declared input (a), sec. 0.4) and is free; the declared M_H = m_R of v1-v3 is kappa_H = 1, i.e. kappa_L = 0.127.
  - **f_L in {0, f}: two truncation readings** (the author's decision on M1), each declared and labelled:
    - f_L = 0: the R-side Majorana stand-in with the L side in BAU-L's reading R1 (heavy-mediator operators, no
      renormalisable X_L-lepton coupling below the mediator scale). Parity-breaking in the running. It is the
      favourable reading: at kappa_H = 1, target 0.050 eV, the Sigma-free proxy gives M_t = 171.494 GeV at the anchor
      against 170.285 GeV with f_L = f (-1.2 GeV for f_L = f; dry run 7).
    - f_L = f: the stand-in with its P image. Parity-consistent in the running (T2: "Parity (f_L = f) is therefore what
      keeps the X_L direction bounded"), but its literal reading M_L = f w_L ~ 50-80 GeV at the vev is excluded (Test
      LR's reading R2).
  - The cells: Z1-Z6 (f_L = 0, kappa_H ascending) and F1-F6 (f_L = f), in that list order.
  - k = 3 (option 1's kappa_T-induced mixing) is not in the map: caveat C-k (the kappa_H values would triple); the
    tested passes come from kappa_T = 0 cards, for which k = 1 is their own mixing.
- **The matching mode: MATCH = 'full'** (the author's I-3): the full 22-coupling running for every piece, T4.A as the
  reference (K8, with T4's f_L = f). The mixed matching is recorded at B* (Vmix).
- **The multiple-point condition is unchanged** (I-4): Q's condition is beta_lambda_h(k_tr) = 0 on Phi's quartic. The
  light-direction reading (option (B) of I-16) is recorded at B* as VMPP-light (R13).
- **Consistency (a)-(d)** (I-8, I-16 option (A)): (a) unchanged; (b) also |c_k| < 4 pi on the PS region; (c) on Phi's
  quartic on [m_R, k_tr), as in Test M and M-Sigma (c_Phi1 of the full running; the engine's lambda_h with the mixed
  matching); (d) and the scan's pole guard on the lambda_s of the matching at the matching scale. The engine's flags are
  recorded.
  - Why (c) is on Phi's quartic: with f_L = 0 the light direction's quartic goes negative below k_tr -- the X_L
    directions' own instability from zero (gauge boxes only), which this test, like M-Sigma for Sigma (C-q), treats as a
    caveat of the truncated model (C-qL), not as a failure of the fit.
  - **RV-c-light** (m6), the labels with (c) on the light direction: recorded only for the f_L = f map curves and
    VMPP-light, where it is informative. For the f_L = 0 curves (where it fails every point with sin^2(theta) > ~1e-5
    by construction), the record per point is the light-direction dip relative to the X_L directions' own minimum.
- **Caveats** (printed next to the verdict):
  - C-r, C-q, C-2L: M-Sigma's, inherited (the dropped Sigma-Yukawa loops and mixing quartics; Sigma's quartics run
    negative; two-loop Sigma terms). Sigma is not in the quartic running (the same truncation).
  - C-qL: with f_L = 0 the X_L directions are unbounded below at m_R in the truncated model (T2's recorded run:
    alpha_L + beta_L = -0.038), and the light direction, which carries the X_L share, inherits it: its tree quartic goes
    negative below k_tr at every theta > 0 (its minimum, the location and the ratio to the X_L directions' own minimum
    are recorded per point; RV-c-light for the f_L = f curves). A caveat of the truncated model, not a failure of the fit.
  - C-k: the mixing mechanism. Option 1's card V6-L relies on kappa_T for the complex phase of vt, so at V6-L's own
    points the mixing is partly kappa_T-induced: k up to 3, i.e. the map's kappa_H values would triple for the same M_H
    (and a triplet exchange would add to the light quartic, outside the declared model). None of V6-L's own points is
    tested: the least-admixed pass and the ladder's rungs (L-II+, L-II-U, L-II-Y) all come from kappa_T = 0 cards, for
    which k = 1 is their own mixing (referee r2's m9), which strengthens the map's k = 1 grid.
  - C-thr: the single-threshold matching at m_R omits the running between m_R and M_H: about 1.3-1.4 e-folds above m_R
    at m_chi = w_d (kappa_H = 15.8), and about 1.1 e-folds of two-doublet running below m_R at m_chi = m_R/3
    (kappa_H = 0.128). Estimate: an SM-like 16 pi^2 beta_lambda ~ -0.06 at m_R moves the light quartic by about 4e-4 per
    e-fold, of order 0.2 GeV in M_h at fixed n (the scale of I-2: 0.005 in lambda ~ 2 GeV); the two-doublet running
    below m_R and the heavy states' loops above it are not modelled. [ACCEPTED ESTIMATE]
  - C-II: the target is T_33, the pass's third-family type-I share (the type-II share enters through m3); the full-mass
    target 0.050 eV is V050 and the heaviest-state reading T_M3 = 0.0258 eV is VM3. Sensitivity in the Sigma-free proxies
    at s_min (anchor, kappa_H = 1): 0.050 -> 0.034 eV moves M_t by +0.42 GeV (R1, whose 0.034 eV is the unnormalised
    D_3^2/M_3; normalised 0.0258 eV; +0.14 GeV at theta = 0, R2), 0.026 eV by +0.74 GeV (R4); at kappa_H = 1, T_33 gives
    171.97 and 0.026 eV 172.23 GeV, while at kappa_H = 0.128 the trend reverses (0.050 eV 172.95, T_33 172.32; referee
    r2's M1).
  - C-T0: Test BAU-L's passes are computed with T0 (n = 1 at m_R); the fit's n* is not 1 (M-Sigma's window n* ~ 1.3-1.7).
    The n mismatch is a separate open question of joint consistency, which this test does not address; T_33(n) is
    recorded (0.037-0.044 eV over n = 1.26-1.73, against T_33 = 0.0323 eV at n = 1). In the Sigma-free proxy the anchors
    at the u3 value lie at n* ~ 0.93 (f_L = 0) and ~ 1.12-1.20 (f_L = f), near T0's n = 1 and unlike M-Sigma's
    1.3-1.7 (dry run 14); at T_33 they lie at n* 1.16-1.25 (f_L = 0, kappa_H <= 7.9) and 1.38-1.53 (f_L = f), and at
    10^16.50 at n* 0.83-0.93 (dry run 18). Sigma may change this.
  - C-MPP: the multiple-point condition stays on Phi's quartic; VMPP-light records the light-direction reading.

### 0.4 Inherited facts and declared inputs

- **T2** (`RESULTS_2026-09-25_T2_planck_orientation.md`): from zero at k_tr the X_L-X_R cross couplings rho, rho' come out
  negative, so one-sidedness is impossible inside the EFT window under exact parity (signs, not numbers); T2 also found
  DOWN-LIGHT and lambda_T < 0. Option 1's vacuum structure is therefore a declared input already for Test M.
- **Declared here:** (a) the one-sided vacuum through a D-parity mass splitting (soft P breaking in the scalar masses)
  that keeps chi heavy with positive mass^2; the heavy doublet's mass M_H is set by the splitting and is free -- the map
  scans it; (b) the doublet ordering (phi_u light), as Test M; (c) the triplet sector as in Test M (inert: no cubic
  couplings; not part of the light direction); (d) the trilinear mu_Phi that produces the mixing is free: theta is the
  pass's.
- **(b) and kappa_H interact** (m10): in the declared PQ-symmetric potential the phi_d diagonal mass^2 is
  s^2 M_H^2 - c_pi2R w^2/2 (verified in K5 against the tree potential with equal bare column masses, to 2e-16). At the
  builder's dry G3 point it is -0.30 m_R^2 at kappa_H = 1, positive only above kappa_H ~ 3.2 (ref_check1 C; at theta = 0
  it is T2's DOWN-LIGHT). So (b) needs terms outside the declared potential at the smaller kappa_H; qualifier Q4 records
  the sign at B*.
- **Targets** (engine inputs): M_h = 125.20 GeV (sigma 0.11) and M_t = 172.57 GeV (sigma 0.29). **Delta'_kill =
  0.381 GeV** (M-Sigma's, fixed): the kill window is |M_t - 172.57| <= 0.961 GeV.
- **Records** (sha256 checked at start-up):

  | record | sha256 | use |
  |---|---|---|
  | `results/baul_run_run1.json` | eff19d797afe2f31aa589b1386aff42931c832a7a070ccf1f13b97af9088e467 | s_min, the ladder, T_33, T_M3, T_u3's record, the strict passes (K2, K14, sec. 3) |
  | `results/msig_curve_central_run1.json` | 23077023a1f5e41ceb949535d4fa2f2d5309cd2cd78945e6fcaa9ac422aeb81d | M-Sigma's central curve: G0's comparison, the theta homotopy, K7b, K9, K10, K12 |
  | `results/msig_census_central_p1_run1.json` | 5d788a453b8b3f3ba04a4bbc914ce2a384a11003257f697c98c1ec0e82c7cfbd | K9, K10 |
  | `results/msig_census_central_p2_run1.json` | 9d498297b0167a6960a2165e560fb5fb82e56c9149030c6dd3f104e95b73186b | K9, K10 |
  | `results/msig_collect_run1.json` | f16ce695e21739fcfa7cbb3f29308a6b5d27662671a99153059326fc783e3fa6 | K10 |
  | `results/dt2_run.json` | 2a11483ed993c2f4f89fd1cf964822c2aa1ff9fea52621b3c9caf9c06d14f85f | T2's couplings at m_R (K4) |
  | `results/dt4_job_T4A_central.json` | 162106a5b83f328318cf89463a63ee7f2e3916b4c5b97e23bdac6e1b956abf14 | T4.A (K8) |
  | `results/dt4_beta_tables_fcc2e27f7d6a.npz` | 75ba07ce551388e9496062e311e3c6ca1be019990d0372dd51fd7c56a1d5ed72 | T2's one-loop tables (T4's cache) |
  | `results/mp_run.json` | 057586de1be43d50175088250b166cc6a07283cc9ac82d6dc015781d90d8991d | Test M's central point (K4, K13) |
  | `results/pbm_curve_LRT.json` | 835588f39b1798a922c7418e7bc9192a5382f1c642f1f1a8a49c9a92c4b34990 | M-Sigma's homotopy start; the dry theta homotopy |
  | `results/pl_Q_run.json` | 5f1a9738e531ed16a2eec46741c393e1cfffdc5736a0e9c981b0aedae1246154 | content_guess's sibling |

### 0.5 What is known before the freeze, and the pre-freeze inventory

- **Not blind** (the author, brief sec. 8): M-Sigma's central curve (n* 1.26-1.73, M_t 172.29-173.11 GeV in W_exp; M_t =
  176.51 GeV at its Mbar_Pl anchor, about 172.3 GeV near 10^15.5-16), T2's quartics and signs, T4's matching shift,
  BAU-L's sin^2 distribution, and the brief's rough estimate (sec. 4).
- **Not blind** (the builder's derivations, dry runs and the referee's proxies, read by the author):
  - **The framing.** The existential map, a type-I target and both f_L readings were adopted after the referee's Sigma-free
    proxies R0-R5 (anchor fits, content LRT, the builder's code; ref_check2-3) showed that kappa_H, the target and f_L
    each decide the proxy label. At s_min, anchor: R0 (kappa_H 1, target 0.050 eV) M_t = 171.494 GeV, consistent (a robust
    miss, outside even the kill window); R3 (kappa_H 0.128) 172.946 (inside W_exp); R5 (kappa_H 15.76) no fit and no
    consistent scan point; the builder's VkHm (kappa_H 1/3) 172.439 (inside W_exp) and VkHp (3) 170.987; R1 (target
    0.034 eV) 171.912; R4 (0.026 eV) 172.231 (inside W_exp); R2 (theta = 0, 0.034 eV) 173.708 against G0's 173.566;
    f_L = f (VfL) 170.285, -1.2 GeV. The 2-sigma window is +-0.58 GeV.
  - **The choice of (c)** (I-16): the author chose option (A) after the builder's dry run 5 showed that (c) on the light
    direction makes every theta > 0 point inconsistent by construction; dry run 5's fits at sin^2 = 0.05 (M_t = 172.77
    GeV at the anchor and 172.84 GeV at 10^18.50, inside W_exp) were rejected by that (c) alone.
  - The Sigma-free dry runs 6-7 (v3 rules: (c) on Phi; f_L = 0; kappa_H = 1; target 0.050 eV; content LRT; k grid
    {16.50, 18.50} plus the anchor): theta = 0: 173.566 / 173.646 GeV (anchor / 10^18.50; 172.671 at 10^16.50); s_min:
    171.494 / 171.563, consistent, no target (miss +0.43 GeV); sin^2 = 0.05: 172.768 / 172.841 and 0.10: 171.985 / 172.054,
    with targets; the v3 round put the LRT s_max in [0.100, 0.108]; the variants at s_min: VfL 170.285 / 170.275, Vmix
    171.476 / 171.543, VkHm 172.439 / 172.424 (a target), VkHp 170.987 / 170.827, VMPP-light 171.820 / 171.894.
  - **I-17** (the author's decision of 6 October 2026) was adopted after dry runs 8, 12 and 13 showed that the inherited
    anchor rule loses the fits at the low target for want of a start (sec. 1.1).
  - **T_33** (the author's correction of 6 October 2026) was adopted after dry run 14, run at the u3 value (T_u3, then
    the variant Vu3, now dropped), showed f(k_tr) at or beyond sqrt(4 pi) = 3.545 in every cell -- the u3 reading's
    Sigma-free evidence (content LRT; not decisive):
    the anchors at 0.0177 eV move to n* 0.925-0.969 for f_L = 0 (Z1 0.925235, Z2 0.927118, Z3 0.932972, Z4 0.948136,
    Z5 0.968997, Z6 0.945552) with f(k_tr) 3.448, 3.462, 3.505, 3.616, 3.764 at Z1-Z5, and are inconsistent through (c)
    (Phi's quartic: min -1.4e-3 at Z1 and Z2, -1.5e-3 at Z3; Z4 and Z5 fail (a), (b) and (c); Z6's root, M_t 172.37 GeV,
    inconsistent); the F cells lie near M_t ~ 168 GeV (167.05-168.52; F3: f(k_tr) 4.648, failing (a), (b), (c)). The
    reason for the change is the definitional one of sec. 0.3, in the referee's own words, not this proxy outcome.
  - **Round 2** (the author's decisions of 6 October 2026 on referee r2): the census of every map cell on the FAIL path,
    and Q1/Q2/Q6 from curve-or-census outcomes, were adopted after dry run 19's census at F6 found a consistent root in
    W_exp that F6's curve had missed (n 1.1256, M_t 173.08 GeV beside the curve's 1.2908, 170.81) while that collect still
    printed Q2 = "only f_L = 0"; VM3 (T_M3) replaced Vu3 after the referee showed the two one-family readings differ by 20 %
    at s_min (and 2-3x on the ladder) and that Vu3 would block the verdict for 1-2 days.
  - **Round 3** (the author's decisions of 6 October 2026 on referee r3, whose verdict was READY): a census code failure
    voids its cell's outcome (m1); the INCONCLUSIVE path runs the census of every map cell (m2); the real-run driver
    `msj_drive.py` replaces the builder's dry-run queue driver drv6.sh, which exported the development switches and
    could wait forever on a job refused before its log opened (m3); the I-17 texts in msj_common corrected (m4); no log
    or record is moved to reuse a run number (m5); a pass via the census carries the FAIL path's stage 2 (m6); T_u3's
    record convention and C-thr's estimate accepted. None of these was prompted by a result: dry run 21's census found
    no code failure, and no run had taken the INCONCLUSIVE path.
  - The Sigma-free dry runs on this protocol's code: dry run 8 (target T_u3, M-Sigma's anchor rule; stopped in stage 1;
    sec. 1.1), dry runs 12-13 (earlier forms of I-17; stopped), dry run 14 (T_u3 with I-17; the u3 reading's proxy
    above; stopped at the correction), at T_33 the reduced dry runs 18 (the PASS path forced) and 19 (the FAIL path forced)
    on v4's code (k grid {16.50, 18.50} plus the anchor; content LRT, Sigma removed; the hint applied at launch), and dry
    run 21 on this protocol's final code (below):
    - the map (run 18): Z1-Z3 (f_L = 0; kappa_H 0.128, 1/3, 1) TARGET (edge-limited), every fit consistent (anchor /
      10^18.50 M_t 172.32 / 172.39, 172.24 / 172.31, 171.97 / 172.05 GeV; 10^16.50 171.13-171.42; f(k_tr) ~ 1.0); Z4, Z5
      no target (171.37 / 171.44 and 171.10 / 171.05; no fit at 10^16.50); Z6 no fit (the continuation stopped at kappa_H
      11.19, M-Sigma's attempts found none); F1-F5 no target (consistent fits at M_t 167.0-170.8; F4, F5 no fit at
      10^16.50); F6 one consistent fit, 170.81 at 10^18.50. Q1: targets at kappa_H 0.128, 1/3, 1 for f_L = 0, none for
      f_L = f; Q2: only f_L = 0; B* = Z1 (the widest W_exp).
    - stage 2 at B* = Z1: G0 173.566 / 172.671 (10^16.50) / 173.646, target; V050 172.95 / 172.82, target (10^16.50 fails
      (d)); Vu3: its anchor root n* 0.925235, M_t 172.81, fails (c) (f(k_tr) 3.45), at 10^18.50 172.92 failing (a), (b),
      (c), at 10^16.50 171.56 consistent -- NO TARGET (robust); Vmix 172.29 / 172.35, target; VMPP-light 172.69 / 172.78,
      target; the ladder: L1 171.91 / 171.95, NO TARGET (marginal; miss +0.042 GeV), L2 170.95 failing (d), L3 no fit:
      the largest rung with a target is s_min (option 1's strict passes at or below it: H1 1, H2 0); G1 173.01 / 173.08
      and G2 172.56 / 172.63, targets (run 19).
    - the census (run 19, FAIL path forced) at Z1 and F6 (the smallest miss per reading; 110-116 of 116 scan points
      solved, explored): Z1's census roots are its curve fits; at F6, 10^18.50, the census found a second consistent root
      (n 1.1256, M_t 173.08 GeV, inside W_exp: TARGET (census)) beside the curve's (n 1.2908, 170.81) -- the limitation of
      sec. 1.1 at work.
    - collect: both runs JOINT-PASS (conditional), 3 of 12 cells (Z1-Z3); Q3: V050, Vmix, VMPP-light with a target, Vu3
      without; Q4 negative at B*'s window (the phi_d mass^2 -0.84 and -0.89 m_R^2, positive above kappa_H 6.5-6.9); Q5
      none; Q6 none; Q7 at the targets: f(k_tr) 1.0-1.04, f(k_tr)/sqrt(4 pi) 0.28-0.29, min c_Phi1 +1.3e-8; no incomplete
      item, no deviation, no source mix. (v4's Q1/Q2 ignored F6's census target: referee r2's C1, fixed in v5.)
    - dry run 21 (v5's final code, the FAIL path forced, stage 1 recomputed; the census of all twelve cells queued on
      twelve processes beside stage 2): stage 1 and the six stage-2 curves of runs 18-19 reproduced to the last digit
      (|dM_t| = 0 at every point); VM3 at B* = Z1: n* 1.1052, M_t 172.48 GeV at the anchor (f(k_tr) 1.42), 172.57 at
      10^18.50, 171.45 at 10^16.50, all consistent -- TARGET; the census (36 parts in census_queue's order; 110-116 of
      116 scan points solved at each point, explored): at Z1-Z3 and F1-F3 its roots are the curves' fits; at F6,
      10^18.50, again n 1.1256, M_t 173.08 GeV -- TARGET (census); Z4, Z5, F4 and F5 carry a second consistent root at
      low n (n 0.57-0.74, M_t 177.4-179.2 GeV, far outside the kill window) beside the curve's -- the limitation of
      sec. 1.1 again, harmless there; Z6 has no root at any point. Collect: JOINT-PASS (conditional), 4 of 12 cells (Z1-Z3
      by their curves; census: F6); Q1 f_L = 0 kappa_H 0.128, 1/3, 1, f_L = f kappa_H 15.8 (by the census), no lower
      bound (every cell censused); Q2 both readings (v4's Q2 on the same records: "only f_L = 0"); Q3 V050, VM3, Vmix
      and VMPP-light all with a target; Q4 negative at Z1-Z3 (the phi_d mass^2 positive above kappa_H 6.5-7.1), positive
      at F6 (kappa_H 15.8 above its 6.50); Q5 none (no FAIL); Q6 none; Q7 at the censused cells' kill-window roots
      f(k_tr) 0.99-1.04 (0.28-0.29 of sqrt(4 pi)), min c_Phi1 +1.2e-8 to +1.3e-8; the reading-conditional list (all four
      variants) printed and not attached (no FAIL); no incomplete item, no deviation, no source mix. (The driver's first
      launch of the queue refused every job -- Windows line ends in the job names; fixed in drv6.sh -- and a broken
      manual run-21 G0 log was set aside before the relaunch: build report sec. 12.3.)
  - T_33, T_M3, the ladder's T_33 and T_M3, and T_u3's record (sec. 0.3, sec. 1.3) were derived from the BAU-L record
    before the freeze (K14); no fit.
  - K6's code-path point (LRT, Test M's fixed unknowns, sin^2 = 0.3, f_L = 0, kappa_H = 2): M_t = 157.0 GeV at fixed PS
    couplings; its light-direction minimum is -0.0038 (about 0.10 of the X_L directions' own minimum -0.038), Phi's
    +1.2e-8; its phi_d mass^2 turns positive above kappa_H = 2.86. K13's code-path point (LRT, Test M's n* fixed,
    sin^2 = 0.05, the light-direction multiple-point condition): M_h = 123.65, M_t = 172.20 GeV.
  - With Sigma at theta = 0 only (the brief's allowances (b) and (d), used once, in the builder's dry controls run 2):
    M-Sigma's anchor reproduced with the engine's matching (to 1.1e-6 GeV in M_h); with the full running and f_L = f
    M-Sigma's anchor moved by -6.18 GeV in M_h at fixed n and turned inconsistent, and 10^16.00 moved by -0.057 GeV
    (build report I-15).
  - **The author's arithmetic** (m5): with f_L = 0 the proxy shift at the anchor from theta = 0 to s_min is -2.07 GeV (dry
    run 7: 173.566 -> 171.494), which would put M-Sigma's anchor near 174.4 GeV, outside the kill window; but M-Sigma's
    theta = 0 curve rises steeply with k_tr (172.3 GeV near 10^15.5-16, 176.5 GeV at Mbar_Pl), so a downward shift tends
    to move the window up in k_tr rather than close it.
- **Blind to the decisive quantities.** Before the freeze nobody computed any fit, Q solve, M_t or M_h with Sigma in the
  content at theta > 0.
- **The inventory of every pre-freeze computation of this test:**
  1. The builder's timing prototype (`notes/test_mj_2026-10-01/scratchpad_copies/proto_timing.py`; console only). No
     Sigma.
  2. `notes/test_mj_2026-10-01/deriv_checks.py`, runs 1 and 2: synthetic matching checks, the reproductions at Test M's
     recorded point (one Q solve, LRT, theta = 0), lambda_light at fixed couplings, the two readings of the multiple-point
     condition.
  3. `msj_controls.py`, dry runs 1 and 3 (earlier code): K1-K12 with K7b and K12 skipped.
  4. `msj_controls.py`, dry run 2 (MSJ_THETA0_SIGMA=1; once): K7b and K12 (Sigma at theta = 0; the brief's allowances (b)
     and (d)). Allowance (d) is used up; no later run set MSJ_THETA0_SIGMA.
  5. `notes/test_mj_2026-10-01/k12_diag.py`: the PS running from M-Sigma's recorded couplings; no Q solve.
  6. `msj_run.py`, dry runs 1 and 3 (earlier code, f_L = f; content LRT): curves, census, bisection, collect.
  7. Dry runs 4 and 5 (the v2 code, (c) on the light direction): controls, stage 1, the census, stage 2, collect.
  8. Dry runs 6 and 7 (the v3 code): controls, stage 1 with the five variants, stage 1b, stage 2, the round, collect.
  9. The builder's target prototypes (console only; the BAU-L record with bau_common, the same numbers as K14; no fit):
     `notes/test_mj_2026-10-01/scratchpad_copies/ti_proto.py` (the u3 projection and the ladder's), `ti_compare.py` (the
     flavour (3,3) elements, the singular values, |u3.e3|^2), `t33_proto.py` (T_33 in the basis where m_D is diagonal,
     the ladder's T_33, T_33(n), |(V u3)_3|^2) and `tm3_proto.py` (T_M3 and the heavy spectra, the pass's and the
     ladder's).
  10. The dry runs of this protocol's code (MSJ_NO_SIGMA=1; MSJ_GRID=18.50 plus the anchor up to run 14): controls runs
      8-15 and 18-26 (K1-K14 all pass, K7b and K12 skipped; run numbers 16 and 17 were never used); dry run 8
      (MSJ_FORCE_PATH=pass, M-Sigma's anchor rule, before I-17): stage 1
      stopped by the builder after 2 h 16 min, with the evidence of I-17 (sec. 1.1); the builder's Sigma-free prototype
      of a target continuation (`scratchpad_copies/target_continuation_proto.py` and its log; console only; cell Z1 at
      the anchor, stopped at its 2-hour limit during the last step); dry runs 12 and 13 (earlier forms of I-17: full-rule
      fits along a 1.25 target path, then also a kappa_H path): stage 1 stopped after 35 and 84 min (their steps are in
      their logs; sec. 1.1); dry run 14 (the PASS path forced, target T_u3, I-17 as declared; the u3 reading's
      Sigma-free proxy, `dry/dry_run14_Vu3_proxy_NOTE.txt`): stage 1 terminated at the target correction (one curve
      finished) -- the reading was then dropped for its definitional error and its 1-2 day cost; controls runs 15 and 18
      (the code with Q7, then with T_33); dry runs 18 (the PASS path forced) and 19 (the FAIL path forced, reading run
      18's map curves and its shared stage-2 curves) at T_33 on v4's code, k grid {16.50, 18.50} plus the anchor: stage 1,
      plan, stage 2 (and the census at the two declarations of v4), plan, collect; controls runs 19-21 (v4's, then v5's
      final code); dry run 21 (the FAIL path forced, v5's final code, k grid {16.50, 18.50} plus the anchor): stage 1,
      plan, stage 2 and the census of every map cell in one queue on twelve processes, plan, collect. [Numbers: see
      above.] On this protocol's final code (v6): controls run 22; the driver's refusal tests
      (`dry/msj_drive_negative_tests_output.txt`; run number 9002 taken by the last case, which stops at its missing
      controls record) and the driver's dry runs 23-26:
      - the driver's first version (sha256 4715b3d3...): run 23, the refusal self-test (PASSED), and run 24, the FAIL test,
        which the builder stopped during stage 1 to add the one-driver-at-a-time guard
        (`dry/dry_runs23_24_driver_v1_NOTE.txt`; run 24's latest records were moved to `dry/superseded_latest_run24/`);
      - on the final driver (sha256 9a609803...), all with MSJ_NO_SIGMA=1, MSJ_GRID=18.50 plus the anchor, and the hint
        at every launch:
        - run 25, the refusal self-test (`--selftest-refusal`). `census Z1 p4` exited 1 and `census Z1 p1` (before
          stage 1: NOT DUE) exited 4. Neither opened a log, and neither was waited on: PASSED;
        - run 26, the FAIL path forced, fresh: stage 1, then plan1 (43 jobs), the queue of seven curves and 36 census
          parts, plan2, collect. To simulate a crash, the builder stopped census Z1 p2 180 s after its launch. The
          driver reported it FAILED after start-up and did not relaunch it, and plan2 listed it again. Collect gave
          JOINT-PASS (conditional), 4 of 12 cells (Z1-Z3 by their curves, census: F6), with the census of Z1 listed as
          incomplete. Exit code 1 (incomplete);
        - run 27, `--resume 26`, started with `--wait-controls` before its controls record existed. It waited for the
          record and found no job of run 26 still running. Plan1 listed only census Z1 p2, which was launched with
          `--resume 26` (its checkpoint held the header only, so no point was taken over). Plan2 listed no job. Collect
          gave the same label, now complete, with two deviations recorded: the census resume, and records from runs 26
          and 27. Exit code 0;
        - run 28, the PASS path forced, fresh: started at 20:15:23 and finished at 21:47:36 (checked by the author
          before the freeze): stage 1, plan1, the eight stage-2 curves (G0, V050, VM3, Vmix, VMPP-light, L1-L3), plan2
          and collect, each launched once with the hint; JOINT-PASS (conditional), 3 of 12 map cells (Z1-Z3 by their
          curves; no census on this path; Q2 "only f_L = 0", a lower bound); exit code 0 (`dry/msj_drive_run28.json`,
          `dry/msj_collect_run28_output.txt`).
  11. The referee's scratch (round 1; `notes/test_mj_2026-10-01/referee_scratch/`, m9): ref_check1 (part A: a three-field
      toy re-derivation of the generalised Schur complement, worst 2.4e-6; part B: lambda_light(kappa_H) at fixed
      couplings at the dry G3 anchor and at T2's f_L = 0 couplings -- e.g. at the G3 anchor -0.0107 at kappa_H 0.128,
      -0.0017 at 1, +0.0028 at 2.19, -0.022 at 5, -0.58 at 15.8; part C: the phi_d diagonal mass^2, -0.38, -0.30, -0.03,
      +1.65 m_R^2 at kappa_H = 1/3, 1, 3, 15.76); ref_check2-3: six Sigma-free anchor fits R0-R5 with the builder's code
      (numbers above). No fit with Sigma.
  12. The referee's scratch of round 2 (`notes/test_mj_2026-10-01/referee_scratch/ref2_targets.py` and its output):
      each pass's light and Majorana matrices rebuilt from the BAU-L record with bau_common, everything after that
      computed independently -- T_33, T_u3, the ladder's T_33, the heavy spectrum and T_M3 (agreeing with the declared
      values to 1e-16 to 2e-10). No fit, no Q solve, no engine call, no Sigma.
  13. The referee's scratch of round 3 (`notes/test_mj_2026-10-01/referee_scratch/ref3_tm3.py` and its output): T_M3 and
      the ladder's T_M3 re-derived at 40 digits with Test BAU's Card, point and reconstruct_mp (agreeing with the
      declared values to 0-1.3e-16); malformed job names run against msj_run.py with MSJ_DRY=1 and MSJ_NO_SIGMA=1, each
      refused at argument validation before any log. No fit, no Q solve, no engine call, no Sigma.

## 1. What is computed

### 1.1 C1 for one declaration: the fitted curve

- **The curve keys.** The map: Z1-Z6 (f_L = 0) and F1-F6 (f_L = f) at s_min, kappa_H = 0.1280, 1/3, 1, 3, 7.9, 15.8,
  target T_33. Stage 2: G0 (theta = 0, f_L = 0, target 0.050 eV); at B* (sec. 1.3; its f_L and kappa_H): V050 (s_min,
  target 0.050 eV), VM3 (s_min, target T_M3 = 0.025760 eV), Vmix (s_min, T_33, the mixed matching), VMPP-light (s_min,
  T_33, the light-direction multiple-point condition); on the PASS path the ladder L1-L3 (each at its pass's sin^2 with
  its own T_33); on the FAIL and INCONCLUSIVE paths G1 and G2 (sin^2 = 0.05 and 0.10, target 0.050 + (T_33 - 0.050)
  s/s_min = 0.043283 and 0.036567 eV; K9).
- **At each declaration:** M-Sigma's central C1 procedure (its sec. 1.1) inside the M-J matching context: the k grid
  log10(k_tr/GeV) = 15.00, 15.25, ..., 19.50 (19 values) plus the anchor at Mbar_Pl (log10 k = 18.3865); the anchor first
  (n0 = 1.50), then the descent 18.25 -> 15.00 and the ascent 18.50 -> 19.50, each point from the previous successful
  point; M-Sigma's starting guess (computed outside the matching context); M-Sigma's three anchor attempts and, only if
  none gives a fit, attempt 4, the theta homotopy (recorded; I-13).
- **Anchor attempt 0, the continuation (I-17) [ACCEPTED: the author's decision of 6 October 2026]:** for every
  curve whose target is not 0.050 eV (the map, VM3, Vmix, VMPP-light, the ladder, G1, G2), with M-Sigma's attempts 1-4
  as the fallback:
  1. the anchor is fitted at kappa_H = 1 and 0.050 eV by M-Sigma's anchor attempts 1-4 -- the starting guess with
     n0 = 1.50, then the LRT content_guess, the Sigma-multiplicity homotopy and the theta homotopy from M-Sigma's own
     anchor solution (referee r2's m3: a fallback for the single start) -- in the curve's sin^2(theta), f_L, matching and
     multiple-point reading (for the map's s_min cells this is v3's G3 anchor);
  2. the root is then followed by secant steps -- the secant of M-Sigma's rule alone, no fallback, scan or item 2 -- in
     the target at kappa_H = 1 along geometric steps of at most a factor 1.15 ending at the curve's target (four steps
     for T_33: 0.044829, 0.040193, 0.036036, 0.032309 eV; five for VM3's 0.025760 eV), then in kappa_H at the
     curve's target along geometric steps of at most a factor 1.5 (6, 3, 3, 6 and 7 steps to 0.128, 1/3, 3, 7.9 and
     15.8; K9); each step starts from the previous step's state, with n0 extrapolated linearly from the previous two
     steps of the same leg; a step whose secant fails is halved (in the logarithm) up to three times;
  3. at the curve's declaration, M-Sigma's full rule (with item 2) from the last step's state, n0 = its n*; that fit is
     the anchor's record, and the whole path is recorded.
  If the first fit or a step fails (after the halvings), M-Sigma's attempts 1-4 follow at the curve's declaration, as
  above; a code failure in a fit by M-Sigma's rule is the anchor's record (M-Sigma's rule). G0 and V050 (0.050 eV), the
  sweeps from the anchor and the census are unchanged. (ANCHOR_CONTINUATION = False would restore M-Sigma's anchor rule;
  it stays True.)
  - **Limitation (stated by the author).** The continuation follows the branch connected to the kappa_H = 1, 0.050 eV
    root; another branch at the curve's declaration is found only if M-Sigma's attempts or item 2 reach it. Item 2's
    scan starts at the fit's n0 -- 1.50 in M-Sigma's attempts, the previous n* in the continuation's final fit and in the
    sweeps -- and stops after three failures in each direction, so on curves it can miss roots separated from that start
    by unsolvable n (from n0 = 1.50, the roots near n ~ 0.9-1.1 that dry run 8 lost). Item 2 runs only when the rule's
    root is inconsistent: a consistent root outside W_exp triggers no search at all, so it can hide a second root inside
    W_exp (F6 at 10^18.50 in dry runs 18-19: the curve's 170.81 GeV hid the census's 173.08; referee r2's C1). Only the
    census (FAIL and INCONCLUSIVE paths: every map cell) scans the whole range [0.25, 6.0] at every point and is free
    of this; where no
    census ran, the map's targets are lower bounds (secs. 3.2, 5).
  - Why (the builder's dry run 8, content LRT, Sigma removed, M-Sigma's anchor rule, at the then target 0.0177 eV, the u3
    reading's): with that target the Q solve from
    M-Sigma's start does not converge at n = 1.50 or 1.30 in any of the twelve map cells; Test M's grid then runs from
    the cold start. Two cells found a root, both failing (c): Z1 after 81 min (n* 0.925, M_t 172.81 GeV; at 10^18.50
    n* 0.921, M_t 172.92) and Z6 after 2 h 11 min (n* 0.946, M_t 172.37). Z2-Z5 and F1-F4 found none in 78-121 min (no
    consistent scan point) and went on to attempt 2 (in the dry run the same start); F5 and F6 had no result when the
    builder stopped the run after 2 h 16 min. Item 2's scan also starts at n0 = 1.50 and stops after three failures, so
    it cannot reach roots near n ~ 0.9-1.1 (Z1: 0 genuine roots recorded beside the rule's root). The referee's R1 and
    R4 (warm starts) find consistent fits at 0.034 and 0.026 eV. So the inherited rule loses fits for want of a start,
    not for want of a root, and costs hours per cell.
  - Why this form (the builder's earlier forms, dry runs 12 and 13, stopped): fits by M-Sigma's full rule at every step
    of a 1.25 target path followed the root (Z1-Z4 to 0.0218 eV, consistent; n* 1.16 -> 1.04, M_t 172.95 -> 172.63 GeV
    at Z1) but (i) the last step to 0.0177 eV failed the rule's secant from n0 = the previous n* in every f_L = 0 cell (the
    root moves to n* ~ 0.93 as f(k_tr) approaches sqrt(4 pi)), and the rule's fallback then took an hour or more (Z1
    found its run-8 root again, n* 0.925235; Z2-Z4 found none); (ii) where the step roots turn inconsistent (F1-F4 from
    0.0268 eV, M_t ~ 168 GeV) item 2 scanned at every step; (iii) at kappa_H = 7.9, 15.8 the first fit at 0.050 eV
    failed only after 18-80 min. Secant steps with an extrapolated n0, halving, one uniform start at kappa_H = 1 and the
    full rule only at the end remove all three.
  - Evidence for the declared form (dry run 14, at 0.0177 eV, the u3 reading's proxy): every step of every cell converged by the
    secant at its first try (no halving was needed): 8 target steps and 0-7 kappa_H steps, 30-600 s each; the root moved
    smoothly from v3's G3 anchor (n* 1.274620, M_t 171.494 GeV at kappa_H = 1, 0.050 eV) to n* 0.933 at Z3, and on to the
    cells' kappa_H. Where M-Sigma's cold rule had found a root (Z1, Z6 in dry run 8) the continuation ends on the same one
    (n* 0.925235, 0.945552); in the eight cells where it found none, it ends on a root. At T_33 (dry run 18) the
    continuation reached every cell up to kappa_H = 7.9 by first-try secant steps (4 target and 0-6 kappa_H steps, 20-45 s
    each); at kappa_H = 15.8 it stopped after its halvings (Z6 at kappa_H 11.19, n* 1.143; F6 at 15.04, n* 1.215: the root
    falls steeply in n* toward the Schur complement's pole), and M-Sigma's attempts then found no fit at the anchor; F6's
    sweep found a consistent root at 10^18.50 (n* 1.291, M_t 170.81 GeV) -- an instance of the limitation above.
- **The fit at a point:** M-Sigma's rule (its sec. 1.2): secant, Test M's fallback, validation, the scan over [0.25, 6.0]
  with genuine brackets, item 2; R7. Q's six conditions are unchanged (the gauge couplings at M_t, beta_lambda_h(k_tr) = 0
  -- the light-direction beta in VMPP-light --, n(m_R) = n, m_nu3^phys = the declared target).
- **Records at each point:** M-Sigma's (item 2's and the census's root summaries carry, from R11's log, the light
  direction's flags, c_Phi1's minimum and Q4's phi_d mass^2), plus the matching record (sin^2(theta), cos(theta), f_L, kappa_H, the matching
  mode, the multiple-point reading, the target, g_R(m_R), y_t^PS and y_t^SM at m_R, lambda_light and its pieces, lambda_s,
  the engine's truncated Schur complement, the 22 couplings at m_R, m_nu3 physical and engine, the minima on the PS region,
  the light-direction minimum with its location, the X_L directions' own minimum and the ratio, Q4's phi_d mass^2 and the
  kappa_H at which it turns positive, c_light and consistent_light, the light-direction betas at k_tr).

### 1.2 The status of a point and the coverage

M-Sigma's sec. 1.3, unchanged (fit; no fit; no fit (above range); unsolved; exception; a census point explored if it
solved at least 58 of its 116 scan points and left no unresolved bracket).

### 1.3 The schedule

- **"Has a target"** means M-Sigma's curve target conditions: W_exp on the curve non-empty, or a consistent curve or
  item-2 root with |M_t - 172.57| <= 0.58 GeV; at a censused cell, M-Sigma's member conditions with its census (a
  consistent census root in W_exp). The path and B* use the curves alone (stage 1); the label, the map counts and Q1,
  Q2, Q4, Q6 use each cell's curve-or-census outcome (referee r2's C1).
- **Stage 1** (twelve processes in parallel): the map.
- **The path**, after stage 1: PASS if at least one map curve has a target; FAIL if none has and no map curve has a
  code failure; INCONCLUSIVE otherwise -- which runs the FAIL path's stage 2 and, like the FAIL path, the census of
  every map cell (referee r3's m2): a census target there gives JOINT-PASS (conditional), otherwise INCONCLUSIVE stands.
- **B\***, the declaration of stage 2:
  - PASS path: the map curve with a target and the widest W_exp in log10 k (the sum of its intervals; an item-2-only
    target has width 0); ties by list order (Z1-Z6, F1-F6);
  - FAIL path (and INCONCLUSIVE): the map curve with the smallest miss overall (ties by list order); the f_L = 0,
    kappa_H = 1 cell if no map curve has a consistent root. [ACCEPTED READING for the last case]
- **Stage 1b** (FAIL and INCONCLUSIVE paths; the author's choices on referee r2's C1 and r3's m2): the census of EVERY
  map cell, in its three parts -- 36 jobs, queued with stage 2 on at most twelve processes: stage 2's seven curves
  first, then the census parts in queue order -- the cells by their curve miss ascending (a cell without a consistent
  root last; ties by list order), each cell's p1, p2, p3 in turn -- so that a census target, if one exists, is likely
  found early. Every part runs to completion; nothing stops on a target. (schedule() returns census_cells and
  census_queue; plan prints them and the jobs the schedule calls for, in launch order -- state['jobs'],
  msj_common.plan_jobs --, the only jobs the driver launches after stage 1.)
- **Stage 2** (after stage 1; the PASS path eight processes, the FAIL and INCONCLUSIVE paths seven): G0, and at B*
  V050, VM3, Vmix and VMPP-light; then on the PASS path the pass ladder at B*, each rung with its own T_33 by the same
  definition (K14), its T_M3 recorded (record only; K14):
  - L1 = H2's least-admixed strict pass: sin^2 = 0.18024278677249372, T_33 = 0.0402665194433571 eV (T_M3 0.02587 eV);
  - L2 = H1's second strict pass: 0.2523083597934998, T_33 = 0.07739194590752838 eV (T_M3 0.02591 eV);
  - L3 = H1's largest strict pass: 0.5135206948707665, T_33 = 0.08539817408553094 eV (T_M3 0.03639 eV);
  at T_33 the engine's M_N is 0.64, 0.33 and 0.43 of the rungs' M_3, so the ladder's coverage is conditional on the
  (3,3) reading; and on the FAIL and INCONCLUSIVE paths G1 and G2 at B* with the interpolated target.
- **No s_max and no bisection:** the target is defined only at a pass. Reported instead: each rung's outcome, the
  largest rung with a target and option 1's strict passes with sin^2(theta) at or below it -- an extrapolation (it counts
  untested passes, which have their own textures and targets, and a lower rung that failed if a higher rung passes;
  referee r2's m2); a ladder, not a bisection.
- **The code enforces the schedule** (computed from the latest records): a stage-2 curve before stage 1 is complete or
  off its path, a census part before stage 1 is complete, off the FAIL and INCONCLUSIVE paths or at a cell that is not a
  map cell are refused (before the log is opened, and again after start-up); the curves at B* take B* from the
  schedule, and records declared at another B* are not used.

### 1.4 Windows, the kill window, the root set and the miss

M-Sigma's sec. 1.4 at every curve, with Delta'_kill = 0.381 GeV fixed: W_exp (|M_t - 172.57| <= 0.58 GeV on the consistent
C1 points, linear interpolation in log10 k), the kill window (0.961 GeV), the root set (curve fits, item-2 roots and, at
the censused cells, the census roots of all three parts), the miss, M_t,min with the parabola vertex, the n* range.
A target lying only above 10^19.09 GeV (M_Pl) counts, labelled trans-Planckian (Q6; m7).

### 1.5 The census (stage 1b; FAIL and INCONCLUSIVE paths) of every map cell, in three parts

M-Sigma's census (its sec. 1.6) of every map cell's curve, at the anchor and at the 18 grid points 15.25-19.50: the full
scan over [0.25, 6.0] with every scan point attempted, every bracket refined and validated, every genuine root recorded
(annotated from R11's log), the coverage recorded. Each census starts from the cell's curve solution at the point, or
the nearest solved curve point (M-Sigma's census_start). Three parts per cell: p1 = 15.25-16.75 (7 points), p2 = 17.00-18.25
and the anchor (7), p3 = 18.50-19.50 (5). The coverage rule counts the points of 15.25-19.50 (R12; accepted); a missing
census point counts as unexplored. Checkpoints; a resume (`--resume R`) is a recorded deviation. A code failure at
any census point voids the cell's outcome (rule 0.2.6; referee r3's m1).

### 1.6 Recorded outputs (no label depends on them)

- G0 against M-Sigma's run-1 central curve: statuses, dn*, dM_t, consistency per point (compare_curves, wrapped so that a
  failure cannot lose the G0 record; m2), and G0's W_exp and M_t,min against M-Sigma's in the verdict line (M2).
- The matching records and the light-direction records along every curve; per map curve the kill-window roots with their
  failing conditions (M3); Q4's phi_d mass^2 per point, and Q4 at every target cell (referee r2's m1).
- The label of every curve under M-Sigma's rules on the curve alone.
- RV-c-light for the f_L = f map curves and VMPP-light; the light-direction dip relative to the X_L directions' own
  minimum for the f_L = 0 curves (m6).
- The stage-2 curves at B* (Q3, the ladder with each rung's outcome and T_M3, or G1 and G2).
- Q7, the stand-in strain (sec. 3.2).

## 2. Controls (all must pass; `msj_controls.py`)

- **K1.** The prefix hash, the ten module hashes and the eleven input records; every script's own sha256.
- **K2.** s_min recomputed from the BAU-L record equals the declared 0.13169759452656368 exactly; H1 9 passes, H2 49; the
  ladder's rungs (H2's least, H1's second, H1's largest) equal the declared sin^2 values exactly.
- **K3.** The cached tables: T2's coefficient checks; the closure of dt2_quartics' one-loop tensor and its agreement
  with the tables; beta22 against dt2_quartics.Beta.beta.
- **K4.** Test M's recorded central point reproduced; run22 reproduces T2's recorded 22 couplings at m_R for f_L = f and
  f_L = 0; the full-running Schur complement equals K-T4-1's; the multiple-point condition in the explicit running; the
  light-direction betas at k_tr recorded.
- **K5.** The matching algebra on synthetic couplings: the invariants along the light direction; the opposite orientation
  of the lepton row; the generalised Schur complement against direct minimisation of the full tree potential (k = 1 and
  3); the mass matrix; Q4's formula: the phi_d diagonal mass^2 with equal bare column masses equals s^2 M_H^2 -
  c_pi2R w^2/2 (< 1e-10 relative), and the referee's ref_check1 C at T2's recorded f_L = 0 couplings is reproduced
  (-0.8149, -0.7271, -0.4637, +1.2152 m_R^2 at kappa_H = 1/3, 1, 3, 15.75; to 1e-4).
- **K6.** The code path at Test M's solved point: the pass-through bit for bit; the SM boundary at sin^2 = 0 and 0.3
  exactly; m_nu3 x cos^2(theta) and, with a declared target, x 0.050/target (exactly), the target recorded; R10's and
  R11's fields ((c) on Phi's quartic; c_light, consistent_light; the light-direction minimum located in the PS region;
  Q4's record and its kappa_H; the X_L directions' own minimum); the context restored; the gauge fit unchanged; the mixed
  matching at sin^2 = 0 equal to the engine and at 0.3 on the engine's truncated quartics.
- **K7.** (a) Test M's central fit with no matching context. (b) With Sigma, theta = 0, the engine's matching: M-Sigma's
  starting guess and anchor reproduced (1e-5 GeV).
- **K8.** The full-running matching at theta = 0 with f_L = f reproduces T4.A's fit.
- **K9.** The label logic on synthetic records: M-Sigma's member rules with a census and the census over the three parts;
  the map (the kappa_H grid: 0.1280 = 1/(9c^2) to 5e-4, 7.9 and 15.8 = 2 kappa_L/(c^2 g_R^2) at kappa_L = 1, 2 and
  g_R = 0.541 to 1 %; the cells and their order; the interpolated target; the curves at B*, VM3 at T_M3 and no Vu3); the
  path; B* on both paths (widest W_exp; smallest miss; ties; defaults); the census queue (every map cell, the smallest
  miss first, ties by list order, cells without a root last; 36 parts); the census labels of all twelve cells (all
  robust; one marginal; one INCONCLUSIVE; MARGINAL + INCONCLUSIVE; a census target beside an INCONCLUSIVE); the label of
  the map (robust; conditional; no target with a code failure; INCOMPLETE; JOINT-FAIL; M2's baseline; M3's
  stand-in-limited; a census target at a non-B* cell; round 2's reading-conditional qualifier); a cell's outcome with its
  census (a census root in W_exp gives a target, source census); Q1 and Q2 with a census target (marked) and as lower
  bounds without a census; Q6; stand_in_only; Q4's point selection, sign and kappa_H range on synthetic phi_d records
  (both paths; an interval without a fit inside) and at a census-target cell; Q7's strain rows on M-Sigma's records and
  its three selections (one synthetic census root); I-17's paths (geometric, at most 1.15 per step in the target, four
  steps to T_33, five to T_M3, eight to T_u3, none at 0.050 eV; at most 1.5 in kappa_H: 6, 3, 3, 6, 7 steps); the
  ladder's coverage and counts; the schedule on all three paths (and forced), the FAIL and INCONCLUSIVE paths with the
  census of every cell; m8 (a target from a consistent item-2 root only, no census: TARGET (census), JOINT-PASS
  (conditional)); RV-c-light on synthetic light flags; the strict-pass counts; referee r3's m1 (a census code failure
  beside a census root in W_exp voids the cell's outcome: INCONCLUSIVE; without the failure the census target stands),
  m2 (the INCONCLUSIVE path: a census target gives JOINT-PASS (conditional; census: F6), none leaves INCONCLUSIVE) and
  m3 (plan_jobs: the missing map curves before stage 1 is complete; then the missing stage-2 curves and the missing
  census parts in queue order).
- **K10.** M-Sigma's member summary on M-Sigma's own central run-1 records reproduces M-Sigma's collect record (with
  M-Sigma's coverage range); compare_curves on M-Sigma's curve against itself gives every difference 0 (m2).
- **K11.** The blindness guard (truth table; in a dry run, an actual refusal before any integration).
- **K12.** With Sigma, theta = 0, G0's declaration (MATCH = 'full', f_L = 0): fixed-n solves at M-Sigma's anchor and at
  10^16.00; the shifts recorded; a code failure fails.
- **K13.** R13 (VMPP-light): the normalisation of Q's residual, the pass-through, the light residual, theta = 0
  agreement, a Q solve with the light condition (LRT, Sigma-free), R11's annotation of item-2 roots (annotate_roots).
- **K14.** T_33, T_M3 and the ladder's targets from the BAU-L record with Test BAU's own code: each pass's light matrix at
  m_R from its card, class, point and recorded vt; m_nu reproduced (1e-12) and the recorded heavy masses (1e-9); m_D
  diagonal in the rotated basis and (V m_I V^T)_33 = D_3^2 [V (wG)^-1 V^T]_33 (1e-20); T_33 equal to the declared values
  (1e-12 relative); T_M3 = 0.050 eV x (D_3^2/M_3)/m3 equal to VM3's value at s_min and to the ladder's recorded values
  (1e-12); a_I + a_II = m3 and T_u3 equal to its record; |a_II|/m3, the phase, |(V u3)_3|^2, the heavy spectrum and
  T_33(n) recorded.
- **Failure rule.** A failed control makes the run BROKEN: the label is INCONCLUSIVE.

## 3. Labels, qualifiers and the verdict

### 3.1 The label of the map

| outcome of the map (each cell's curve, or its census where one ran) | Test M-J's label |
|---|---|
| all 12 map cells have a target | **JOINT-PASS (robust)** |
| at least one map cell has a target, not all | **JOINT-PASS (conditional)**: the qualifier lists the cells with a target (kappa_H per f_L reading; those found by a census marked "census: <cells>") and the cells without one or with a code failure; where no census ran those cells are not excluded (one branch per point) |
| no map curve has a target, and a map curve has a code failure: the census of EVERY map cell (referee r3's m2) | any census target -> **JOINT-PASS (conditional)** (census: <cells>); otherwise **INCONCLUSIVE** |
| no map curve has a target: the census of EVERY map cell (M-Sigma's member rules with each census) | any census target -> **JOINT-PASS (conditional)** (census: <cells>); every census NO TARGET (robust) -> **JOINT-FAIL**; any census INCONCLUSIVE and no target -> **INCONCLUSIVE**; otherwise (a cell NO TARGET (marginal), none with a target) -> **JOINT-FAIL (MARGINAL)** |

- A code failure in a cell's curve or in any of its census points voids that cell's outcome: it counts as a code
  failure, whatever its census found at other points (rule 0.2.6; referee r3's m1).
- A JOINT-FAIL requires every map cell's census to certify NO TARGET (robust or marginal, under M-Sigma's member rules):
  the census is what certifies the existential claim, at every grid declaration (the author's choice on referee r2's C1).
- A MARGINAL and an INCONCLUSIVE census (no target) give INCONCLUSIVE: the existential question cannot be closed at an
  inconclusive declaration. [ACCEPTED READING: the decision's list does not order this case]
- **M2, the baseline:** if G0 has no curve target and the label would be any JOINT-FAIL, the label is INCONCLUSIVE
  (baseline).
- **M3, stand-in-limited:** a JOINT-FAIL or JOINT-FAIL (MARGINAL) is qualified "stand-in-limited" when every genuine
  kill-window root of the censused cells (all twelve; at least one root) fails only through (d) and/or f's range
  (condition (a) through f; condition (b) only through f >= sqrt(4 pi) with every other coupling perturbative:
  M-Sigma's f_only_of).
- **Reading-conditional** (referee r2's M3): a JOINT-FAIL of any kind is further qualified "(reading-conditional:
  <variants>)" whenever V050, VM3, Vmix or VMPP-light at B* has a curve target -- the exclusion then holds for the
  declared readings and fails under the listed alternative target, matching or multiple-point reading.
- A failed control makes the label INCONCLUSIVE (BROKEN).

### 3.2 The qualifiers (frozen; computed by collect; in the verdict line)

- **Q1, map robustness:** the map cells per f_L reading from each cell's curve-or-census outcome (kappa_H with a
  target, those found by a census marked, without one, with a code failure); a lower bound wherever a cell has no census.
- **Q2, truncation:** targets under both f_L readings, only one (which), or neither, from the same outcomes; a lower
  bound wherever a cell has no census.
- **Q3:** V050, VM3, Vmix and VMPP-light at B* (curve target or not).
- **Q4, (b)-internal (m10):** at every target cell (referee r2's m1) -- a curve target: its window fits, as below; a
  census target: its census roots in W_exp -- and at B*: the sign of the phi_d diagonal mass^2 along B*'s window (PASS
  path: the consistent curve
  fits inside each W_exp interval, or the consistent fits bracketing an interval that contains none) or at its closest
  roots (FAIL path, and a PASS-path B* without W_exp: the consistent curve fits closest to 172.57 GeV, or all fits if none
  is consistent), and the kappa_H at which it turns positive there (s^2 kappa_H = 2 c_pi2R/g_R^2). The phi_d mass^2 is
  recorded at every point of every curve. [ACCEPTED READING for the point selection]
- **Q5, stand-in-limited** (M3), over the kill-window roots of every censused cell.
- **Q6, trans-Planckian** (m7): the cells whose target (curve or census) lies only above 10^19.09 GeV; a JOINT-PASS whose
  every target is of that kind is shown "(trans-Planckian)".
- **Q7, stand-in strain** (recorded; no label effect; the author's decision of 6 October 2026): f(k_tr), f(k_tr)/sqrt(4 pi)
  and the minimum of Phi's quartic on [m_R, k_tr) (c_Phi1 of the full running) at (i) the kill-window roots of every
  censused cell (FAIL and INCONCLUSIVE paths), (ii) B*'s window fits -- the consistent curve fits inside W_exp -- or,
  without any, its closest
  roots (PASS path), and (iii) every map cell's closest root (consistent or not). A failure through (c) driven by a
  near-bound f is stand-in strain, which Q5's (d)/f-range definition does not cover. (Item 2's root summaries carry c_Phi1's
  minimum through R11's log, as their light-direction flags.)

### 3.3 The verdict line

- The label with its reason and its qualifiers (stand-in-limited; reading-conditional; trans-Planckian), every map
  cell's census label (FAIL and INCONCLUSIVE paths), the targets with their sources (curve or census), the qualifiers
  Q1-Q7.
- The kill-window roots of the censused cells with their failing conditions; per map curve the same.
- G0's target, W_exp and M_t,min against M-Sigma's (M2), and the per-point comparison.
- PASS path: each rung's outcome and T_M3, the largest rung with a target and option 1's strict passes (H1, H2) at or
  below it (an extrapolation). FAIL and INCONCLUSIVE paths: G1 and G2 at B* with their targets.
- RV-c-light (the f_L = f cells and VMPP-light); the f_L = 0 cells' light-direction dip against the X_L directions' own
  minimum.
- K12's status; the declared inputs of sec. 0.4; the caveats of sec. 0.3 (C-r, C-q, C-2L, C-qL, C-k, C-thr, C-II, C-T0,
  C-MPP).
- collect checks that every record it reads was made under this prefix in this mode with the declared declaration, by the
  same `msj_common.py` and `msj_run.py`, that each census was made from the map curve it reads, and that the stage-2
  curves are declared at the schedule's B*. In a real run a missing record or a mismatch makes the verdict INCOMPLETE.
  Records from more than one run number (jobs rerun or resumed under a new run number) are a recorded deviation.

## 4. Stated priors (the author's; revised on 6 October 2026 with the target T_33)

- **JOINT-PASS 55 % (robust 5 %, conditional 50 %); JOINT-FAIL 30 % (mostly stand-in-limited or strained, Q5 and Q7);
  INCONCLUSIVE 15 %.** (Revised on 6 October 2026 with the target T_33.)
- The previous revision (50/35/15) followed the Sigma-free dry evidence of dry run 14 at the u3 value (sec. 0.5; not
  decisive): every map cell's anchor root failed (c), with f(k_tr) at or beyond its bound for f_L = 0 and M_t ~ 168 GeV
  for f_L = f; the larger target T_33 asks less of the stand-in's f.
- Basis: M-Sigma's theta = 0 curve rises steeply with k_tr (172.3 GeV near 10^15.5-16, 176.5 GeV at Mbar_Pl), so a
  downward shift tends to move the window up rather than close it; small kappa_H and a lower target raise M_t in the
  proxies (R3, R4, VkHm); the main risk is (d) at s_min (lambda_s(m_R) is positive only through the R-side stand-in's
  Majorana box, and every Sigma-free proxy at theta > 0 lost the 10^16.50 point to (d) or a no-fit); kappa_H 7.9 and
  15.8 likely fail (R5). (Unchanged by round 2: the census of every cell can only turn a FAIL into a PASS.)
- (Replaced: the priors of 6 October morning JOINT-PASS 50 % (robust 5, conditional 45), JOINT-FAIL 35 % (most of it
  stand-in-limited or strained), INCONCLUSIVE 15 %; the v4 priors of 5 October JOINT-PASS 60 % (robust 10, conditional
  50), JOINT-FAIL 25 % (about half stand-in-limited), INCONCLUSIVE 15 %; the v3 priors JOINT-PASS 45 %, JOINT-FAIL 40 %
  (robust 30, marginal 10), INCONCLUSIVE 15 %; the v2 priors 40/45/15; the brief's original JOINT-FAIL 60 %, JOINT-PASS
  30 %, INCONCLUSIVE 10 %.)

## 5. What each outcome means (stated in advance)

- **JOINT-PASS (robust).** Every admissible declaration of the map has a target: the multiple-point fit and BAU-L's
  least-admixed sampled pass coexist in option 1's content at the level of this engine, whatever the heavy doublet's mass
  in BAU-L's range and whichever truncation reading of f_L. It remains weak evidence: the declared vacuum structure, the
  caveats (C-qL, C-k, C-thr, C-II, C-T0, C-MPP, C-r, C-q, C-2L) and the SM's own near-criticality bound it; the n
  mismatch of C-T0 stays open; Stage b (the singlet-fermion completion) is untested.
- **JOINT-PASS (conditional).** Some admissible declarations have a target: the joint is possible at least under these
  declarations; the cells without a target are not excluded where no census ran (one branch per point, dry run 19), so
  Q1 and Q2 are lower bounds there. Q2 says whether a target exists under both truncation readings or only under one
  (f_L = 0 is the parity-breaking, favourable reading) -- at least. Q4 says, at every target cell, whether the doublet
  ordering (b) holds in the declared potential there or needs terms outside it. Q6 flags targets only above the Planck
  mass. A pass via the census (no curve target) is the weakest form, and it carries the FAIL (or INCONCLUSIVE) path's
  stage 2 -- G0, the variants at the smallest-miss cell B*, G1 and G2 --, not the ladder: the pass's own ladder is not
  computed (referee r3's m6). B* (PASS) is the widest-window cell, the most favourable one: a variant with a target
  there (Q3) says less than one without (referee r2's m4).
- **JOINT-FAIL.** No grid declaration has a target: the least-admixed sampled pass and the multiple-point fit exclude
  each other in this engine at every kappa_H of the grid and both truncation readings, certified by the census of every
  map cell (each cell's full scan over n at every k point); between grid values a fold can move a root (F6). It
  excludes that sampled pass, not every pass of BAU-L (s_min is a sampled minimum); the ladder is not run on this path, and
  G1, G2 say how much admixture the fit tolerates with the interpolated target. If stand-in-limited (Q5), the FAIL rests on
  the Majorana stand-in (the (d) closures come from lambda_s, which only the stand-in's box keeps positive) and on T_33. A
  FAIL through (c) at roots whose f(k_tr) lies near sqrt(4 pi) (Q7) is stand-in strain: a low target asks the stand-in's
  f for a heavy M_N, and its running drives Phi's quartic negative -- a strain of the stand-in that Q5's (d)/f-range
  definition does not cover; such a FAIL, too, rests on the stand-in and on the target (the u3 reading of dry run 14
  showed the low end). A JOINT-FAIL with "(reading-conditional: <variants>)" excludes the joint only under the declared
  readings: under the listed alternative -- the full-mass target V050, the heaviest-state reading VM3, the mixed
  matching Vmix or the light-direction multiple-point condition VMPP-light -- the fit has a curve target at B*.
- **JOINT-FAIL (MARGINAL).** No target at any grid declaration, but a consistent root in the kill window (or the
  neighbour or vertex rule) at a censused cell: the miss lies within the engine's own spread (0.38 GeV); the joint is not
  established and not excluded beyond that spread; the reading-conditional qualifier applies as for JOINT-FAIL.
- **INCONCLUSIVE.** This engine does not decide; the reason (a control, a code failure, unexplored points, the theta = 0
  baseline of M2) is recorded. A code failure in a map curve leaves INCONCLUSIVE only when the census of every map cell
  finds no target elsewhere (referee r3's m2); a code failure in a census voids its cell (m1).
- **In every case:** the result is a statement about Test M's engine with M-Sigma's truncation and this matching; the
  vacuum structure is declared (T2); habit B holds -- a failure is not answered with a new admixture, carrier or
  threshold.

## 6. Scripts, outputs, driver order and budget

- **The order** (the author): `python msj_controls.py --run N` first, then `python msj_drive.py --run N` -- the real-run
  driver (referee r3's m3; its sha256 recorded at the freeze), which runs steps 2-5 below with step 0 at every launch
  and starts nothing unless the controls record of run N shows every control passing (`--wait-controls` lets it be
  started first: it waits for that record). Every job runs with the same `--run N`; a job the schedule does not call
  for is refused before its log is opened; after stage 1 the driver launches only what a plan lists:
  0. **The scheduling hint** (the author's decision of 6 October 2026; our own processes only, no system setting changed,
     nothing persists): right after each job of steps 2-5 is launched -- the driver does it; for step 1 the author may
     run it by hand --, `python qos_set.py <pid>` (scripts/qos_set.py, sha256
     979e4dcbc872896e4ff8676d1bc882907ad1ffc956d1393d2e9ee3dcd6c8671e, recorded at the freeze) turns that process's power
     throttling off and sets its priority to below normal, so that it may use the performance cores while the user's own
     work keeps precedence.
  1. `python msj_controls.py --run N` (K7b and K12 with Sigma at theta = 0 here, after the freeze).
  2. **Stage 1** (twelve processes in parallel): `python msj_run.py curve Z1 --run N` ... `curve Z6`, `curve F1` ...
     `curve F6`.
  3. After the twelve: `python msj_run.py plan --run N` (plan1) prints the path, B*, the stage-2 curves, (FAIL and
     INCONCLUSIVE paths) the census queue (census_queue: every map cell's three parts, the closest cells first) and the
     jobs the schedule calls for (state['jobs']).
  4. **Stage 2** and, on the FAIL and INCONCLUSIVE paths, **stage 1b** as one queue on at most twelve processes: PASS
     path `curve G0`, `curve V050`, `curve VM3`, `curve Vmix`, `curve VMPP-light`, `curve L1`, `curve L2`, `curve L3`
     (eight processes); FAIL and INCONCLUSIVE paths `curve G0`, `curve V050`, `curve VM3`, `curve Vmix`,
     `curve VMPP-light`, `curve G1`, `curve G2` first, then `census <cell> p1|p2|p3` for the 36 parts in census_queue's
     order -- the jobs of plan1's list --, a new job started whenever a process finishes, every job to completion. Then
     plan2: with no new job listed, the queue is over.
  5. `python msj_run.py collect --run N` (once) -> msj_collect.json: the label, the qualifiers and the verdict line.
- **The driver's rules** (`msj_drive.py`; referee r3's m3):
  - it never reuses a run number: it refuses to start if run N has any log, record, checkpoint or driver file other than
    its controls record, and a fresh run (no `--resume`) also refuses latest records of an earlier run;
  - it refuses to start while another driver of the same output directory is alive (a live pid in that driver's start
    event and no end event): two drivers would overwrite each other's latest records;
  - it judges each job by its exit code and its files: exit 0 with its record, finished; a non-zero exit without a log,
    REFUSED before its log opened -- reported and dropped from the queue, never waited on; otherwise FAILED after
    start-up -- reported, never retried (its log is kept); a job is launched at most once by a driver run;
  - a job whose record exists is never relaunched, whatever code failures it records (rule 0.2.6 decides their effect);
  - `--resume R` with a new run number N continues run R: the plans list only the jobs whose records are missing, a
    census part with a checkpoint of run R takes over its finished points (`--resume R`), each launch is a recorded
    deviation, and the driver refuses to resume while a job launched by run R's driver is still running;
  - it refuses the development switches unless `--dry` is given, and a real run before the freeze;
  - every launch and exit is logged (`msj_drive_runN_log.txt`, `msj_drive_runN_events.jsonl`, the summary
    `msj_drive_runN.json`; each job's console output in `msj_drive_runN_<job>_console.txt`); exit code 0 means every
    job finished and the last plan lists no job, 1 an incomplete run, 2 a refusal to start or a failed plan or collect.
  (The builder's dry-run queue driver `scratchpad_copies/drv6.sh` ran dry runs 18-21; it is not used for the real run.)
- **Budget** (m12; measured in the builder's dry runs, build report secs. 6, 9-13; M-Sigma's real run for scale: its
  central curve 2.5 h, its census parts 4.3 h and 3.6 h, with 5-8 processes on this 12-core machine without the hint):
  - The machine's scheduling (measured in dry runs 8 and 13): without the hint Windows ran the twelve background
    processes on the four efficiency cores only (each about a quarter of a core); with the hint (step 0; from 19:52 in
    dry run 13 and in dry runs 14-21) all twelve threads ran at 100 %. The budget assumes the hint.
  - Measured with the hint (content LRT; three points per curve): the controls 115-147 s; at T_33 a secant fit
    20-70 s and a continuation step 20-45 s, so a curve whose points all fit by the secant takes 4-6 min; a point without
    a fit (the rule's scan) 14-17 min; a kappa_H = 15.8 cell, where the continuation stops and M-Sigma's four attempts
    and cold sweeps follow, 67-73 min; an inconsistent root's item-2 scan 9-10 min, and 20 min to more than 2 h per point
    near the f bound (dry run 14); a census point (116 scan points) 20-26 min. Stage 2 (dry run 18): G0 1.5 min; Vmix,
    VMPP-light, G1, G2 8-10 min; V050 22 min; L1-L3 35-57 min. Dry run 21 (this protocol's code; the FAIL path with
    the census of all twelve cells): stage 1 74 min of wall time (Z6, F6 68-73 min; the other cells 4-26 min); stage 2
    G0 1.7 min, G1, G2, Vmix, VMPP-light 5-7.5 min, VM3 9 min, V050 20 min; a census point 16-28 min with twelve
    processes busy (10^16.50 16-20.5 min; the anchor and 10^18.50 16.5-28 min; 13.2 CPU-hours for its 36 points); the
    queue of seven curves and 36 census parts (50,760 CPU-seconds, 70.5 min if perfectly packed) 77 min of wall time on
    twelve processes; collect under a second. Scaled to 19 points per cell (p1 7, p2 7, p3 5 points), the census costs
    about 6.9 CPU-hours per cell without Sigma, 83 CPU-hours for the twelve cells.
    The driver's dry runs (k grid {18.50} plus the anchor, twelve processes):
    - run 26 (FAIL): stage 1 took 52 min of wall time (Z6 52 min, F6 47 min, the other cells 3.5-6 min); plan 10 s;
      the queue of 43 jobs took 53 min (stage 2: G0 81 s, V050 101 s, G1 and G2 5-6 min, Vmix and VMPP-light 7 min,
      VM3 8 min; census points at the anchor and at 10^18.50 20-28 min, mean 23 min; the empty p1 parts 10 s each);
      collect 10 s; 1 h 45 min in all;
    - run 27 (`--resume 26`, one census part): 2.5 min waiting for its controls record, then 7 min (the census point
      400 s on an otherwise idle machine; plan 10 s twice; collect 10 s);
    - run 28 (PASS): running at the builder's handback (see build report sec. 13.4 (f)).
    The driver's own cost is a qos_set call at each launch and a poll every 10 s.
  - The real run (twenty points per curve, Sigma in the content; with the hint; scaled from these, M-Sigma's real run
    as the check of scale): stage 1 about 6-10 h (most cells 0.5-2 h; cells with scans at many points 3-6 h; the
    kappa_H = 15.8 cells, cold at many points, up to 6-10 h); stage 2 (eight curves on the PASS path, seven on the FAIL
    and INCONCLUSIVE paths) about 2-8 h; on the FAIL and INCONCLUSIVE paths the census of every map cell -- 12 cells x
    19 points = 228 census points of 20-60 min each, about 75-230 CPU-hours, i.e. about 7-20 h of wall time on twelve
    processes beside stage 2 (referee r2's estimate: +10-14 h with the hint). Wall time: PASS path about 8-18 h; FAIL
    and INCONCLUSIVE paths about 15-30 h; collect a few minutes. The driver's own cost is negligible (it polls every 10
    s); a --resume run costs the missing jobs only.

(Results follow below; nothing above this line was edited after the run.)

## Closure (7 October 2026): not run

- **The main run was never started.** Controls run 1 passed (K1-K14 ALL PASS;
  `results/msj_controls_run1_output.txt`), but `scripts/msj_drive.py --run 1` was not launched.
- **Why it was closed.** On 7 October 2026 the authors reviewed the programme and closed the line of
  phenomenological completion tests (`START_HERE.md`, "Since 27 September").
  - The fibre enters this test only through the Pati-Salam group, left-right parity and g_L = g_R.
  - So its outcome would bear on generic left-right-symmetric Pati-Salam models, not on the metric bundle.
  - Its first referee had also found that each of three free declared inputs (kappa_H, f_L and the seesaw
    target) could decide the label.
- **No label is assigned.**
- **The frozen record is intact.** Nothing above the marker was changed, and the frozen prefix
  (sha256 20151c61...8988, frozen 6 Oct 21:50:40) still verifies.

## Reopened (10 November 2026)

- **Reopened at the author's request** ("do both neutrinos at point a, and bau-d and m-j", 10 Nov), after the author
  asked whether the Higgs, the signs and the neutrinos are a better place for progress than the vacuum. The closure
  record above is not edited. The reason it gave still holds: the outcome bears on generic left-right-symmetric
  Pati-Salam models with these declared inputs, not on the metric bundle.
- **Checked before the launch.**
  - The five script hashes equal those of the freeze record (`notes/test_mj_2026-10-01/freeze_record.txt`):
    msj_common f4c6676c, msj_controls e4de3efc, msj_run 997e398a, msj_drive 9a609803, qos_set 979e4dcb.
  - No log, record or checkpoint of a main run exists; `results/` holds the controls record of run 1 only (6 Oct,
    K1-K14 ALL PASS).
  - The scripts verify the frozen prefix (20151c61...8988) at start-up and refuse to run otherwise.
- **The run.** `python msj_drive.py --run 1` from `scripts/`, with the protocol's defaults (twelve processes, the
  scheduling hint). Results are appended after this section, verdict first.
- Test BAU-D, named in the same request, had already been reopened and run on 8 October (H2 DELTA-DEPENDENT/MAJOR,
  H1 UNDECIDED; its own RESULTS file). It is not run again.

### Run 1 was killed by a restart of the machine (11 November 2026)

- **What happened.** Run 1 started at 19:01:36 on 10 Nov. At 03:29 on 11 Nov Windows Update restarted the machine
  (System log, event 1074, twice: 03:29:25 and 03:32:21). All twelve curve jobs and the driver died with it. The
  driver wrote no end event; its shell reported exit code 4, which is not one of the driver's own codes.
- **What run 1 left.** Twelve curve logs (`results/msj_curve_{Z,F}{1-6}_run1_output.txt`, last written 01:54 to
  03:29) with 9 to 15 of the 19 grid points each, and the driver's log and events file. No curve record, plan,
  census or collect file exists. Curve jobs keep no checkpoint, so nothing of run 1 can be taken over, and
  `--resume` refuses when there is no job record. **No number of run 1 is a result.** Its files are kept.
- **Run 2.** A fresh run under a new run number, as rule 0.2.6 requires: `python msj_controls.py --run 2`, then
  `python msj_drive.py --run 2`, with the same code (hashes unchanged) and the same environment (thread limits 1).
  The controls of run 2 started at 06:53 on 11 Nov and all passed; the driver started at 06:58:30 and launched the
  twelve curves. This is a recorded deviation: the main run is run 2, not run 1.
  - [REF-FIX m4] The controls log of run 2 starts at 06:54:17, not 06:53.

## Results of run 2 (12 November 2026)

*Written by the main session from the collector's record (`results/msj_collect_run2.json`, log
`results/msj_collect_run2_output.txt`) and the twenty curve records of run 2. Not refereed. The label and the
qualifiers Q1-Q7 are the collector's, computed by the frozen rules; the section "What limits the pass" is the main
session's reading and is marked as such.*

*[REF-FIX m9] Refereed once after the run (`notes/test_mj_2026-10-01/referee_run2.txt`, 12 Nov): THE LABEL STANDS
WITH CHANGES. The dispositions (`notes/test_mj_2026-10-01/DISPOSITIONS_MJ_RUN2.txt`) take precedence over this
section and over the referee's report. The corrections are the lines tagged [REF-FIX ...] and the subsection "After
the referee"; no line written before the referee was removed or altered. The largest change: limit 1 below ("the
parity-breaking reading only") is true of the 0.25-decade grid, not of the model.*

### Verdict

- **JOINT-PASS (conditional)** by the frozen rule of sec. 3.1 (second row): 6 of the 12 map cells have a target, all
  six on their curves, none by a census.
- **The six are the f_L = 0 cells, at every kappa_H of the grid** (0.128 to 15.8). No f_L = f cell has a curve
  target.
- **The f_L = f cells are not excluded.** The run took the PASS path, so no census ran; by the frozen rule a cell
  without a census is not excluded (one branch per point). Q1 and Q2 are lower bounds.
  - [REF-FIX M1] Post hoc they are more than "not excluded": four of them (kappa_H 1 to 15.8) have a consistent fit
    inside W_exp between grid points ("After the referee", item 2). The label and Q1, Q2 do not change.
- **In the protocol's words (sec. 5):** the joint is possible at least under these declarations -- the
  multiple-point fit of M_h and M_t coexists with BAU-L's least-admixed sampled pass (sin^2(theta) = 0.1317,
  target T_33 = 0.0323 eV) in option 1's content, in this engine, under the truncation reading f_L = 0. f_L = 0 is
  the parity-breaking, favourable reading.
  - [REF-FIX M1] "Under the truncation reading f_L = 0" says where the frozen grid shows the pass. It is not a
    limit of the model: see the line above.
- **Priors.** JOINT-PASS (conditional) carried 50 % (sec. 4). The dry runs without Sigma had shown the same label on
  three cells (Z1-Z3); the real run has it on six.
- **Nothing changes in the count of declared inputs.** The test is a consistency check of a left-right-symmetric
  Pati-Salam model with these declared inputs (the closure record above); it removes none of them.

### After the referee (12 November 2026; [REF-FIX]; post hoc where marked)

*Written by the main session from the referee's report and its stored job records, after checking them
(`notes/test_mj_2026-10-01/main_check_run2/check_referee.py`: ALL CHECKS PASS). "Post hoc" marks numbers computed
off the run's k grid or with another target, outside the frozen rules. None of them changes the label, the
collector's qualifiers or any stored number of the run. The referee's driver ran the frozen engine under the frozen
prefix, pins and inputs with no development switch.*

1. **[S2] Each solution curve begins at a fold.** For kappa_H >= 1 (the cells with 0.128 and 1/3 were not looked
   at), near the low-k end of the curve, M_h(n) at fixed k_tr is a single hump.
   - Where the hump's top is below 125.20 GeV there is no fit. Where it is above there are two roots, a lower-n
     and an upper-n one. The run's curve follows the upper one. The two merge at a fold, the low-k end of the curve.
   - Along the pair M_t runs from far above the window (lower root) to below it (upper root), so the window
     172.57 +- 0.58 GeV is crossed near the fold. The 0.25-decade grid with linear interpolation sees the crossing
     only if it falls next to a grid point.
   - The run's own records already hold the lower root at high k: 25 consistent roots of the record-only scans in
     Z5, Z6, F5 and F6, with n = 0.39-0.69 and M_t = 183-194 GeV. The write-up above did not mention them.
   - A census would not have found the targets of item 2 either: it scans n at the grid points of k only. The
     referee's one census-style point (F5 at 10^16.25 GeV, 116 of 116 scan points solved) finds two consistent
     roots, 176.52 and 169.16 GeV, and no target.

2. **[M1] The parity image f_L = f has targets between the grid points (post hoc).** Four consistent roots inside
   W_exp, each found twice by the referee (a scan in n refined by bracketing and validated by the engine; and the
   frozen fit rule started from an n the referee chose):

   | cell | kappa_H | log10 k_tr | n | M_t (GeV) | root of the pair | lambda_s | phi_d mass^2 / m_R^2 | f/sqrt(4 pi) |
   |---|---|---|---|---|---|---|---|---|
   | F3 | 1 | 15.375 | 0.7528 | 172.511 | lower | +0.0031 | +0.036 | 0.17 |
   | F4 | 3 | 15.625 | 0.9007 | 172.457 | lower | +0.0239 | +0.210 | 0.20 |
   | F5 | 7.9 | 16.085 | 1.0714 | 173.074 | lower | +0.0915 | +0.632 | 0.26 |
   | F6 | 15.8 | 16.57 | 1.3266 | 172.251 | upper | +0.2581 | +1.228 | 0.33 |

   - Each satisfies (a)-(d), satisfies (c) on the light direction as well (the reading RV-c-light), and has the
     doublet ordering inside the declared potential. None of the six f_L = 0 targets has the last two together.
   - **They are narrow, and no width is computed.** Bounds from computed points: F4's window lies inside
     10^15.50-10^15.6875 GeV, F5's inside 10^16.0625-10^16.095, F6's inside 10^16.50-10^16.58; F3's has no
     computed upper bound. The referee estimates 0.005 to 0.04 decades each.
   - F3's root has lambda_s = +0.0031 at the matching scale: on the edge of condition (d).
   - At F3, F4 and F5 the root inside the window is the lower one of the pair; the upper one, which the curve
     follows, lies 1.84, 1.21 and 0.74 GeV below 172.57 GeV at the same k. A census counts either root.
   - Not known: whether these windows survive the reading variants of Q3 or the n-corrected target (item 4 shows
     the comparable windows of Z5 and Z6 move by more than their width); F1 and F2 were not probed.

3. **[S1] Z5 and Z6 off the grid (post hoc).** Both targets are real and do not rest on the interpolation.
   - Z5: consistent roots inside W_exp at 10^16.21 GeV (172.788 GeV) and 10^16.28 GeV (171.998 GeV). The branch
     continues below the grid fit at 10^16.25 to a fold near 10^16.18-16.19 GeV; the window is about
     10^16.19-10^16.28 GeV (edges interpolated), its lower end set by M_t, not by the end of the fits.
   - Z6: a consistent root inside W_exp at 10^16.875 GeV (172.722 GeV); the window is about 10^16.84-10^17.03 GeV.
   - [m5] Z5's consistent fit at 10^17.75 GeV (171.953 GeV) is 0.037 GeV outside W_exp and the fit at 10^18.00
     (172.413 GeV) fails (c): a second window may open in between. Not computed; the phi_d mass^2 is negative
     there.

4. **[S3] The seesaw target at Z5 and Z6 (post hoc; caveat C-T0).** The reading variants ran at B* only. With the
   target taken at the fit's own n (0.0362 eV at Z5, 0.0400 eV at Z6, the referee's interpolation of the
   protocol's recorded T_33(n); one value per cell):
   - the grid fits the two windows rest on are no longer roots (the hump's top falls to 121.95 GeV at Z5
     10^16.25, and M_h stays at or below 120.24 GeV over the scanned n at Z6 10^17.00);
   - a consistent root inside W_exp with the doublet ordering reappears higher: Z5 at 10^16.45 GeV (172.206 GeV),
     Z6 at 10^17.35 GeV (172.605 GeV).
   - So "TARGET at Z5 and Z6" holds as an existence statement at these two target values, while the window moves
     up by about 0.2 and 0.4 decades, more than its width. At B* the map curve (0.0323 eV) and V050 (0.050 eV)
     bracket the effect: both have a target and differ by at most 0.2 GeV inside the window.

5. **[S6] The windows side by side.**

   | cells | f_L | kappa_H | width in decades of k_tr | doublet ordering | (c) on the light direction |
   |---|---|---|---|---|---|
   | Z1-Z4 | 0 | 0.128-3 | 0.62-0.98 (grid) | needs terms outside the declared potential | fails |
   | Z5 | 0 | 7.9 | 0.06 (grid); about 0.09 (post hoc) | inside | fails |
   | Z6 | 0 | 15.8 | 0.155 (grid); about 0.16-0.2 (post hoc) | inside | fails |
   | F3-F6 | f | 1-15.8 | not computed; F4 < 0.19, F5 < 0.033, F6 < 0.08 (post hoc) | inside | holds |
   | F1, F2 | f | 0.128, 1/3 | none on the grid; not probed off it | - | holds on the grid fits |

   Every window with the ordering inside the declared potential lies next to a fold.

6. **What the referee checked and found right.** The label, the path, B* = Z1, the stage-2 list and the absence of
   a census (sec. 1.3, 3.1); all twenty curve records. Five fits recomputed with the frozen engine (Z5 at 10^16.25,
   Z6 and Z1 at 10^17.00, F1 at 10^16.00, L2 at 10^17.00) equal the stored fits in every digit; Z5's root was also
   reached by bracketing from the other side. Q4's formula and numbers. Every number of this section except those
   corrected under m1, m2, m4 and S1.

7. **Integrity.** The five script hashes equal the freeze record; the prefix, pins and inputs verify. The referee
   found no rule, number or file above the marker changed after results.
   - [m8] Run 1's partial logs agree with run 2's at all 165 points printed in both. Run 1 remains no result.
   - Run 2 was not blind to stage 1 (run 1's logs existed when it was launched). Harmless: the code is unchanged
     and deterministic and no choice was made in between.
   - The thread limits are set in code by the pinned module `bau_common.py` at import, not by the shell; no log
     prints them.
   - [REF-FIX-2, 12 Nov] The line above is wrong and is withdrawn. `bau_common.py` is imported by the controls
     only, and its pins have no effect there (protocol sec. 0.2). No frozen script sets the thread limits: the
     main session set them to 1 on the driver's command line and the driver hands its environment to every job.
     No file of the run records them, so the referee's remark stands: not verifiable from the records. The
     referee's five replays, run with the limits at 1, equal the stored fits in every digit.

8. **Still unchecked.** The engine's physics and the controls (not rerun); the collector's Q7 and RV-c-light code
   by separate code; any fit above 10^17.35 GeV; every edge and width of an off-grid window; F1, F2 and Z1-Z4
   near their low-k ends; the variants of Q3 anywhere but at B*; BAU-L's side of the joint.

### What limits the pass (the main session's reading; not part of the frozen rules)

1. **It holds on the parity-breaking reading only.** With the parity image f_L = f, every curve's consistent fits
   lie 1.6 to 3.9 GeV below the top mass (table below). Whether a second branch has a target there is not known: no
   census ran.
   - [REF-FIX M1, m2] Withdrawn as a statement about the model; it is true of the 0.25-decade grid. Off the grid
     the parity image has consistent fits at the top mass at kappa_H 1 to 15.8, in windows of at most a few
     hundredths of a decade next to the fold of each solution curve ("After the referee", item 2). "1.6 to 3.9
     GeV below" is the closest consistent grid fit of each curve; the grid fits span 1.6 to 6.6 GeV below.
2. **No cell has both a wide window and the doublet ordering inside the declared potential** (Q4).
   - Z1-Z4 (kappa_H 0.128 to 3) have windows of 0.62 to 0.98 decades in k_tr, but the phi_d diagonal mass^2 is
     negative along them: the ordering (b) needs terms outside the declared potential there. It would turn positive
     only at kappa_H above 6.0 to 14.7, far above those cells' own values.
   - Z5 and Z6 (kappa_H 7.9 and 15.8) have the ordering inside the declared potential, but each window rests on a
     single consistent grid point (0.059 and 0.155 decades), and Z5's sits at the lower end of its curve
     (edge-limited: no fit below 10^16.25 GeV).
   - [REF-FIX S1, S3, S6] The limit stands and is sharper: every window with the ordering inside the declared
     potential lies next to a fold and is narrow (item 5). "No fit below 10^16.25 GeV" is wrong: there is no fit
     at the next grid point, 10^16.00 GeV, and the branch continues to a fold near 10^16.18-16.19 GeV (item 3).
     Both windows move by more than their width with the n-corrected target (item 4).
3. **Condition (c) is on Phi's quartic, not on the light direction** (I-16, option (A), chosen before the freeze
   after the builder's dry run 5 and disclosed there). With f_L = 0 the light direction's tree quartic is negative
   below k_tr at every point (C-qL): at Z1 its minimum runs from -1.3e-4 to -9.3e-3, which is 0.5 to 16 % of the
   X_L directions' own minimum. The protocol treats this as a caveat of the truncated model, not as a failure of
   the fit; the pass carries it.
   - [REF-FIX S4] The range quoted is over all sixteen fits of Z1, five of them inconsistent. On B*'s window the
     dip is -1.5e-4 to -1.8e-4, 0.5-0.6 % of the X_L minimum, and sits 1.3-1.7 e-folds below k_tr. The larger
     number is the other one: the X_L directions' own quartic is -0.026 to -0.035 there, and -0.013 to -0.062 over
     all 85 f_L = 0 fits. All six targets of the map lie in the reading in which the truncated model's X_L
     direction is unbounded below. The targets of item 2 do not: there (c) holds on the light direction.
4. **The admixture is confined to the bottom of BAU-L's sampled passes.** At B* the ladder has a target at s_min
   (0.1317) and at L1 (0.1802), and none at L2 (0.2523) or L3 (0.5135). Of option 1's strict passes, 1 of 9 (H1) and
   1 of 49 (H2) lie at or below L1 -- the two that were tested. A ladder, not a bisection, and at B* only.
   - [REF-FIX S5] The first sentence is withdrawn. Four passes were tested, at B* = Z1 only. L2 and L3 fail (d)
     alone; they carry the largest (3,3) targets (0.077 and 0.085 eV) and have the smallest f(k_tr) (0.12-0.51
     and 0.07, against 1.14-1.58 on B*'s window). V050 and L1 fail (d) in the same way at their three lowest
     fits, where f(k_tr) is 0.33-0.55. The failure tracks the size of the target through a small f, not the
     admixture as such. The T_M3 reading of the rungs was not run.
5. **The windows lie below the Planck scale.** k_tr = 10^16.25 to 10^17.75 GeV in the six cells; at the anchor
   (Mbar_Pl, 10^18.39 GeV) every f_L = 0 fit fails (c). The admixture moves M-Sigma's window (10^15.25 to
   10^16.53 GeV at theta = 0) up by about one decade.
   - [REF-FIX m3] V050 (the same admixture and kappa_H with the target 0.050 eV) is consistent at the anchor and
     at every fit from 10^16.25 to 10^19.50 GeV. So the loss of (c) at the anchor in the map comes with the low
     target, not with the admixture. The f_L = f windows of item 2 lie lower still, at 10^15.4 to 10^16.6 GeV.
6. **B* is the most favourable cell** (sec. 5): the four reading variants all having a target there (Q3) says less
   than one without would have.
   - [REF-FIX S3] The four variants ran at B* only. They say nothing about Z5 and Z6, the only grid targets with
     the ordering inside the declared potential, nor about the f_L = f windows of item 2.

### The run

- **Controls** (run 2, 11 Nov 06:53-06:58): K1-K14 all pass.
  - [REF-FIX m4] The controls log starts at 06:54:17 and reports 250 s: 06:54-06:58.
- **The driver** started at 06:58:30 on 11 Nov and finished at 07:55:06 on 12 Nov (89,796 s, 24.9 h), exit code 0:
  every job finished and the last plan lists no job.
  - Stage 1, the twelve map curves: 06:58:32 to 01:44:44 (18.8 h; each curve 16.5 to 18.8 h).
  - plan1: stage 1 complete, path PASS, B* = Z1 (the widest window), eight stage-2 jobs.
  - Stage 2 (G0, V050, VM3, Vmix, VMPP-light, L1, L2, L3): 01:45:05 to 07:54:06 (6.2 h).
  - plan2: no job left. collect: 10 s.
- **The budget was exceeded.** The protocol estimated 8-18 h on the PASS path; the run took 24.9 h. The high-k
  grid points are the slow ones with twelve jobs running. No rule depends on the budget.
- **Deviations.** The driver's and the collector's lists are empty. The one recorded deviation is the run number
  (run 2 after run 1 was killed by a restart; above).
- **Records.** All twenty curve records were made under the frozen prefix (20151c61...8988), in real mode with no
  development switch, by the same `msj_common.py` and `msj_run.py` (f4c6676c, 997e398a), with every pinned module
  and input record verified. None records a code failure. The collector lists nothing incomplete.

### The map (stage 1; sin^2(theta) = s_min = 0.1317, target T_33 = 0.0323 eV)

W_exp is the range of log10(k_tr/GeV) where the consistent fits have |M_t - 172.57| <= 0.58 GeV. "Grid points" counts
the consistent grid fits inside it. "Miss" is the collector's: negative inside the window.

| cell | f_L | kappa_H | W_exp (log10 k_tr) | width | grid points | miss (GeV) | label |
|---|---|---|---|---|---|---|---|
| Z1 | 0 | 0.128 | 16.332-17.307 | 0.975 | 4 | -0.439 | TARGET |
| Z2 | 0 | 1/3 | 16.429-17.351 | 0.922 | 4 | -0.515 | TARGET |
| Z3 | 0 | 1 | 16.671-17.487 | 0.816 | 3 | -0.410 | TARGET |
| Z4 | 0 | 3 | 17.133-17.750 | 0.617 | 3 | -0.572 | TARGET (edge-limited above) |
| Z5 | 0 | 7.9 | 16.250-16.309 | 0.059 | 1 | -0.267 | TARGET (edge-limited below) |
| Z6 | 0 | 15.8 | 16.875-17.030 | 0.155 | 1 | -0.071 | TARGET |
| F1 | f | 0.128 | none | 0 | 0 | +1.011 | no curve target |
| F2 | f | 1/3 | none | 0 | 0 | +1.152 | no curve target |
| F3 | f | 1 | none | 0 | 0 | +1.531 | no curve target |
| F4 | f | 3 | none | 0 | 0 | +1.845 | no curve target |
| F5 | f | 7.9 | none | 0 | 0 | +2.834 | no curve target |
| F6 | f | 15.8 | none | 0 | 0 | +3.304 | no curve target |

- **B* = Z1 along its window:** n* = 1.31-1.48, M_t = 172.14-173.06 GeV, f(k_tr) = 1.14-1.58, every fit consistent
  ((a)-(d)). Its fits turn inconsistent through (c) from 10^18.00 GeV upwards.
- **Z5:** the one fit in the window is the lowest of its curve (10^16.25 GeV, M_t 172.257 GeV); below it there is
  no fit (the grid's largest consistent M_h is 120.2 GeV at 10^16.00 GeV), and the next fit gives 171.132 GeV.
  - [REF-FIX S1] "Below it there is no fit" holds for the grid only. Off the grid: "After the referee", item 3.
- **Z6:** the one fit in the window is at 10^17.00 GeV (172.060 GeV), on a steep stretch: 174.245 GeV at 10^16.75
  GeV and 171.479 GeV at 10^17.25 GeV. The fits at 10^18.00 to 10^18.50 GeV return near the top mass (171.77 to
  172.57 GeV) but fail (c).
  - [REF-FIX m1] Z6's miss in the table is -0.070 (record -0.07046), not -0.071.
- **The f_L = f cells:** the consistent fits have M_t = 168.4-171.0 (F1), 168.3-170.8 (F2), 168.0-170.5 (F3),
  167.2-170.1 (F4), 166.0-169.2 (F5) and 166.7-168.7 GeV (F6); the closest lies 1.59, 1.73, 2.11, 2.43, 3.41 and
  3.88 GeV below 172.57 GeV. Their f(k_tr) is unstrained (0.63-1.46 on F1). The only roots inside the kill window
  are inconsistent ones at 10^18.75 to 10^19.00 GeV (F1, F2, F4), failing (a), (b) and (c) with f(k_tr) beyond
  sqrt(4 pi).
  - [REF-FIX M1, S2] These are grid statements. Off the grid F3-F6 have consistent roots inside W_exp (item 2),
    and the records hold a second family of consistent roots far above the window (item 1).
- **The collector's printed label for these cells is "NO TARGET (robust)".** That is the curve-level wording
  inherited from M-Sigma's member rules. Under this protocol's map rule a cell without a census is not excluded,
  so the table says "no curve target".

### The qualifiers (the collector's)

- **Q1, map robustness:** f_L = 0: targets at all six kappa_H; f_L = f: none at any. No census, no code failure;
  lower bounds.
- **Q2, truncation:** only f_L = 0 (a lower bound).
- **Q3, readings at B*:** V050, VM3, Vmix and VMPP-light all have a curve target.
- **Q4, the doublet ordering:** the phi_d diagonal mass^2 along each target cell's window, and the kappa_H at which
  it would turn positive there:
  - Z1 negative (6.01-11.52), Z2 negative (6.05-11.55), Z3 negative (7.90-11.63), Z4 negative (11.83-14.75);
  - Z5 positive (above 4.33; the cell has 7.9), Z6 positive (above 9.90; the cell has 15.8).
- **Q5, stand-in-limited:** not applicable (no census).
- **Q6, trans-Planckian:** no target lies above 10^19.09 GeV.
- **Q7, stand-in strain** (recorded): along B*'s window f(k_tr)/sqrt(4 pi) = 0.32-0.45 and Phi's quartic stays
  non-negative (minimum +1.4e-8 to +2.1e-8). The closest roots of Z5 and Z6 are inconsistent ones at 10^18.0 and
  10^18.5 GeV (ratio 0.68 and 0.97, failing (c)); those of the f_L = f cells lie at 10^18.75 to 10^19.25 GeV with
  the ratio at 1.16-1.67.

### Stage 2 at B* = Z1

| curve | what changes | W_exp (log10 k_tr) | outcome |
|---|---|---|---|
| G0 | theta = 0, target 0.050 eV (the baseline) | 15.250-16.519 | TARGET (edge-limited below) |
| V050 | target 0.050 eV | 16.250-17.501 | TARGET (edge-limited below) |
| VM3 | target T_M3 = 0.0258 eV | 16.242-17.146 | TARGET |
| Vmix | the mixed matching | 16.344-17.348 | TARGET |
| VMPP-light | multiple-point condition on the light direction | 16.057-17.021 | TARGET |
| L1 | sin^2 = 0.1802, target 0.0403 eV | 16.762-17.808 | TARGET |
| L2 | sin^2 = 0.2523, target 0.0774 eV | none | no curve target |
| L3 | sin^2 = 0.5135, target 0.0854 eV | none | no curve target |

- **L2:** sixteen grid fits and the anchor's, none consistent: each fails (d) alone (lambda_s at the matching
  scale -0.010 to -0.027), with M_t = 155.0-171.0 GeV.
- **L3:** no fit on the grid except at 10^19.50 GeV (M_t 172.338 GeV), which fails (d).
  - [REF-FIX m7] That fit is inside W_exp and fails (d) alone (lambda_s -0.071); it lies above 10^19.09 GeV.
- **The ladder's reading** (an extrapolation, conditional on the (3,3) reading of the target): the largest rung
  with a target is L1. Option 1's strict passes at or below it: H1 1 of 9 (s_min itself), H2 1 of 49 (L1 itself).
  - [REF-FIX S5] Why L2 and L3 fail: limit 4 above, as corrected.
- **RV-c-light** (condition (c) on the light direction): the f_L = f cells stay without a curve target;
  VMPP-light keeps its target. For the f_L = 0 cells this reading fails every point by construction (sec. 0.3);
  their recorded light-direction dips are in the collector's log.

### The baseline G0 (rule M2) and K12

- G0 has a target, so rule M2 does not apply (it concerns a JOINT-FAIL only).
- G0 against M-Sigma's central curve: W_exp 10^15.25-10^16.519 against 10^15.25-10^16.532 GeV; the smallest M_t
  172.2916 against 172.2896 GeV (both at 10^15.50 GeV); 19 common fits, M_t differences 0.002 to 1.215 GeV, no
  change of status; the consistency flag changes at 10^18.50 to 10^19.25 GeV (M-Sigma's consistent, G0's not).
  - [REF-FIX m3] Inside W_exp the two differ by 0.002 to 0.015 GeV; 1.215 GeV is the point at 10^19.50 GeV alone.
- K12 (the theta = 0 baseline with Sigma, in the controls): PASS.

### The main session's check

- `notes/test_mj_2026-10-01/main_check_run2/check.py` (standard library; output `check_run1_output.txt`): ALL
  CHECKS PASS.
  - The frozen prefix verifies, before and after this section was appended.
  - Each of the twenty curve records: prefix, run 2, real mode, pinned modules and inputs, no code failure.
  - W_exp and the kill window of every curve, recomputed from the stored fits by separate code, equal the
    collector's to the three decimals printed; the target flag of every curve agrees.
  - No f_L = f curve has a consistent fit within 0.961 GeV of 172.57 GeV.
- The check recomputes no fit. It tests the collector's bookkeeping, not the engine.
- [REF-FIX m6] The check has two outputs, `check_run1_output.txt` (before this section was appended) and
  `check_run2_output.txt` (after). They are identical; "run1" and "run2" there are runs of the check, not of the
  test.
- [REF-FIX] After the referee: `check_referee.py` in the same folder (output `check_referee_output.txt`): ALL
  CHECKS PASS. It reads the referee's stored job records against the run's records: the five replays equal the
  stored fits; the four f_L = f roots agree on the referee's two routes, satisfy every condition and carry the
  cell's own kappa_H and target; the bounding points, the Z5 and Z6 roots, the census-style point and the numbers
  behind m1-m7, S4 and S5. It recomputes no fit either.

### Not established

- **Whether the f_L = f cells have a target on another branch** (no census on the PASS path).
  - [REF-FIX M1] Answered in part, post hoc: F3-F6 have targets, on the same pair of roots near its fold (item 2).
    Still open: F1 and F2; the widths of those windows; whether they survive the variants of Q3 and the
    n-corrected target.
  - [POST-CHECK, 12 Nov] Check M-J-FW (`notes/test_mj_fold_windows_2026-11-12/CHECK_MJ_FW.txt`; its own frozen
    rules; post hoc for this test; not refereed) traced the solution curves through their folds. Verdict
    PARITY-WINDOW-KEPT: F4, F5 and F6 keep a consistent window at the top mass with the frozen target (0.037,
    0.006 and 0.0125 decades of k_tr) and with the target at the fit's own n (0.155, 0.140 and 0.130 decades, at
    other k_tr). F3 has one with the frozen target only (0.105 decades, lambda_s +0.002 to +0.004; a labelled
    deviation). No window was found for F1 and F2: their curves end at the edge of the engine's domain with M_t
    at most 171.2 GeV. With the target at the fit's own n the windows of Z5 and Z6 are 0.24 and 0.28 decades
    wide. The variants of Q3 were not run. The label and the qualifiers of this test do not change.
  - [POST-CHECK-FIX, 12 Nov] The check was then refereed (its `DISPOSITIONS_MJ_FW.txt` takes precedence). Its
    verdict stands. Three statements of the line above are corrected:
    - F1 and F2 do have fits at the top mass with the frozen target: the check's driver had lost their curves.
      They are wide formal windows (0.144 and 0.142 decades) with lambda_s of about 1e-4 and the doublet ordering
      outside the declared potential. F3's window is of the same kind (lambda_s 0.002 to 0.004). Whether such
      fits count is not decided.
    - The widths quoted "with the target at the fit's own n" are not tolerances on k_tr. At a fixed target the
      window stays narrow (0.006 to 0.008 decades at F5); the longer range is that window moving with the target.
    - That target is the protocol's C-T0 formula, a hybrid normalisation; no BAU-L pass is known at n other
      than 1.
- **The caveats of sec. 0.3 stand** (C-r, C-q, C-2L, C-qL, C-k, C-thr, C-II, C-T0, C-MPP). In particular C-T0: Test
  BAU-L's passes are computed at n = 1, while the fit has n* = 1.31-1.48 along B*'s window.
  - [REF-FIX S3] At B* the effect is bracketed by the map curve and V050. At Z5 and Z6 it moves the window by
    more than its width (item 4).
- **The declared inputs of sec. 0.4 stand:** the one-sided vacuum through a D-parity mass splitting, the doublet
  ordering, the inert triplet sector, and theta as a free parameter. The multiple-point boundary supplies none of
  them (T2).
- **Stage b** (the singlet-fermion completion) is untested.
- **The result is not refereed.**
  - [REF-FIX m9] Refereed once after the run, on 12 Nov: the label stands with changes. What is still unchecked:
    "After the referee", item 8.

### Files

- `results/msj_collect_run2.json`, `results/msj_collect_run2_output.txt`: the label, the qualifiers, every curve.
- `results/msj_curve_<name>_run2.json` and `_output.txt` for Z1-Z6, F1-F6, G0, V050, VM3, Vmix, VMPP-light, L1-L3.
- `results/msj_controls_run2.json`, `results/msj_drive_run2.json`, `results/msj_drive_run2_log.txt`,
  `results/msj_drive_run2_events.jsonl`, and each job's console file.
- Run 1's partial logs (`*_run1_*`) are kept; no number of run 1 is a result.
- [REF-FIX] The referee: `notes/test_mj_2026-10-01/BRIEF_REFEREE_RUN2.txt` (the brief), `referee_run2.txt` (the
  report) and `referee_run2/` (its code, job records and logs) in the same folder. The dispositions:
  `DISPOSITIONS_MJ_RUN2.txt`. These corrections: `apply_referee_fixes_mj_run2.py`, its diff, and the file as it
  was before them, `RESULTS_before_referee_fixes_run2.md`.
