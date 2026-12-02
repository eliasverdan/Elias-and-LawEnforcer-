"""msj_common.py -- shared code for Test M-J, "the joint option-1 check": is there an admissible declaration (the heavy
doublet's mass kappa_H on a frozen grid, and the two truncation readings of f_L) under which the multiple-point fit of
Test M-Sigma's central member and Test BAU-L's least-admixed pass coexist -- with the light Higgs carrying the pass's X_L
share sin^2(theta) and the seesaw target set to the pass's own third-family type-I share T_33 -- and how robust is the
answer across
the admissible set?

Protocol: SR/RESULTS_2026-10-01_testMJ_joint_option1.md.  NOT YET FROZEN: EXPECTED_SHA = 'TO_BE_FROZEN', and every real
run refuses to start until the author has frozen the protocol and set EXPECTED_SHA below.

Every script that imports this module calls startup(name, __file__) first.  It guards the output directory (dry or
real), opens the log (a tee of stdout/stderr; an existing log of the same run number is never overwritten), checks the
frozen prefix (K1), the pinned modules and the pinned input records, prints the sha256 of the script and of this
module, and states the run-time rebindings in force.

IMPORTED CODE (unchanged; sha256 pinned in PINS and checked at start-up)
- msig_common.py: Test M-Sigma's shared code (frozen, run 1 complete).  Importing it has no file access, no output and
  no hash check; it imports pbm_common -> mp_common -> jl_common -> pt_engine, pl_common (all pinned) and installs
  M-Sigma's disclosed rebindings R1-R7 and its content registration R4 (below).  Its startup(), save(), out_path(),
  load_out(), checkpoint_*() and require_controls() are NOT called (they refer to M-Sigma's protocol and files).  Used
  unchanged: MEMBERS['central'] (the central member: content LRT+Sigma, plain swap), start_guess, anchor_fit,
  fit_point (the map's validated fit rule with M-Sigma's n range [0.25, 6.0] and item 2), census_scan, census_start,
  entry_of, status_of, annotate, member_summary (M-Sigma's windows, root set, coverage, cap, neighbour and vertex rules
  and labels), curve_rows, windows, mt_minimum, code_failures, coverage_of, merge_census, CENSUS_PARTS, LOGK, LMPLR,
  MPLR, TARGETS, NOTARGETS, BOUND_EXP.
- dt2_quartics.py (T2's 46-field machinery): NAMES, IDX, BLK, K1, Beta.beta (the one-loop beta function of the 22
  quartics, used through the fast vectorised copy beta22 below, checked against it in K3), generators,
  invariant_tensors, invariants_direct, fields (controls only).
- the cached beta tables results/dt4_beta_tables_fcc2e27f7d6a.npz (built by T4 from dt2_quartics fcc2e27f..., pinned):
  T2's gauge boxes, gauge legs, Yukawa legs and scalar-loop table.  K3 checks them against dt2_quartics' own tensors,
  K4 reproduces T2's recorded couplings with them bit for bit.
- Pinned for provenance only (not imported): ld_run.py (the source of R7's verbatim copy inside msig_common),
  dt4_match.py (the source of run22's integrator and of the cache loading, copied below).
- bau_common.py (Test BAU's shared code, pinned): imported by msj_controls.py only (K14 recomputes T_33, T_U3 and the
  ladder's T_33 from Test BAU-L's record with Test BAU's own Card, reconstruction and Takagi factorisation).
- COPIED (marked): dt4_match.run_quartics -> run22 (T2's/T4's integrator: DOP853, rtol 1e-10, atol 1e-13, from zero at
  k_tr, ps_state's clipping), generalised to a given PS segment and f_L mode; dt4_match.machinery's cache loading
  (load only; no build, no write); msig_common's startup/guard/out_path/save/load/checkpoint/resume/require_controls
  with M-J's names and switches; msig_run.py's job loops (here and in msj_run.py).

RUN-TIME REBINDINGS AND ADDITIONS (this process only; disclosed)
 Inherited from msig_common by importing it (M-Sigma's protocol sec. 0.2 rule 4): R1 pt_engine.upper_start ->
 pl_common.pl_upper_start; R2 jl_common.swap_content; R3 pt_engine.integrate -> integrate_sigma and pt_engine.down_run
 -> down_run_sigma (pure pass-throughs for the central member, which has no threshold); R4 the content keys LRT+S,
 LRT+Sr, LR0+S, LR+S, LRT+X in mp_common.CONTENTS; R5, R6 record-only wrappers of pl_common.run_point and
 mp_common.q_at; R7 the damped solve (pl_common.solve_Q -> ld_solve_Q, Test LD's declared repair).
 New in M-J:
 R8  pt_engine.down_run -> down_run_mj (on top of R3).  A pure pass-through (the previous down_run with identical
     arguments) unless an M-J matching context is set (mj_ctx) AND cfg['quartics'] == 'planck' (the Q driver's
     down-runs; the engine's gauge fit for the starting guess uses spectral quartics and is never changed).  In the
     context: the engine's non-v3 branch of pt_engine.down_run line for line (PS segment k_tr -> matching scale with the
     engine's integrator; tree gauge matching; SM run), except the SM boundary values at the matching scale:
       y_t^SM = cos(theta) y_t^PS                         (the light Higgs couples to fermions only through phi_u);
       lambda^SM = lambda_light(theta)                    (the two-doublet matching, sec. 1 of the derivations):
         the 22 quartics of the LRT content run at one loop from zero at k_tr along this PS segment (run22, f_L mode
         declared), then lambda_light = lambda_tree - (lambda_hs^eff)^2/lambda_s with
         lambda_tree   = c^4 c_Phi1 + s^4 (c_tL + c_qL) + c^2 s^2 (c_pi1L + c_pi2L),
         lambda_hs^eff = [c^2 (c_pi1R + c_pi2R) + s^2 (c_rho + c_rhop)]/2 - kappa_H c^2 s^2 g_R(m_R)^2/4,
         lambda_s      = c_tR + c_qR                       (c = cos(theta), s = sin(theta); kappa_H = k M_H^2/m_R^2).
     With MATCH = 'mixed' (the brief's alternative; declared constant, default 'full') the engine's truncated lambda_h,
     lambda_hs and lambda_s of the same PS segment replace c_Phi1, (c_pi1R + c_pi2R)/2 and c_tR + c_qR (the chi pieces
     stay those of the full running), so that theta = 0 is the engine's own matching.
     The PS segment is always integrated with dense output (this does not change the solution).  The v3 branch and
     threshold members are refused (MJConfigError, a BaseException, so that no except-clause can hide it).
 R9  pt_engine.diagnostics -> diagnostics_mj.  Pass-through for trajectories without the M-J matching.  Otherwise the
     engine's diagnostics, then: m_nu3_min_eV multiplied by cos^2(theta) (the physical Dirac mass y_nu^PS(M_N)
     cos(theta) v/sqrt2; the engine's value is kept as m_nu3_engine_eV) and by cfg['mnu_target']/target, so that Q's
     unchanged residual log(m_nu3/cfg['mnu_target']) imposes m_nu3^phys = the declared target of the context (T_33 for
     the map; 0.050 eV for G0 and V050; T_M3 for VM3; the rung's T_33 for the ladder; the interpolated target for G1,
     G2); and the
     full-running diagnostics d['mj'] on the PS region [m_R, k_tr): the minimum of Phi's quartic used by the matching
     (c_Phi1 of the full running; the engine's lambda_h with MATCH = 'mixed'), the minimum of the light-direction tree
     quartic and where it occurs (log10 mu and ln(k_tr/mu)), the X_L directions' own minimum (c_tL + c_qL) and the ratio
     of the two (m6), Q4's phi_d diagonal mass^2 (s^2 kappa_H - 2 c_pi2R/g_R^2) m_R^2 with the kappa_H at which it turns
     positive (m10), the minimum of lambda_s, max |c_k|.
 R10 mp_common.consistency -> consistency_mj.  Pass-through for trajectories without the M-J matching.  Otherwise Test
     M's (a) unchanged; (b) also requires |c_k| < 4 pi on the PS region; (c) is evaluated on Phi's quartic on
     [m_R, k_tr) (the author's decision on I-16, option (A): c_Phi1 of the full running, the engine's lambda_h with
     MATCH = 'mixed'; tolerance -1e-12, the engine's; at theta = 0 identical to the light-direction form); (d) and
     lam_s_removal (the scan's pole guard) use the lambda_s of the matching at the matching scale (the full-running one;
     the engine's with MATCH = 'mixed', where theta = 0 gives the engine's (c) and (d) exactly).  Recorded alongside
     (rule variant RV-c-light): c_light = (c) on the light-direction tree quartic, consistent_light = a, b, c_light, d,
     and the light-direction minimum with its location.  The engine's (b), (c), (d) are kept in cons['engine'].
 R11 RECORD ONLY: msig_common.point_record_x -> point_record_mj, which adds the matching record rec['mj'] to every point
     record of the fit rule and the census (with the light-direction betas at k_tr: issue I-4, recorded), and logs the
     light-direction consistency of every point record, so that run_curve can annotate item 2's root summaries (which
     msig_common.root_summary builds without the consistency dict) for RV-c-light.
 R12 the coverage range: msig_common.CAP_HI 18.25 -> 19.50, so that M-Sigma's coverage rule (the cap of 4 unexplored
     points and the neighbour rule in member_summary) covers the whole census range 15.25-19.50 of this test's
     three-part census (the author's I-9 with I-12).  msigma_cap() restores 18.25 for reproducing M-Sigma's records (K10).
 R13 pl_common.run_point -> run_point_mj (on top of M-Sigma's record-only R5).  A pure pass-through (the same object
     from the previous run_point) unless an M-J context with mpp = 'light' is set and the run has planck quartics: then
     Q's fourth residual betacond = (6 y_t^4 + 2 y_nu^4 - box_h)/box_h = -beta(c_Phi1)/box_h at k_tr is replaced by
     -beta_light(k_tr)/box_h, beta_light = c^4 beta(c_Phi1) + s^4 beta(c_tL + c_qL) + c^2 s^2 beta(c_pi1L + c_pi2L) at
     zero quartics (16 pi^2 units, beta22): the multiple-point condition on the light-direction tree quartic (the variant
     VMPP-light, option (B) of I-16, recorded).  The standard residual is kept as out['betacond_phi'].
 No other rebinding is made.
 NEW CODE PATH (not a rebinding), I-17 (the author's decision: accepted): anchor attempt 0, the continuation.  For a
 curve whose target is not 0.050 eV, run_curve first fits the anchor at kappa_H = 1 and 0.050 eV (the curve's
 sin^2(theta), f_L, matching and multiple-point reading) by _start_fit (round 2's m3): M-Sigma's anchor attempts 1-3
 (anchor_fit, n0 = 1.50) and, if none gives a fit, attempt 4, the theta homotopy from M-Sigma's own anchor solution;
 then it follows the root by secant steps (_secant_step: the rule's secant only) in the target along target_path()
 (geometric steps of at most TC_RATIO = 1.15) and in kappa_H along kappa_path() (at most KC_RATIO = 1.5), each step from
 the previous state with n0 extrapolated linearly, a failed step halved up to TC_HALVINGS = 3 times; at the curve's
 declaration M-Sigma's full rule (fit_point, with item 2) from the last step.  The anchor attempts 1-4 at the curve's
 own declaration run only if the continuation gives no fit.
 ANCHOR_CONTINUATION = False restores M-Sigma's anchor rule unchanged.

DEVELOPMENT SWITCHES (environment; a real run refuses every one of them)
 MSJ_DRY=1           dry run: output to SR/notes/test_mj_2026-10-01/dry/ (never SR/results); allowed while
                     EXPECTED_SHA = 'TO_BE_FROZEN'.
 MSJ_NO_SIGMA=1      (dry only) Sigma removed: the member's content is LRT.  msj_run.py refuses a dry run without it.
 MSJ_GRID=a,b,..     (dry only) a subset of the log10 k grid (curves and census).
 MSJ_THETA0_SIGMA=1  (dry controls only) run the controls that solve with Sigma at theta = 0 (K7b: the engine's own
                     matching at M-Sigma's anchor, a reproduction; K12: the full-running matching at theta = 0 at two
                     points) -- the pre-freeze allowances (b) and (d) of the brief, to be used once.
 MSJ_FORCE_PATH=p    (dry only) p = pass | fail: the schedule takes that path after stage 1 whatever the map's
                     outcomes (to exercise both paths).  It acts on the schedule alone: the curve and census records
                     do not depend on it and may be read under another forced path.
 BLINDNESS GUARD: in a dry run, any Q down-run (planck quartics) whose content carries a (15,2,2) multiplet raises
 BlindnessViolation (a BaseException) if the M-J context has sin^2(theta) > 0, or if MSJ_THETA0_SIGMA is not set.
 M-Sigma's own switches (MSIG_DRY, MSIG_NO_SIGMA, MSIG_GRID) must be unset: they would change msig_common at import.
"""
import os
import sys
import pathlib
import hashlib
import math
import json
import time
import contextlib
import argparse
import platform
import traceback

HERE = pathlib.Path(__file__).resolve().parent
_DEPS = str(HERE / '_deps')
if _DEPS not in sys.path:
    sys.path.insert(0, _DEPS)                    # the engine's own bootstrap (pt_engine.py, line 28)
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
for _k in ('MSIG_DRY', 'MSIG_NO_SIGMA', 'MSIG_GRID'):
    if os.environ.get(_k):
        print('ABORT: %s is set; Test M-J refuses M-Sigma\'s development switches (they change msig_common at import)'
              % _k, flush=True)
        sys.exit(5)
import msig_common as S                          # M-Sigma's machinery (R1-R7, R4), unchanged
import dt2_quartics as QT                        # T2's 46-field machinery, unchanged
P, M, E, C, J = S.P, S.M, S.E, S.C, S.J
import numpy as np
import scipy
from scipy.integrate import solve_ivp

# ----------------------------------------------------------------------------------------------------------------
# 0. paths, pins, switches
# ----------------------------------------------------------------------------------------------------------------
SR = HERE.parent
RESULTS = SR / 'results'
NOTES = SR / "studies/test_mj_2026-10-01"
DRYDIR = NOTES / 'dry'
PROTO = SR / 'RESULTS_2026-10-01_testMJ_joint_option1.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '77c5efda31ad44d8ccc2ba67e56b2f7366536bcdc575444315abbf75473b7d00'                    # set by the author at the freeze (sha256 of the prefix)
PINS = {
    'pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
    'pl_common.py': 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e',
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
    'mp_common.py': '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0',
    'pbm_common.py': '5fd41f32b0da041d764d86a754b832f4b0ab62e1887ad4ecf6c7e5aacaa49ef9',
    'msig_common.py': '284543b46dde90ad0eb36c9e462da50221cac385f8be94c12b16005280ae23e4',
    'dt2_quartics.py': 'fcc2e27f7d6a9fe832da39db59dd86e5e369eac7e1767be6025f0d2be9f1b859',
    'ld_run.py': '1a2813444a137cd4f5130f3cd85a2d5a66979a31dad9a700c0c7936df82026ed',        # provenance of R7
    'dt4_match.py': '3dcbb0068e441c9b13d66e59c9401d7298a4acb0b7b0224f3dd0e14b9c153596',     # provenance of run22
    'bau_common.py': '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da',    # K14 (T_33, T_M3 from the record)
}
TABLES = 'results/dt4_beta_tables_fcc2e27f7d6a.npz'
INPUT_PINS = {   # records read by this test (relative to SR)
    TABLES: '75ba07ce551388e9496062e311e3c6ca1be019990d0372dd51fd7c56a1d5ed72',                    # the beta tables
    'results/baul_run_run1.json': 'eff19d797afe2f31aa589b1386aff42931c832a7a070ccf1f13b97af9088e467',  # s_min (K2)
    'results/msig_curve_central_run1.json': '23077023a1f5e41ceb949535d4fa2f2d5309cd2cd78945e6fcaa9ac422aeb81d',
    'results/msig_census_central_p1_run1.json': '5d788a453b8b3f3ba04a4bbc914ce2a384a11003257f697c98c1ec0e82c7cfbd',
    'results/msig_census_central_p2_run1.json': '9d498297b0167a6960a2165e560fb5fb82e56c9149030c6dd3f104e95b73186b',
    'results/msig_collect_run1.json': 'f16ce695e21739fcfa7cbb3f29308a6b5d27662671a99153059326fc783e3fa6',
    'results/dt2_run.json': '2a11483ed993c2f4f89fd1cf964822c2aa1ff9fea52621b3c9caf9c06d14f85f',       # K4
    'results/dt4_job_T4A_central.json': '162106a5b83f328318cf89463a63ee7f2e3916b4c5b97e23bdac6e1b956abf14',  # K8
    'results/mp_run.json': '057586de1be43d50175088250b166cc6a07283cc9ac82d6dc015781d90d8991d',        # K4, K7
    'results/pbm_curve_LRT.json': '835588f39b1798a922c7418e7bc9192a5382f1c642f1f1a8a49c9a92c4b34990',  # homotopy starts
    'results/pl_Q_run.json': '5f1a9738e531ed16a2eec46741c393e1cfffdc5736a0e9c981b0aedae1246154',      # content_guess
}
DRY = os.environ.get('MSJ_DRY') == '1'
NO_SIGMA = os.environ.get('MSJ_NO_SIGMA') == '1'
GRID_ENV = os.environ.get('MSJ_GRID')
THETA0_SIGMA = os.environ.get('MSJ_THETA0_SIGMA') == '1'
FORCE_PATH = os.environ.get('MSJ_FORCE_PATH')     # 'pass' | 'fail' (dry only): forces the schedule's path
OUT = DRYDIR if DRY else RESULTS

# ----------------------------------------------------------------------------------------------------------------
# 1. declared numbers (protocol secs. 0.3, 0.4, 1, 3)
# ----------------------------------------------------------------------------------------------------------------
MH_T, MT_EXP = S.MH_T, S.MT_EXP                 # 125.20, 172.57
BOUND_EXP = S.BOUND_EXP                          # 0.58 GeV (2 sigma experimental)
DPRIME_KILL = 0.381                              # M-Sigma's Delta'_kill (fixed; no C4 in this test)
MPLR, LMPLR = S.MPLR, S.LMPLR
LOG_MPL_Q6 = 19.09                               # Q6: a target lying only above 10^19.09 GeV (M_Pl) is trans-Planckian
LOGK = list(S.LOGK)
S_MIN = 0.13169759452656368                      # the least sin^2(theta) of option 1's strict passes (a sampled minimum;
                                                 # K2 recomputes it)
MNU_ENGINE = 0.050                               # Test M's one-family target (eV; pl_common.MNU_TARGET): the variant V050
# T_33 (the primary target; the author's correction of 6 October 2026): the least-admixed pass's third-family type-I
# seesaw share, T_33 = 0.050 eV x |(m_I)_33|/m3, with m_I = m_D (wG)^-1 m_D^T (Test BAU's P-type seesaw, T0's m_D at
# n = 1) taken in the basis where T0's m_D is diagonal (m_D = V^dag diag(D) V, so (V m_I V^T)_33 = D_3^2
# [V (wG)^-1 V^T]_33: the engine's one-family seesaw m_D3^2/M_N), and m3 the largest light mass of m_nu = m_I + m_II at
# m_R (m_II = vt G^*).  K14 recomputes it from results/baul_run_run1.json with bau_common.
T_33 = 0.03230876735219541
# T_M3 (the recorded variant VM3 at B*; round 2's M1): the heaviest-RH-neutrino reading, the engine's M_N equal to the
# pass's heaviest Majorana mass M_3: T_M3 = 0.050 eV x (D_3^2/M_3)/m3 (K14).
T_M3 = 0.02576021926957981
# T_U3 (record only; the dropped variant Vu3, run 14's proxy): the u3 projection 0.050 eV x |a_I|/m3, a_I =
# u3^dag m_I u3^* with u3 the Takagi vector of m3 (Test BAU's convention m = U Sigma U^T; K14 records it).
T_U3 = 0.017714112462151623
# the pass ladder (PASS path, at B*): each rung a strict pass of option 1 with its own T_33 by the same definition (K14)
LADDER = (('L1', 0.18024278677249372, 0.0402665194433571, "H2's least-admixed strict pass"),
          ('L2', 0.2523083597934998, 0.07739194590752838, "H1's second strict pass"),
          ('L3', 0.5135206948707665, 0.08539817408553094, "H1's largest strict pass"))
LADDER_TM3 = dict(L1=0.0258657690466627, L2=0.02590983422264383, L3=0.03639386973072864)   # record only (K14)
S2_TOP = LADDER[-1][1]                           # the largest H1 strict pass (K2)
# the map (stage 1): kappa_H = k M_H^2/m_R^2 (k = 1, the trilinear mu_Phi) on a frozen grid, times the two f_L readings
KAPPA_GRID = (0.1280, 1.0 / 3.0, 1.0, 3.0, 7.9, 15.8)   # 1/(9c^2) (m_chi = m_R/3), 1/3, 1, 3, Test LR's kappa_L = 1,
                                                        # BAU-L's m_chi ~ w_d (kappa_L ~ 2); kappa_H = 2 k kappa_L/(c^2 g_R^2)
G_R_NOMINAL = 0.541                              # g_R(m_R) used to state the kappa_L conversion (K9 checks the grid)
FL_READINGS = ('zero', 'f')                      # f_L = 0 (the R-side stand-in, the L side in R1: parity-breaking) and
                                                 # f_L = f (the stand-in with its P image)
MAP_CELLS = tuple((('Z' if fl == 'zero' else 'F') + str(i + 1), fl, kH) for fl in FL_READINGS
                  for i, kH in enumerate(KAPPA_GRID))                          # list order: Z1..Z6, F1..F6
MAP_KEYS = tuple(k for k, _, _ in MAP_CELLS)
MAP = {k: dict(fl=fl, kappa_H=kH, order=i) for i, (k, fl, kH) in enumerate(MAP_CELLS)}
KAPPA_DEFAULT = 1.0                              # the census declaration of a reading without any consistent root
MATCH = 'full'                                   # the matching: 'full' (the 22-coupling running for every piece; the
                                                 # author's I-3) or 'mixed' (the engine's truncated lambda_h, lambda_hs,
                                                 # lambda_s for the Phi-X_R pieces plus the full-running chi pieces;
                                                 # recorded at B*, Vmix)
MPP = 'phi'                                      # the multiple-point condition on Phi's quartic (Test M; I-4); 'light'
                                                 # = on the light-direction tree quartic (R13; recorded at B*, VMPP-light)
# I-17 (the author's decision: accepted): anchor attempt 0 for a curve whose target is not 0.050 eV, the continuation:
# the anchor fitted at kappa_H = 1 and 0.050 eV (the curve's sin^2(theta), f_L, matching and multiple-point reading) by
# _start_fit -- M-Sigma's anchor attempts 1-3 (anchor_fit, n0 = 1.50), then attempt 4, the theta homotopy (round 2's
# m3) --, then followed by secant steps in the target to the curve's target (geometric steps of at most TC_RATIO) and in
# kappa_H to the curve's kappa_H (steps of at most KC_RATIO), each step seeded by the previous one (its state; n0
# extrapolated linearly), a failed step halved up to TC_HALVINGS times; at the curve's declaration M-Sigma's full rule
# (with item 2) from the last step.  The attempts 1-4 at the curve's own declaration follow only if the continuation
# gives no fit.
ANCHOR_CONTINUATION = True
TC_RATIO = 1.15
KC_RATIO = 1.5
TC_HALVINGS = 3
# stage 2 (after stage 1): G0 and four variants at B*; then the ladder (PASS path) or G1, G2 (FAIL path)
G_S2 = dict(G0=0.0, G1=0.05, G2=0.10)
STAGE2_COMMON = ('G0', 'V050', 'VM3', 'Vmix', 'VMPP-light')
READING_VARIANTS = ('V050', 'VM3', 'Vmix', 'VMPP-light')   # round 2's M3: a JOINT-FAIL is reading-conditional if any
                                                           # of these has a curve target at B*
STAGE2_PASS = STAGE2_COMMON + tuple(k for k, _, _, _ in LADDER)
STAGE2_FAIL = STAGE2_COMMON + ('G1', 'G2')
BSTAR_KEYS = ('V050', 'VM3', 'Vmix', 'VMPP-light', 'L1', 'L2', 'L3', 'G1', 'G2')   # the curves declared at B*
# the census (stage 1b; FAIL and INCONCLUSIVE paths) of every map cell in three parts (round 2; referee r3's m2), and
# its coverage range
CENSUS_PARTS_MJ = dict(p1=(15.25, 15.5, 15.75, 16.0, 16.25, 16.5, 16.75),
                       p2=(17.0, 17.25, 17.5, 17.75, 18.0, 18.25, 'anchor'),
                       p3=(18.5, 18.75, 19.0, 19.25, 19.5))
CENSUS_GRID = tuple(round(15.25 + 0.25 * i, 2) for i in range(18))          # 15.25 ... 19.50
COVERAGE_HI = 19.50                              # R12: M-Sigma's cap and neighbour rule over the census range 15.25-19.50
LABELS = ('JOINT-PASS (robust)', 'JOINT-PASS (conditional)', 'JOINT-FAIL', 'JOINT-FAIL (MARGINAL)', 'INCONCLUSIVE')
FOURPI = 4.0 * math.pi
IDX = QT.IDX
NAMES = QT.NAMES


def target_interp(s2):
    """FAIL path, G1 and G2: the declared target 0.050 + (T_33 - 0.050) s/s_min (eV)."""
    return MNU_ENGINE + (T_33 - MNU_ENGINE) * float(s2) / S_MIN


def ladder_rung(key):
    return [r for r in LADDER if r[0] == key][0]


def curve_spec(key, bstar=None):
    """The declaration of a curve key: s2, the f_L reading, kappa_H, the matching, the multiple-point reading, the
    seesaw target (eV) and the role.  Map cells Z1-Z6, F1-F6 (stage 1, s_min, target T_33); G0 (stage 2: theta = 0,
    f_L = 0, target 0.050 eV); and the curves at B* (a map cell key): V050, VM3, Vmix, VMPP-light, L1-L3 (PASS path), G1,
    G2 (FAIL path)."""
    if key in MAP:
        c = MAP[key]
        return dict(key=key, s2=S_MIN, fl=c['fl'], kappa_H=c['kappa_H'], match=MATCH, mpp=MPP, target=T_33, bstar=None,
                    role='stage 1: map cell %s (kappa_H %.4g, f_L %s)' % (key, c['kappa_H'], c['fl']))
    if key == 'G0':
        return dict(key=key, s2=0.0, fl='zero', kappa_H=1.0, match=MATCH, mpp=MPP, target=MNU_ENGINE, bstar=None,
                    role='stage 2: theta = 0 baseline (f_L = 0, target 0.050 eV)')
    if key not in BSTAR_KEYS:
        raise SystemExit('unknown curve key %s' % key)
    if bstar not in MAP:
        raise SystemExit('curve %s is declared at B*: B* (a map cell) is needed' % key)
    c = MAP[bstar]
    spec = dict(key=key, s2=S_MIN, fl=c['fl'], kappa_H=c['kappa_H'], match=MATCH, mpp=MPP, target=T_33, bstar=bstar)
    if key == 'V050':
        spec.update(target=MNU_ENGINE, role='stage 2 at B* = %s: target 0.050 eV' % bstar)
    elif key == 'VM3':
        spec.update(target=T_M3, role='stage 2 at B* = %s: target T_M3 (the heaviest-RH-neutrino reading)' % bstar)
    elif key == 'Vmix':
        spec.update(match='mixed', role='stage 2 at B* = %s: the mixed matching' % bstar)
    elif key == 'VMPP-light':
        spec.update(mpp='light', role='stage 2 at B* = %s: the multiple-point condition on the light direction' % bstar)
    elif key in ('L1', 'L2', 'L3'):
        _, s2, ti, desc = ladder_rung(key)
        spec.update(s2=s2, target=ti, role='stage 2 at B* = %s: ladder rung %s (%s)' % (bstar, key, desc))
    else:
        s2 = G_S2[key]
        spec.update(s2=s2, target=target_interp(s2), role='stage 2 at B* = %s: FAIL path, sin^2 = %.2f, interpolated '
                                                          'target' % (bstar, s2))
    return spec


def all_curve_keys():
    return list(MAP_KEYS) + ['G0'] + list(BSTAR_KEYS)


def member():
    """M-Sigma's central member (content LRT+Sigma, plain swap, no threshold); with MSJ_NO_SIGMA (dry only) the
    content is LRT."""
    m = dict(S.MEMBERS['central'])
    if NO_SIGMA:
        m['content'] = 'LRT'
        m['sigma'] = None
        m['desc'] += ' [DRY RUN: Sigma removed]'
    return m


def say(*a):
    print(*a, flush=True)


def hdr(title):
    say('\n' + '=' * 118 + '\n' + title + '\n' + '=' * 118)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


class BlindnessViolation(BaseException):
    """A dry run touched a Q down-run with a (15,2,2) multiplet (at sin^2(theta) > 0, or without MSJ_THETA0_SIGMA)."""


class MJConfigError(BaseException):
    """A configuration this test does not support (v3, threshold members): never swallowed."""


# ----------------------------------------------------------------------------------------------------------------
# 2. the beta tables and the 22-coupling running
# ----------------------------------------------------------------------------------------------------------------
class _Tables:
    pass


_T = {}


def tables():
    """The cached one-loop tables of T2's machinery (dt4_match.machinery's cache, loaded only; pinned by sha256).
    Returns an object with box, S, Y, Q (dt2_quartics.Beta's attributes) and the vectorised arrays of beta22."""
    if _T:
        return _T['bt']
    p = SR / TABLES
    z = np.load(p)
    bt = _Tables()
    bt.box = {k[4:]: np.array(z[k]) for k in z.files if k.startswith('box_')}       # (verbatim key logic of
    bt.S = {k[2:]: np.array(z[k]) for k in z.files if k.startswith('S_')}          #  dt4_match.machinery)
    bt.Y = {k[2:]: np.array(z[k]) for k in z.files if k.startswith('Y_')}
    bt.Q = np.array(z['Q'])
    bt.Q2 = bt.Q.reshape(22, 484)
    bt.B6 = np.array([bt.box[k] for k in ('44', 'LL', 'RR', '4L', '4R', 'LR')]).T
    _T['bt'] = bt
    return bt


def beta22(c, g4, gL, gR, yt, yn, f, fL):
    """16 pi^2 dc_k/dt of the 22 quartics: dt2_quartics.Beta.beta (T2's declared rule), vectorised.  K3 checks it
    against Beta.beta on the same tables to 1e-13 relative."""
    bt = tables()
    G4, GL, GR = g4 * g4, gL * gL, gR * gR
    T, Nn, F, FL = yt * yt, yn * yn, f * f, fL * fL
    b = bt.B6 @ np.array([G4 * G4, GL * GL, GR * GR, G4 * GL, G4 * GR, GL * GR])
    b = b + bt.Q2 @ np.outer(c, c).ravel()
    b = b - 3.0 * ((G4 * bt.S['4'] + GL * bt.S['L'] + GR * bt.S['R']) @ c)
    b = b + ((3 * T + Nn) * bt.Y['Phi'] + F * bt.Y['XR'] + FL * bt.Y['XL']) @ c
    kap = -(6 * T * T + 2 * Nn * Nn)
    b[IDX['Phi1']] += kap
    b[IDX['Phi2']] += -2.0 * kap
    b[IDX['qR']] += -4.0 * F * F
    b[IDX['qL']] += -4.0 * FL * FL
    b[IDX['pi2R']] += -8.0 * F * Nn
    b[IDX['pi2L']] += -8.0 * FL * Nn
    return b


def run22(seg, t_hi, t_lo, fl_mode):
    """COPIED from dt4_match.run_quartics (T2's dt2_run.run_quartics): the 22 quartics from zero at t_hi down to t_lo
    along the PS segment seg (its dense solution, clipped to the segment as pt_engine.ps_state clips), DOP853 with
    rtol 1e-10 and atol 1e-13.  Generalised: the segment is passed directly, f_L = f ('f') or 0 ('zero')."""
    lo, hi = float(seg.t[-1]), float(seg.t[0])
    if lo > hi:
        lo, hi = hi, lo
    if fl_mode not in ('f', 'zero'):
        raise MJConfigError('f_L mode must be f or zero')
    use_f = (fl_mode == 'f')

    def rhs(t, c):
        y = seg.sol(min(max(t, lo), hi))
        f = y[5]
        return QT.K1 * beta22(c, y[0], y[1], y[2], y[3], y[4], f, f if use_f else 0.0)
    sol = solve_ivp(rhs, (t_hi, t_lo), np.zeros(22), method='DOP853', rtol=1e-10, atol=1e-13, dense_output=True)
    if sol.status < 0:
        raise RuntimeError('22-coupling running failed: ' + str(sol.message))
    return sol


def light_quartic(c, s2, gR_mR, kappa_H, trunc=None):
    """The two-doublet matching (derivations sec. 3): the quartic along h = cos(theta) phi_u + sin(theta) chi, minus the
    tree exchange of the heavy radial mode sigma of X_R (the generalised Schur complement).  c: the 22 couplings at the
    matching scale (dt2_quartics order); s2 = sin^2(theta); gR_mR = g_R(m_R); kappa_H = k M_H^2/m_R^2.
    trunc = (lambda_h, lambda_hs, lambda_s) of the engine's truncated running (the 'mixed' matching): they replace
    c_Phi1, (c_pi1R + c_pi2R)/2 and c_tR + c_qR, so that at theta = 0 the result is the engine's own Schur complement."""
    s2 = float(s2)
    c2 = 1.0 - s2
    if trunc is None:
        l_h, l_hs0, l_s = c[IDX['Phi1']], 0.5 * (c[IDX['pi1R']] + c[IDX['pi2R']]), c[IDX['tR']] + c[IDX['qR']]
    else:
        l_h, l_hs0, l_s = trunc
    lam_tree = c2 * c2 * l_h + s2 * s2 * (c[IDX['tL']] + c[IDX['qL']]) + c2 * s2 * (c[IDX['pi1L']] + c[IDX['pi2L']])
    mu_term = kappa_H * c2 * s2 * gR_mR * gR_mR / 4.0
    lam_hs = c2 * l_hs0 + 0.5 * s2 * (c[IDX['rho']] + c[IDX['rhop']]) - mu_term
    lam_s = l_s
    return dict(s2=s2, c2=c2, cos_theta=math.sqrt(c2), lam_tree=float(lam_tree), lam_hs_eff=float(lam_hs),
                mu_term=float(mu_term), lam_s=float(lam_s), lam_light=float(lam_tree - lam_hs * lam_hs / lam_s),
                match='full' if trunc is None else 'mixed')


def light_tree_on(C22, s2, lam_h_trunc=None):
    """The light-direction tree quartic for an array of 22-coupling columns C22 (22 x N); with lam_h_trunc (the engine's
    truncated lambda_h on the same points: the 'mixed' matching) in place of c_Phi1."""
    c2 = 1.0 - s2
    lh = C22[IDX['Phi1']] if lam_h_trunc is None else lam_h_trunc
    return (c2 * c2 * lh + s2 * s2 * (C22[IDX['tL']] + C22[IDX['qL']])
            + c2 * s2 * (C22[IDX['pi1L']] + C22[IDX['pi2L']]))


# ----------------------------------------------------------------------------------------------------------------
# 3. the M-J matching context and the rebindings R8-R13
# ----------------------------------------------------------------------------------------------------------------
_MJ = dict(mode=None, s2=None, fl=None, kappa_H=None, match=None, mpp=None, target=None)
STATS_MJ = dict(calls=0, passthrough=0, full2d=0, sigma_q_runs=0, mpp_light_runs=0)


@contextlib.contextmanager
def mj_ctx(s2, fl=None, kappa_H=None, match=None, mpp=None, target=None):
    """Set (and afterwards restore) the two-doublet matching, the multiple-point reading and the seesaw target (eV;
    default 0.050, Test M's) for every Q down-run in the block."""
    m = MATCH if match is None else match
    if m not in ('full', 'mixed'):
        raise MJConfigError('the matching mode must be full or mixed')
    mp = MPP if mpp is None else mpp
    if mp not in ('phi', 'light'):
        raise MJConfigError('the multiple-point reading must be phi or light')
    saved = dict(_MJ)
    if fl not in ('zero', 'f') or kappa_H is None:
        raise MJConfigError('the M-J context needs an f_L reading (zero or f) and kappa_H')
    tg = MNU_ENGINE if target is None else float(target)
    if not (tg > 0.0):
        raise MJConfigError('the seesaw target must be positive')
    _MJ.update(mode='full2d', s2=float(s2), fl=fl, kappa_H=float(kappa_H), match=m, mpp=mp, target=tg)
    try:
        yield dict(_MJ)
    finally:
        _MJ.clear()
        _MJ.update(saved)


def sigma_in_content():
    return any(S.is_sigma(s) for s in E.CONTENTS['composite']['scalars'])


def blind_check(planck, dry, sigma, mode, s2, theta0_switch):
    """The dry-run blindness rule (pure logic; K11): returns a reason string if the down-run must be refused."""
    if not (planck and dry and sigma):
        return None
    if mode is not None and s2 is not None and s2 > 0.0:
        return 'a Q down-run with Sigma at sin^2(theta) = %g > 0' % s2
    if not theta0_switch:
        return 'a Q down-run with Sigma without MSJ_THETA0_SIGMA'
    return None


_PREV_DOWN_RUN = E.down_run                      # msig_common.down_run_sigma (R3)
_ORIG_DIAG = E.diagnostics
_ORIG_CONS = M.consistency
_ORIG_PRX = S.point_record_x


def down_run_mj(x, n, cfg, t_end=None, dense=False):
    """R8 (see the module docstring)."""
    STATS_MJ['calls'] += 1
    planck = (cfg.get('quartics') == 'planck')
    sig = sigma_in_content() if planck else False
    why = blind_check(planck, DRY, sig, _MJ['mode'], _MJ['s2'], THETA0_SIGMA)
    if why is not None:
        raise BlindnessViolation('BLINDNESS GUARD (dry run): ' + why)
    if planck and sig:
        STATS_MJ['sigma_q_runs'] += 1
    if _MJ['mode'] is None or not planck:
        STATS_MJ['passthrough'] += 1
        return _PREV_DOWN_RUN(x, n, cfg, t_end, dense)
    if cfg.get('v3'):
        raise MJConfigError('M-J: the v3 branch (W4) is not part of this test')
    if S._THR['mode'] is not None:
        raise MJConfigError('M-J: threshold members are not part of this test (the central member only)')
    STATS_MJ['full2d'] += 1
    # --- the engine's non-v3 branch (pt_engine.down_run lines 499-515, 576-584), line for line ---
    tR, u, aU = x
    mR = math.exp(tR)
    tm = tR + math.log(cfg['match_c'])
    if t_end is None:
        t_end = math.log(cfg['Mt_in'])
    t0, y0, up = E.upper_start(x, n, cfg)
    tr = E.Trajectory()
    tr.x, tr.n, tr.mR, tr.tm, tr.up, tr.t_start, tr.tL = np.array(x), n, mR, tm, up, t0, tR + u
    tr.segments = []
    tr.v3 = None
    seg = E._ps_segment(y0, t0, tm, cfg, True, True, True)          # dense always (the solution is unchanged)
    tr.segments.append((seg, True, True))
    yps = list(seg.y[:, -1])
    has_s = True
    tr.yps_m = yps
    g1, g2, g3 = E.match_ps_to_sm(yps, cfg['v7'], cfg['content'])
    # --- M-J: the two-doublet matching (replaces lam0 = yps[6] - yps[7]**2/yps[8] and y_t = yps[3]) ---
    sol22 = run22(seg, t0, tm, _MJ['fl'])
    c22 = np.array(sol22.y[:, -1])
    gR_mR = float(seg.sol(min(max(tR, float(seg.t[-1])), float(seg.t[0])))[2]) if tR >= tm - 1e-12 else float(yps[2])
    trunc = (yps[6], yps[7], yps[8]) if _MJ['match'] == 'mixed' else None
    lq = light_quartic(c22, _MJ['s2'], gR_mR, _MJ['kappa_H'], trunc)
    lam0 = lq['lam_light']
    yt_sm = lq['cos_theta'] * yps[3]
    tr.lam_match = lam0
    tr.lam_h_match, tr.has_s_match = yps[6], has_s
    tr.mj = dict(lq, fl=_MJ['fl'], kappa_H=_MJ['kappa_H'], mpp=_MJ['mpp'], target=_MJ['target'], gR_mR=gR_mR,
                 yt_PS_m=float(yps[3]),
                 yt_SM_m=float(yt_sm),
                 c22_m=c22, sol22=sol22, lam_engine_trunc=float(yps[6] - yps[7] ** 2 / yps[8]),
                 engine_trunc=dict(lam_h=float(yps[6]), lam_hs=float(yps[7]), lam_s=float(yps[8])))
    ysm0 = [g1, g2, g3, yt_sm, lam0]
    sm = E.integrate(E.sm_rhs, tm, t_end, ysm0, args=(cfg['sm_loops'], cfg['qcd4']), dense=dense)
    tr.sm = sm
    tr.y_end = sm.y[:, -1]
    return tr


def diagnostics_mj(tr, cfg):
    """R9 (see the module docstring)."""
    d = _ORIG_DIAG(tr, cfg)
    mj = getattr(tr, 'mj', None)
    if mj is None:
        return d
    nu = d['neutrino']
    nu['m_nu3_engine_eV'] = float(nu['m_nu3_min_eV'])
    phys = float(nu['m_nu3_engine_eV'] * mj['c2'])                     # the physical Dirac mass y_nu cos(theta) v/sqrt2
    q_target = float(cfg.get('mnu_target', MNU_ENGINE))                # Q's own residual compares with this number
    nu['m_nu3_min_eV'] = phys * q_target / float(mj['target'])         # so that Q solves phys = the declared target
    nu['note'] = (str(nu.get('note', '')) + ' ; M-J: x cos^2(theta) (the physical Dirac mass) x %.6g/%.6g (Q solves '
                  'm_nu3^phys = the declared target)' % (q_target, mj['target']))
    seg = tr.segments[0][0]
    tt = np.linspace(seg.t[0], seg.t[-1], 600)
    tt = tt[tt < tr.t_start - 1e-9]               # mu < k_tr, as the engine's diagnostics for planck quartics
    C22 = np.asarray(mj['sol22'].sol(tt))
    lam_h_tr = np.asarray(seg.sol(tt))[6] if mj.get('match') == 'mixed' else None
    lt = light_tree_on(C22, mj['s2'], lam_h_tr)
    phi = lam_h_tr if lam_h_tr is not None else C22[IDX['Phi1']]          # Phi's quartic used by the matching
    xl = C22[IDX['tL']] + C22[IDX['qL']]                                    # the X_L directions' own quartic (s = 1)
    il, ip, ix = int(np.argmin(lt)), int(np.argmin(phi)), int(np.argmin(xl))
    s2 = float(mj['s2'])
    gR = float(mj['gR_mR'])
    pi2R = float(mj['c22_m'][IDX['pi2R']])
    phid = s2 * float(mj['kappa_H']) - 2.0 * pi2R / (gR * gR)            # Q4: (s^2 M_H^2 - c_pi2R w^2/2)/m_R^2, k = 1
    d['mj'] = dict(PS_min_lam_light_tree=float(lt[il]), PS_min_lam_light_tree_log10mu=float(tt[il] / math.log(10.0)),
                   PS_min_lam_light_tree_ln_ktr_over_mu=float(tr.t_start - tt[il]),
                   PS_min_lam_phi=float(phi[ip]), PS_min_lam_phi_log10mu=float(tt[ip] / math.log(10.0)),
                   PS_min_XL=float(xl[ix]), PS_min_XL_log10mu=float(tt[ix] / math.log(10.0)),
                   light_dip_over_XL_min=(float(lt[il] / xl[ix]) if xl[ix] < 0.0 else None),
                   phid_m2_over_mR2=float(phid),
                   kappa_H_phid_positive=(float(2.0 * pi2R / (s2 * gR * gR)) if s2 > 0.0 else None),
                   PS_max_abs_c22=float(np.max(np.abs(C22))),
                   PS_min_lam_s_full=float(np.min(C22[IDX['tR']] + C22[IDX['qR']])),
                   m_nu3_phys_eV=phys, m_nu3_engine_eV=float(nu['m_nu3_engine_eV']), target_eV=float(mj['target']),
                   match=mj.get('match'), mpp=mj.get('mpp'))
    return d


def consistency_mj(s, kw):
    """R10 (see the module docstring)."""
    cons = _ORIG_CONS(s, kw)
    pt = s['point']
    tr = pt['tr']
    mj = getattr(tr, 'mj', None)
    if mj is None:
        return cons
    dmj = pt['diag'].get('mj') or {}
    eng = {k: cons.get(k) for k in ('b', 'c', 'd', 'consistent', 'lam_s_removal', 'lam_s_where', 'PS_min_lam_h')}
    bb = bool(cons['b'] and dmj.get('PS_max_abs_c22', float('inf')) < FOURPI)
    cc = bool(dmj.get('PS_min_lam_phi', -1.0) >= -1e-12)                    # (c) on Phi's quartic (I-16, option (A))
    c_light = bool(dmj.get('PS_min_lam_light_tree', -1.0) >= -1e-12)        # recorded: RV-c-light
    lam_s = float(mj['lam_s'])
    dd = bool(np.isfinite(lam_s) and lam_s > 0.0)
    cons.update(engine=eng, b=bb, c=cc, d=dd, lam_s_removal=lam_s,
                lam_s_where=('matching scale (full running, c_tR + c_qR)' if mj.get('match') != 'mixed' else
                             'matching scale (the engine\'s truncated lambda_s; mixed matching)'),
                PS_min_lam_h=float(dmj.get('PS_min_lam_phi', float('nan'))),
                c_where=('Phi\'s quartic c_Phi1 of the full running on [m_R, k_tr)' if mj.get('match') != 'mixed' else
                         'the engine\'s truncated lambda_h on [m_R, k_tr) (mixed matching)'),
                c_light=c_light, consistent_light=bool(cons['a'] and bb and c_light and dd),
                PS_min_lam_light_tree=float(dmj.get('PS_min_lam_light_tree', float('nan'))),
                PS_min_lam_light_tree_log10mu=dmj.get('PS_min_lam_light_tree_log10mu'),
                PS_min_lam_light_tree_ln_ktr_over_mu=dmj.get('PS_min_lam_light_tree_ln_ktr_over_mu'),
                consistent=bool(cons['a'] and bb and cc and dd), mj_definitions=True)
    return cons


def light_betas_at(y_ktr, s2, fl):
    """At k_tr couplings y_ktr (all quartics zero): (16 pi^2 beta of c_Phi1, 16 pi^2 beta of the light-direction tree
    quartic, box_h).  beta(c_Phi1) at zero quartics is box_h - 6 y_t^4 - 2 y_nu^4 exactly (K6), so Q's residual is
    betacond = -beta(c_Phi1)/box_h."""
    yk = [float(v) for v in y_ktr]
    b0 = beta22(np.zeros(22), yk[0], yk[1], yk[2], yk[3], yk[4], yk[5], yk[5] if fl == 'f' else 0.0)
    c2 = 1.0 - s2
    rest = s2 * s2 * (b0[IDX['tL']] + b0[IDX['qL']]) + c2 * s2 * (b0[IDX['pi1L']] + b0[IDX['pi2L']])
    return float(b0[IDX['Phi1']]), float(c2 * c2 * b0[IDX['Phi1']] + rest), float(C.box_h(yk[1], yk[2])), float(rest)


def light_betas_ktr(y_ktr, s2, fl):
    """I-4 (recorded): at the point's k_tr couplings (all quartics zero), 16 pi^2 beta of Phi's quartic (zero under Q's
    standard condition) and of the light-direction tree quartic (zero under VMPP-light), and the y_t(k_tr) the
    light-direction reading of the multiple-point condition would need relative to the point's, at fixed n_k (None if
    that reading has no solution)."""
    bphi, blight, boxh, rest = light_betas_at(y_ktr, s2, fl)
    c2 = 1.0 - s2
    need = boxh + rest / (c2 * c2)                     # 6 y_t^4 + 2 y_nu^4 that the light reading needs
    have = boxh - bphi                                 # 6 y_t^4 + 2 y_nu^4 at the point (= box_h under Q's condition)
    return dict(beta_Phi1_ktr=bphi, beta_light_ktr=blight,
                yt_ratio_light_reading=(float((need / have) ** 0.25) if need > 0 and have > 0 else None))


def mj_record(pt):
    """The matching record of a solved point (records only)."""
    tr = pt['tr']
    mj = tr.mj
    d = pt['diag']
    dmj = d.get('mj') or {}
    try:
        lb = light_betas_ktr(pt['y_ktr'], mj['s2'], mj['fl'])
    except Exception as ex:
        lb = dict(error='%s: %s' % (type(ex).__name__, ex))
    return dict(s2=mj['s2'], cos_theta=mj['cos_theta'], fl=mj['fl'], kappa_H=mj['kappa_H'], match=mj.get('match'),
                mpp=mj.get('mpp'), target_eV=mj.get('target'), gR_mR=mj['gR_mR'],
                yt_PS_m=mj['yt_PS_m'], yt_SM_m=mj['yt_SM_m'], lam_light=mj['lam_light'], lam_tree=mj['lam_tree'],
                lam_hs_eff=mj['lam_hs_eff'], mu_term=mj['mu_term'], lam_s=mj['lam_s'],
                lam_engine_trunc=mj['lam_engine_trunc'], engine_trunc=mj['engine_trunc'],
                c22_m={n: float(mj['c22_m'][IDX[n]]) for n in NAMES},
                m_nu3_phys_eV=dmj.get('m_nu3_phys_eV'), m_nu3_engine_eV=dmj.get('m_nu3_engine_eV'),
                PS_min_lam_phi=dmj.get('PS_min_lam_phi'), PS_min_lam_phi_log10mu=dmj.get('PS_min_lam_phi_log10mu'),
                PS_min_lam_light_tree=dmj.get('PS_min_lam_light_tree'),
                PS_min_lam_light_tree_log10mu=dmj.get('PS_min_lam_light_tree_log10mu'),
                PS_min_lam_light_tree_ln_ktr_over_mu=dmj.get('PS_min_lam_light_tree_ln_ktr_over_mu'),
                PS_min_XL=dmj.get('PS_min_XL'), PS_min_XL_log10mu=dmj.get('PS_min_XL_log10mu'),
                light_dip_over_XL_min=dmj.get('light_dip_over_XL_min'), phid_m2_over_mR2=dmj.get('phid_m2_over_mR2'),
                kappa_H_phid_positive=dmj.get('kappa_H_phid_positive'),
                PS_max_abs_c22=dmj.get('PS_max_abs_c22'), PS_min_lam_s_full=dmj.get('PS_min_lam_s_full'),
                betacond_phi=pt.get('betacond_phi'), light_betas_ktr=lb)


PR_LOG = []                                      # R11: the light-direction consistency of the recent point records
PR_LOG_CAP = 2000


def point_record_mj(s, kw):
    """R11 (record only): msig_common.point_record_x plus the matching record; the point's light-direction consistency
    is logged (n, M_t) for annotate_light."""
    pr = _ORIG_PRX(s, kw)
    tr = s['point']['tr']
    if getattr(tr, 'mj', None) is not None:
        try:
            pr['mj'] = mj_record(s['point'])
        except Exception as ex:
            pr['mj'] = dict(error='%s: %s' % (type(ex).__name__, ex))
        cons = pr.get('consistency') or {}
        if len(PR_LOG) >= PR_LOG_CAP:
            del PR_LOG[:PR_LOG_CAP // 2]
        n_fit = (s['point'].get('cfg') or {}).get('n_target')        # the Q solve's n (run_point passes n = 0 to down_run)
        PR_LOG.append(dict(n=float(n_fit) if n_fit is not None else float('nan'), Mt=float(pr['Mt']),
                           consistent=bool(pr['consistent']),
                           c_light=cons.get('c_light'), consistent_light=cons.get('consistent_light'),
                           PS_min_lam_light_tree=cons.get('PS_min_lam_light_tree'),
                           PS_min_lam_light_tree_log10mu=cons.get('PS_min_lam_light_tree_log10mu'),
                           PS_min_lam_h=cons.get('PS_min_lam_h'), f_ktr=cons.get('f_ktr'),
                           phid_m2_over_mR2=(pr.get('mj') or {}).get('phid_m2_over_mR2'),
                           kappa_H_phid_positive=(pr.get('mj') or {}).get('kappa_H_phid_positive')))
    return pr


def annotate_roots(roots):
    """Root summaries without a matching record (item 2's and the census's) get, from R11's log (matched by n and M_t),
    the light-direction consistency, the minimum of Phi's quartic and Q4's phi_d mass^2; returns the number of roots
    left unmatched."""
    miss = 0
    for q in roots or []:
        hit = [e for e in PR_LOG if abs(e['n'] - float(q['n'])) <= 1e-12 and abs(e['Mt'] - float(q['Mt'])) <= 1e-9]
        if hit:
            e = hit[-1]
            q.update(c_light=e['c_light'], consistent_light=e['consistent_light'],
                     PS_min_lam_light_tree=e['PS_min_lam_light_tree'],
                     PS_min_lam_light_tree_log10mu=e['PS_min_lam_light_tree_log10mu'],
                     PS_min_lam_h=e.get('PS_min_lam_h'), phid_m2_over_mR2=e.get('phid_m2_over_mR2'),
                     kappa_H_phid_positive=e.get('kappa_H_phid_positive'))
        else:
            miss += 1
    return miss


def annotate_light(rec):
    """Item 2's root summaries (msig_common.root_summary keeps no consistency dict): annotate_roots on them."""
    return annotate_roots((((rec or {}).get('item2') or {}).get('scan') or {}).get('roots', []))


_PREV_RUN_POINT = C.run_point                    # msig_common.run_point_rec (R5)


def run_point_mj(u, cfg):
    """R13 (see the module docstring): the multiple-point condition on the light-direction tree quartic when the M-J
    context asks for it (VMPP-light); otherwise a pure pass-through."""
    out = _PREV_RUN_POINT(u, cfg)
    if _MJ['mode'] is None or _MJ['mpp'] != 'light' or cfg.get('quartics') != 'planck':
        return out
    if getattr(out['tr'], 'mj', None) is None:
        raise MJConfigError('M-J: the light-direction multiple-point condition needs the M-J matching')
    STATS_MJ['mpp_light_runs'] += 1
    bphi, blight, boxh, _ = light_betas_at(out['y_ktr'], _MJ['s2'], _MJ['fl'])
    out['betacond_phi'] = out['betacond']
    out['betacond'] = float(-blight / boxh)
    return out


E.down_run = down_run_mj                         # R8, disclosed in the module docstring
E.diagnostics = diagnostics_mj                   # R9
M.consistency = consistency_mj                   # R10
S.point_record_x = point_record_mj               # R11 (record only)
_MSIGMA_CAP_HI = S.CAP_HI
S.CAP_HI = COVERAGE_HI                           # R12: the coverage rule (cap, neighbour rule) over the census range
C.run_point = run_point_mj                       # R13 (pass-through unless VMPP-light)


@contextlib.contextmanager
def msigma_cap():
    """M-Sigma's own coverage range (15.25-18.25), for reproducing M-Sigma's records (K10) only."""
    saved = S.CAP_HI
    S.CAP_HI = _MSIGMA_CAP_HI
    try:
        yield
    finally:
        S.CAP_HI = saved


def rebinding_status():
    rb = S.rebinding_status()
    rb['down_run_is_down_run_sigma'] = bool(_PREV_DOWN_RUN is S.down_run_sigma)       # R3 under R8
    rb['run_point_is_record_only'] = bool(_PREV_RUN_POINT is S.run_point_rec)          # R5 under R13
    rb.update(R8_down_run_is_down_run_mj=bool(E.down_run is down_run_mj),
              R9_diagnostics_is_mj=bool(E.diagnostics is diagnostics_mj and _ORIG_DIAG.__module__ == 'pt_engine'),
              R10_consistency_is_mj=bool(M.consistency is consistency_mj and _ORIG_CONS.__module__ == 'mp_common'),
              R11_point_record_is_mj=bool(S.point_record_x is point_record_mj and _ORIG_PRX.__module__ == 'msig_common'),
              R12_coverage_range=[S.CAP_LO, S.CAP_HI], R12_ok=bool(S.CAP_HI == COVERAGE_HI and _MSIGMA_CAP_HI == 18.25),
              R13_run_point_is_mj=bool(C.run_point is run_point_mj),
              mj_context_clear=bool(_MJ['mode'] is None))
    return rb


def rebindings_ok(rb):
    return bool(rb['upper_start_is_pl_upper_start'] and rb['integrate_is_integrate_sigma'] and
                rb['down_run_is_down_run_sigma'] and rb['run_point_is_record_only'] and rb['q_at_is_record_only'] and
                rb['solve_Q_is_damped_R7'] and rb['ps_rhs_is_original'] and rb['original_contents_unchanged'] and
                rb['SC_LRT_as_declared'] and rb['R8_down_run_is_down_run_mj'] and rb['R9_diagnostics_is_mj'] and
                rb['R10_consistency_is_mj'] and rb['R11_point_record_is_mj'] and rb['R12_ok'] and
                rb['R13_run_point_is_mj'] and rb['mj_context_clear'])


# ----------------------------------------------------------------------------------------------------------------
# 4. curves, the theta homotopy, the census plan, the adaptive schedule
# ----------------------------------------------------------------------------------------------------------------
def grid():
    """The log10 k grid of M-Sigma's curve (19 values), or (dry only) the MSJ_GRID subset."""
    if not GRID_ENV:
        return list(LOGK)
    sub = sorted({round(float(v), 2) for v in GRID_ENV.split(',') if v.strip()})
    bad = [v for v in sub if v not in LOGK]
    if bad:
        raise SystemExit('MSJ_GRID values %s are not grid points' % bad)
    return sub


def read_record(rel):
    return json.loads((SR / rel).read_text(encoding='utf-8'))


def homotopy_source():
    """The start of the theta homotopy: M-Sigma's run-1 central anchor solution (real), or the map's LRT anchor
    solution (dry, Sigma removed).  Returns dict(snap, n, note)."""
    if NO_SIGMA:
        rec = read_record('results/pbm_curve_LRT.json')['anchor']
        return dict(snap=rec['snap'], n=float(rec['n']), note="the map's LRT anchor solution (dry: Sigma removed)")
    rec = read_record('results/msig_curve_central_run1.json')['anchor']
    return dict(snap=rec['snap'], n=float(rec['n']), note="M-Sigma's run-1 central anchor solution")


def theta_homotopy_start(mem, spec, log=None):
    """Anchor attempt 4 (declared): Q at (Mbar_Pl, n = the source's n*) with sin^2(theta) = 0, s2/4, s2/2, 3 s2/4, s2
    (the curve's f_L and kappa_H), from homotopy_source(), each solution seeding the next.  Returns dict(state = the
    snapshot at s2 or None, reached, path, source)."""
    log = log or say
    src = homotopy_source()
    state = dict(u=np.array(src['snap']['u'], float), Mt=float(src['snap']['Mt']), s=None)
    kw = P.kw_of(MPLR)
    path, reached = [], None
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        s2 = frac * spec['s2']
        try:
            mjc = mj_ctx(s2, spec['fl'], spec['kappa_H'], spec.get('match'), spec.get('mpp'), spec.get('target'))
            with mjc, S.member_ctx(mem), S.q_guard():
                with J.swap_content(M.CONTENTS[mem['content']]):
                    s = M.q_at(src['n'], kw, state, None)
            reached = s2
            path.append(dict(s2=s2, Mh=float(s['point']['Mh']), Mt=float(s['point']['Mt'])))
            log('    theta homotopy sin^2 = %.5f: M_h = %.4f, M_t = %.4f' % (s2, s['point']['Mh'], s['point']['Mt']))
        except Exception as ex:
            path.append(dict(s2=s2, error=str(ex)[:200]))
            log('    theta homotopy sin^2 = %.5f: no solution (%s)' % (s2, str(ex)[:120]))
            break
    ok = (reached is not None and abs(reached - spec['s2']) < 1e-15)
    return dict(state=P.snap(state) if ok else None, reached=reached, path=path, source=src['note'], n=src['n'])


def line(r):
    """The map's point line plus the status, the wall time and the matching record."""
    s = '  ' + P.fmt(r) + '  [%s, %s s]' % (r.get('status'), r.get('wall_s'))
    mj = r.get('mj')
    if r.get('status') == 'fit' and mj and 'lam_light' in mj:
        s += ('  [M-J %s: lambda_light %+.6f (tree %+.6f, hs_eff %+.6f, lambda_s %.6f ; engine trunc %+.6f) ; y_t SM/PS '
              '%.5f/%.5f ; m_nu3 phys %.4f eV]' % (mj.get('match'), mj['lam_light'], mj['lam_tree'], mj['lam_hs_eff'],
                                                   mj['lam_s'], mj['lam_engine_trunc'], mj['yt_SM_m'], mj['yt_PS_m'],
                                                   mj['m_nu3_phys_eV'] if mj.get('m_nu3_phys_eV') is not None else -1))
        cons = r.get('consistency') or {}
        if mj.get('PS_min_lam_light_tree') is not None:
            s += ('  [(c) on Phi: min %+.2e ; light direction: min %+.2e at log10 mu = %.3f, c_light %s, consistent_light '
                  '%s ; 16pi^2 beta_light(k_tr) %+.4f%s]' % (
                      mj.get('PS_min_lam_phi', float('nan')), mj['PS_min_lam_light_tree'],
                      mj.get('PS_min_lam_light_tree_log10mu') or float('nan'), cons.get('c_light'),
                      cons.get('consistent_light'), (mj.get('light_betas_ktr') or {}).get('beta_light_ktr', float('nan')),
                      (' ; MPP on the light direction (betacond_phi %+.3e)' % mj['betacond_phi'])
                      if mj.get('betacond_phi') is not None else ''))
    if 'item2' in r:
        s += '  [item 2: rule root n = %.5f inconsistent, kept; scan roots %s]' % (
            r['item2']['rule_root']['n'], [(round(q['n'], 4), round(q['Mt'], 3), q['consistent'])
                                           for q in r['item2']['scan'].get('roots', [])])
    if r.get('status', '').startswith('no fit'):
        s += '  max consistent M_h of the scan = %s' % r.get('max_consistent_Mh_scan')
    if r.get('failed_solves'):
        s += '  [failed solves %d; last integration error: %s]' % (len(r['failed_solves']),
                                                                   r['failed_solves'][-1].get('last_integration_error'))
    return s


def geometric_path(a, b, ratio):
    """The points after a on the geometric path from a to b, each step at most a factor `ratio`, ending exactly at b
    (empty for b = a)."""
    r = math.log(float(b) / float(a))
    if abs(r) < 1e-12:
        return []
    k = int(math.ceil(abs(r) / math.log(ratio) - 1e-9))
    return [float(a) * math.exp(r * j / k) for j in range(1, k)] + [float(b)]


def target_path(target):
    """I-17: the targets of the continuation after the fit at 0.050 eV: geometric steps of at most a factor TC_RATIO
    ending exactly at the curve's target (empty for a target of 0.050 eV)."""
    return geometric_path(MNU_ENGINE, target, TC_RATIO)


def kappa_path(kappa_H):
    """I-17: the kappa_H values of the continuation from kappa_H = 1 to the curve's kappa_H at the curve's target
    (geometric steps of at most a factor KC_RATIO; empty for kappa_H = 1)."""
    return geometric_path(KAPPA_DEFAULT, kappa_H, KC_RATIO)


def _secant_step(mem, k, start, fallback, n0):
    """I-17: one step of the continuation -- the secant of M-Sigma's fit rule only, in the member's context (a copy of
    msig_common._fit_nstar_rule's secant, its lines 981-1000, and of its record lines 1012-1016; no fallback, no scan,
    no item 2).  A Q solve that fails ends the step, as it ends the rule's secant.  Returns (record, snapshot) or
    (record with 'error', None)."""
    S.reset_stats()
    t0 = time.time()
    kw = P.kw_of(k)
    try:
        with S.member_ctx(mem), S.q_guard():
            with J.swap_content(M.CONTENTS[mem['content']]):
                state = P.mkstate(start)
                fb = (np.array(fallback['u'], float), fallback['Mt'])
                res, it = None, 0
                na = float(n0)
                sa = M.q_at(na, kw, state, fb)
                fa = sa['point']['Mh'] - MH_T
                if abs(fa) < 1e-4:
                    res = (na, sa)
                else:
                    nb = na - 0.02
                    sb = M.q_at(nb, kw, state, fb)
                    fb_ = sb['point']['Mh'] - MH_T
                    while res is None and it < 30:
                        if abs(fb_) < 1e-4:
                            res = (nb, sb)
                            break
                        if fb_ == fa:
                            break
                        nc = nb - fb_ * (nb - na) / (fb_ - fa)
                        nc = min(max(nc, S.N_LO), S.N_HI)
                        sc = M.q_at(nc, kw, state, fb)
                        fc = sc['point']['Mh'] - MH_T
                        na, fa, nb, fb_, sb = nb, fb_, nc, fc, sc
                        it += 1
                if res is None:
                    return dict(error='the secant did not converge (%d iterations)' % it,
                                wall_s=round(time.time() - t0, 1)), None
                nstar, s = res
                rec = S.point_record_x(s, kw)
                rec.update(logk=math.log10(k), n=float(nstar), fit=dict(method='secant (I-17 step)', iterations=it),
                           wall_s=round(time.time() - t0, 1))
                return rec, P.snap(state)
    except Exception as ex:
        return dict(error='no Q solution in the secant (%s)' % str(ex)[:160], wall_s=round(time.time() - t0, 1)), None


def _start_fit(mem, g0, guess_note, spec, log):
    """I-17's start (round 2's m3): M-Sigma's anchor attempts 1-3 (anchor_fit) at kappa_H = 1 and 0.050 eV, the curve's
    sin^2(theta), f_L, matching and multiple-point reading otherwise; if none gives a fit, attempt 4, the theta homotopy
    from M-Sigma's own anchor solution (theta_homotopy_start).  Returns (record, snapshot or None)."""
    sspec = dict(spec, kappa_H=KAPPA_DEFAULT, target=MNU_ENGINE)
    with mj_ctx(spec['s2'], spec['fl'], KAPPA_DEFAULT, spec.get('match'), spec.get('mpp'), MNU_ENGINE):
        a, s, _sweep, _hom = S.anchor_fit(mem, g0, guess_note, log)
        if s is None and S.status_of(a) != 'exception':
            th = theta_homotopy_start(mem, sspec, log)
            if th['state'] is not None:
                a4, s4 = S.fit_point(mem, MPLR, th['state'], th['state'], 1.50, log)
                if s4 is not None or S.status_of(a4) == 'exception':
                    a, s = a4, s4
    return a, s


def anchor_continuation(mem, g0, guess_note, spec, log):
    """I-17, anchor attempt 0 (a curve whose target is not 0.050 eV).  The anchor fit at kappa_H = 1 and 0.050 eV by
    M-Sigma's anchor attempts 1-4 (_start_fit) in the curve's declaration otherwise; then secant steps along the
    target path (kappa_H = 1, target_path) and the kappa_H path (the curve's target, kappa_path), each seeded by the
    previous step's state, n0 extrapolated linearly from the previous two steps of the same leg; a failed step is halved
    (in the log of the target or of kappa_H) up to TC_HALVINGS times; at the curve's declaration M-Sigma's full rule
    (fit_point, with item 2) from the last step's state with n0 = its n*.  Returns (the record of the fit at the curve's
    declaration, or the record of a code failure, or None; its snapshot or None; the path)."""
    T, kH = float(spec['target']), float(spec['kappa_H'])
    legs = [('target', [math.log(t) for t in target_path(T)]), ('kappa_H', [math.log(k) for k in kappa_path(kH)])]
    log('  anchor attempt 0 (I-17): the continuation from kappa_H = 1, 0.050 eV to kappa_H %.6f, %.9f eV (%d + %d steps)'
        % (kH, T, len(legs[0][1]), len(legs[1][1])))

    def ctx_of(leg, x):
        return (KAPPA_DEFAULT, math.exp(x)) if leg == 'target' else (math.exp(x), T)

    path = []
    r, s = _start_fit(mem, g0, guess_note, spec, log)
    st0 = S.status_of(r)
    path.append(dict(leg='start', kappa_H=KAPPA_DEFAULT, target=MNU_ENGINE, status=st0, n=r.get('n'), Mt=r.get('Mt'),
                     consistent=r.get('consistent'), wall_s=r.get('wall_s'), error=r.get('error')))
    log('    start (kappa_H 1, 0.050 eV, M-Sigma\'s attempts): %s ; n* %s ; M_t %s ; consistent %s ; %s s'
        % (st0, r.get('n'), r.get('Mt'), r.get('consistent'), r.get('wall_s')))
    if st0 == 'exception':
        return r, None, path
    if s is None:
        return None, None, path
    state, n_cur = s, float(r['n'])
    for leg, xs in legs:
        if not xs:
            continue
        x_cur = math.log(MNU_ENGINE) if leg == 'target' else 0.0
        hist = [(x_cur, n_cur)]
        for x_goal in xs:
            todo, halvings = [x_goal], 0
            while todo:
                x = todo[0]
                if len(hist) >= 2 and abs(hist[-1][0] - hist[-2][0]) > 0.0:
                    (x1, n1), (x2, n2) = hist[-2], hist[-1]
                    n0 = min(max(n2 + (n2 - n1) * (x - x2) / (x2 - x1), S.N_LO), S.N_HI)
                else:
                    n0 = hist[-1][1]
                k_, t_ = ctx_of(leg, x)
                with mj_ctx(spec['s2'], spec['fl'], k_, spec.get('match'), spec.get('mpp'), t_):
                    rr, ss = _secant_step(mem, MPLR, state, g0, n0)
                path.append(dict(leg=leg, kappa_H=k_, target=t_, n0=n0, status=('fit' if ss is not None else 'no step'),
                                 n=rr.get('n'), Mt=rr.get('Mt'), consistent=rr.get('consistent'), wall_s=rr.get('wall_s'),
                                 error=rr.get('error'), iterations=(rr.get('fit') or {}).get('iterations')))
                log('    %s step kappa_H %.6f, target %.9f eV (n0 %.6f): %s ; n* %s ; M_t %s ; consistent %s ; %s s'
                    % (leg, k_, t_, n0, path[-1]['status'], ('%.6f' % rr['n']) if rr.get('n') is not None else None,
                       ('%.4f' % rr['Mt']) if rr.get('Mt') is not None else None, rr.get('consistent'),
                       rr.get('wall_s')))
                if ss is not None:
                    state, n_cur = ss, float(rr['n'])
                    hist.append((x, n_cur))
                    todo.pop(0)
                elif halvings < TC_HALVINGS:
                    halvings += 1
                    todo.insert(0, 0.5 * (hist[-1][0] + x))
                else:
                    log('    the continuation stops: no step after %d halvings' % TC_HALVINGS)
                    return None, None, path
    with mj_ctx(spec['s2'], spec['fl'], kH, spec.get('match'), spec.get('mpp'), T):
        r, s = S.fit_point(mem, MPLR, state, g0, n_cur, log)
    st1 = S.status_of(r)
    path.append(dict(leg='final (M-Sigma\'s rule)', kappa_H=kH, target=T, n0=n_cur, status=st1, n=r.get('n'),
                     Mt=r.get('Mt'), consistent=r.get('consistent'), wall_s=r.get('wall_s'), error=r.get('error')))
    log('    final (M-Sigma\'s rule at the curve\'s declaration, n0 %.6f): %s ; n* %s ; M_t %s ; consistent %s ; %s s'
        % (n_cur, st1, r.get('n'), r.get('Mt'), r.get('consistent'), r.get('wall_s')))
    if st1 == 'exception':
        return r, None, path
    if s is None:
        return None, None, path
    return r, s, path


def run_curve(spec, log=None, t_start=None):
    """C1 at one sin^2(theta): M-Sigma's central curve procedure (msig_run.job_curve, its lines 140-188) inside the M-J
    matching context: the anchor at Mbar_Pl (I-17: attempt 0, the target continuation, for a target other than 0.050 eV;
    then n0 = 1.50: M-Sigma's three attempts, then the theta homotopy), the descent 18.25 -> 15.00 and the ascent
    18.50 -> 19.50, each point from the previous successful one."""
    log = log or say
    t0 = time.time() if t_start is None else t_start
    mem = member()
    gr = grid()
    hdr('C1: fitted curve %s, sin^2(theta) = %.10f (cos(theta) = %.10f), f_L %s, kappa_H %.4f, matching %s, MPP on %s, '
        'target %.9f eV -- %s' % (spec['key'], spec['s2'], math.sqrt(1.0 - spec['s2']), spec['fl'], spec['kappa_H'],
                                  spec.get('match'), spec.get('mpp'), spec.get('target'), spec['role']))
    log('  member: %s ; content %s ; grid %s' % (mem['desc'], mem['content'], gr))
    g0, guess_note = S.start_guess(mem, log)     # outside the M-J context: the engine's gauge fit, unchanged
    with mj_ctx(spec['s2'], spec['fl'], spec['kappa_H'], spec.get('match'), spec.get('mpp'), spec.get('target')):
        del PR_LOG[:]
        a0, s0, tc = None, None, None
        if ANCHOR_CONTINUATION and target_path(spec['target']):
            a0, s0, tc = anchor_continuation(mem, g0, guess_note, spec, log)
        if s0 is not None or (a0 is not None and S.status_of(a0) == 'exception'):
            anchor, sa, homotopy = a0, s0, None
            anchor['anchor_attempts'] = [dict(start='continuation (I-17; %d points)' % len(tc),
                                              status=S.status_of(a0), error=a0.get('error'),
                                              n=a0.get('n'), Mt=a0.get('Mt'), consistent=a0.get('consistent'),
                                              wall_s=round(sum(q.get('wall_s') or 0.0 for q in tc), 1))]
            anchor['anchor_start_used'] = 'target continuation' if s0 is not None else None
            sweep = (dict(state=sa, n0=anchor['n'], src=dict(point='anchor', consistent=bool(anchor['consistent'])))
                     if sa is not None else dict(state=g0, n0=1.50, src=dict(point='starting guess', consistent=None)))
        else:
            anchor, sa, sweep, homotopy = S.anchor_fit(mem, g0, guess_note, log)
            if tc is not None:
                anchor['anchor_attempts'].insert(0, dict(start='continuation (I-17)',
                                                         status='no fit at kappa_H %.6f, %.9f eV (%s)'
                                                         % (tc[-1]['kappa_H'], tc[-1]['target'], tc[-1]['leg']),
                                                         wall_s=round(sum(q.get('wall_s') or 0.0 for q in tc), 1)))
        if tc is not None:
            anchor['target_continuation'] = tc
        unmatched = annotate_light(anchor)
        theta_h = None
        if sa is None and S.status_of(anchor) != 'exception':
            log('  anchor: no fit in M-Sigma\'s three attempts; attempt 4 from the theta homotopy')
            theta_h = theta_homotopy_start(mem, spec, log)
            attempts = anchor['anchor_attempts']
            if theta_h['state'] is not None:
                a4, s4 = S.fit_point(mem, MPLR, theta_h['state'], theta_h['state'], 1.50, log)
                unmatched += annotate_light(a4)
                attempts.append(dict(start='theta homotopy (%s, n = %.6f)' % (theta_h['source'], theta_h['n']),
                                     status=S.status_of(a4), error=a4.get('error'), n=a4.get('n'), Mt=a4.get('Mt'),
                                     consistent=a4.get('consistent'), wall_s=a4.get('wall_s')))
                if s4 is not None or S.status_of(a4) == 'exception':
                    anchor, sa = a4, s4
                    anchor['anchor_attempts'] = attempts
                    anchor['anchor_start_used'] = 'theta homotopy' if s4 is not None else None
                if s4 is not None:
                    sweep = dict(state=sa, n0=anchor['n'], src=dict(point='anchor', consistent=bool(anchor['consistent'])))
                elif sweep['src']['point'] == 'starting guess':
                    sweep = dict(state=theta_h['state'], n0=1.50,
                                 src=dict(point='theta homotopy state (Mbar_Pl)', consistent=None))
            else:
                attempts.append(dict(start='theta homotopy', status='no state (reached %s)' % theta_h['reached']))
        anchor['start_from'] = dict(point=anchor.get('anchor_start_used') or 'starting guess', consistent=None, n0=1.50)
        S.annotate(mem, anchor)
        log('  anchor (Mbar_Pl):' + line(anchor)[1:])
        log('  anchor attempts: %s' % [(a['start'], a['status']) for a in anchor['anchor_attempts']])
        if sa is None:
            log('  anchor failed in every attempt; both sweeps start from %s' % sweep['src']['point'])
        pts = {}
        for direction, ks in (('down', sorted([l for l in gr if l < LMPLR], reverse=True)),
                              ('up', sorted([l for l in gr if l > LMPLR]))):
            st, n0, src = sweep['state'], sweep['n0'], sweep['src']
            for lk in ks:
                del PR_LOG[:]
                r, s = S.fit_point(mem, 10.0 ** lk, st, g0, n0)
                unmatched += annotate_light(r)
                r['logk'] = lk
                r['start_from'] = dict(src, n0=n0)
                S.annotate(mem, r)
                log(line(r))
                if s is not None:
                    r['snap'] = s
                    st, n0, src = s, r['n'], dict(point='%.2f' % lk, consistent=bool(r['consistent']))
                pts['%.2f' % lk] = r
    anchor['snap'] = sa if sa is not None else sweep['state']
    res = dict(member='central', member_spec=mem, curve=spec, grid=gr, starting_guess=g0,
               starting_guess_note=guess_note, anchor=anchor, points=pts, anchor_attempts=anchor['anchor_attempts'],
               anchor_start_used=anchor.get('anchor_start_used'), homotopy=homotopy, homotopy_used=homotopy is not None,
               theta_homotopy=theta_h, theta_homotopy_used=bool(anchor.get('anchor_start_used') == 'theta homotopy'),
               target_continuation=anchor.get('target_continuation'),
               target_continuation_used=bool(anchor.get('anchor_start_used') == 'target continuation'))
    res['started_from_inconsistent_fit'] = [k for k, r in sorted(pts.items()) if r['start_from'].get('consistent') is False]
    cnt = {st_: sum(1 for r in pts.values() if r['status'] == st_) for st_ in ('fit', 'no fit', 'no fit (above range)',
                                                                              'unsolved', 'exception')}
    cnt['inconsistent'] = sum(1 for r in pts.values() if r['status'] == 'fit' and not r['consistent'])
    res['counts'] = cnt
    res['damped_solves'] = sum(len(r.get('damped_solves') or []) for r in list(pts.values()) + [anchor])
    res['has_target'] = has_target(res)
    res['item2_light_unmatched'] = unmatched
    res['seconds'] = round(time.time() - t0, 1)
    log('curve %s (sin^2 = %.6f): %d points: %s ; damped solves (R7) %d ; W_exp non-empty %s ; %.0f s'
        % (spec['key'], spec['s2'], len(pts), cnt, res['damped_solves'], res['has_target'], time.time() - t0))
    return res


def has_target(cur):
    """The curve has a target: W_exp (consistent C1 points, M-Sigma's windows with interpolated edges) is non-empty."""
    return bool(S.windows(S.curve_rows(cur, cur.get('grid')), BOUND_EXP))


def census_plan(cur, part):
    """The census at s_min in three parts (the author's I-9 with I-12): p1 = 15.25-16.75, p2 = 17.00-18.25 and the
    anchor, p3 = 18.50-19.50, or 'all'; (dry only) restricted to the MSJ_GRID subset (the anchor always kept)."""
    if part == 'all':
        pts = CENSUS_PARTS_MJ['p1'] + CENSUS_PARTS_MJ['p2'] + CENSUS_PARTS_MJ['p3']
    elif part in CENSUS_PARTS_MJ:
        pts = CENSUS_PARTS_MJ[part]
    else:
        raise SystemExit('census part must be p1, p2, p3 or all')
    plan = [('anchor (Mbar_Pl)', LMPLR) if p == 'anchor' else ('grid point', float(p)) for p in pts]
    if GRID_ENV:
        sub = set(grid())
        plan = [q for q in plan if q[0].startswith('anchor') or round(q[1], 2) in sub]
    return plan


def census_points_needed():
    """The census points of the s_min curve: the anchor and every census grid point in the run's grid."""
    return {round(LMPLR, 4)} | {round(lk, 4) for lk in CENSUS_GRID if lk in grid()}


def curve_outcome(cur):
    """A curve's outcome on W_exp alone: True (W_exp non-empty), False, or None (a code failure in the curve)."""
    if curve_code_failure(cur):
        return None
    return has_target(cur)


def has_target_summary(summ):
    """M-Sigma's curve target conditions (its rules 3-4, ignoring code failures and controls): W_exp non-empty on the
    curve, or a consistent curve, item-2 (or census) root with |M_t - 172.57| <= 0.58 GeV."""
    return bool(summ['W_exp']) or bool(summ['roots_in_W_exp'])


def wexp_width(summ):
    """The width of W_exp in log10 k (the sum over its intervals)."""
    return float(sum(iv['hi'] - iv['lo'] for iv in summ['W_exp']))


def trans_planckian_only(summ):
    """Q6: a target that lies only above 10^19.09 GeV (every W_exp interval and every root in W_exp)."""
    if not has_target_summary(summ):
        return False
    ivs = summ['W_exp']
    roots = summ['roots_in_W_exp']
    return bool(all(iv['lo'] >= LOG_MPL_Q6 - 1e-12 for iv in ivs) and all(q['logk'] >= LOG_MPL_Q6 - 1e-12 for q in roots))


def stand_in_only(q):
    """M3: a genuine root that fails only through (d) and/or f's range (condition (a) through f, condition (b) through
    f >= sqrt(4 pi) with every other coupling perturbative: M-Sigma's f_only_of)."""
    fl = list(q.get('failing') or [])
    if not fl or 'c' in fl:
        return False
    rest = [x for x in fl if x != 'd']
    if not rest:
        return True
    return bool(S.f_only_of(dict(q, failing=rest)))


def stand_in_limited(kill_roots):
    """Q5 (M3): every genuine kill-window root (at least one) fails only through (d) and/or f's range."""
    return bool(kill_roots and all(stand_in_only(q) for q in kill_roots))


def kill_roots_of(summ):
    """The genuine roots (consistent or not) within the kill window, with their failing conditions (M-Sigma's stand-in
    record)."""
    return list((summ.get('stand_in') or {}).get('roots_in_kill') or [])


def cell_info(key, summ, code_failure, census=False):
    """One map cell for the label, the schedule and the qualifiers: its outcome (True: M-Sigma's target conditions on the
    member summary given -- the curve's, or with its census where one exists (round 2's C1); False; None: a code
    failure), whether a census entered, the source of a target, its miss, the width of W_exp, its kill-window roots and
    Q6."""
    c = MAP[key]
    out = None if code_failure else has_target_summary(summ)
    src = None
    if out:
        srcs = {q.get('source') for q in summ['roots_in_W_exp']}
        src = 'curve' if (summ['W_exp'] or (srcs & {'curve', 'item 2'})) else ('census' if 'census' in srcs else None)
    return dict(key=key, fl=c['fl'], kappa_H=c['kappa_H'], order=c['order'], outcome=out, miss=summ.get('miss'),
                width=wexp_width(summ), label_curve=summ.get('label'), kill_roots=kill_roots_of(summ),
                tp_only=trans_planckian_only(summ), code_failure=bool(code_failure), census=bool(census),
                target_source=src)


def census_cell_info(key, cur, csumm):
    """A censused map cell's outcome (collect; round 2's C1 with referee r3's m1): cell_info on the member summary with
    the census, where a code failure in the curve or in any census point (the summary's code_failures, rule 0.2.6)
    makes the cell's outcome void (None), whatever the census found elsewhere -- as a code failure does for a curve."""
    return cell_info(key, csumm, list(curve_code_failure(cur)) + list(csumm.get('code_failures') or []), census=True)


def path_of(cells, force=None):
    """The schedule's path after stage 1: 'pass' (some map cell has a target), 'fail' (none, and no code failure) or
    'inconclusive' (none, and a code failure).  force ('pass' | 'fail', dry runs only) overrides it."""
    if force in ('pass', 'fail'):
        return force
    if any(c['outcome'] is True for c in cells):
        return 'pass'
    if any(c['outcome'] is None for c in cells):
        return 'inconclusive'
    return 'fail'


def _by_order(cells):
    return sorted(cells, key=lambda c: c['order'])


def bstar_fail(cells):
    """FAIL path: the map cell with the smallest miss (ties by list order); the f_L = 0, kappa_H = 1 cell if no cell has a
    consistent root."""
    cands = [c for c in _by_order(cells) if c['miss'] is not None and c['outcome'] is not None]
    if not cands:
        return [c for c in cells if c['fl'] == 'zero' and c['kappa_H'] == KAPPA_DEFAULT][0]['key']
    best = min(c['miss'] for c in cands)
    return [c for c in cands if c['miss'] == best][0]['key']


def bstar_pass(cells):
    """PASS path: the map cell with a target and the widest W_exp in log10 k (ties by list order); without any target
    (a forced dry-run path) the FAIL path's rule."""
    cands = [c for c in _by_order(cells) if c['outcome'] is True]
    if not cands:
        return bstar_fail(cells)
    best = max(c['width'] for c in cands)
    return [c for c in cands if c['width'] == best][0]['key']


def census_order(cells):
    """Round 2's C1 (the author's choice): on the FAIL path (and, referee r3's m2, the INCONCLUSIVE path) every map cell
    is censused, the closest first -- the cells by their curve miss ascending (a cell without a consistent root last),
    ties by list order."""
    return [c['key'] for c in sorted(cells, key=lambda c: (c['miss'] is None, c['miss'] if c['miss'] is not None else 0.0,
                                                          c['order']))]


def census_queue(cells):
    """The census parts in queue order: each cell of census_order in turn, its parts p1, p2, p3."""
    return [(k, part) for k in census_order(cells) for part in ('p1', 'p2', 'p3')]


def census_label(labels):
    """Stage 1b: the label from M-Sigma's member labels at the two census declarations (dict cell -> label).  Either
    with a target -> JOINT-PASS (conditional; via the census at that cell); both NO TARGET (robust) -> JOINT-FAIL; either
    INCONCLUSIVE -> INCONCLUSIVE (the builder's reading for a mixed MARGINAL + INCONCLUSIVE pair: the existential question
    cannot be closed at an inconclusive declaration); otherwise JOINT-FAIL (MARGINAL).  Returns (label, via)."""
    tg = [k for k, l in labels.items() if l in S.TARGETS]
    if tg:
        return 'JOINT-PASS (conditional)', 'census: %s' % ', '.join(sorted(tg, key=lambda k: MAP[k]['order']))
    if all(l == 'NO TARGET (robust)' for l in labels.values()):
        return 'JOINT-FAIL', None
    if any(l == 'INCONCLUSIVE' for l in labels.values()):
        return 'INCONCLUSIVE', None
    return 'JOINT-FAIL (MARGINAL)', None


def q1_map(cells):
    """Q1: the map cells per f_L reading -- kappa_H with a target (curve or census; those found by a census also listed
    apart), without one, with a code failure -- and whether the entry is a lower bound (a cell of that reading without a
    census: one branch per point; round 2's C1)."""
    out = {}
    for fl in FL_READINGS:
        cs = _by_order([c for c in cells if c['fl'] == fl])
        out[fl] = dict(target=[c['kappa_H'] for c in cs if c['outcome'] is True],
                       target_by_census=[c['kappa_H'] for c in cs if c['outcome'] is True
                                         and c.get('target_source') == 'census'],
                       none=[c['kappa_H'] for c in cs if c['outcome'] is False],
                       code_failure=[c['kappa_H'] for c in cs if c['outcome'] is None],
                       lower_bound=bool(any(not c.get('census') for c in cs)))
    return out


def q2_truncation(cells):
    """Q2: targets (curve or census) under both f_L readings, only one, or neither; a lower bound when some cell lacks a
    census."""
    t = [fl for fl in FL_READINGS if any(c['outcome'] is True for c in cells if c['fl'] == fl)]
    s = 'both readings' if len(t) == 2 else ('only f_L = %s' % ('0' if t[0] == 'zero' else 'f') if t else 'neither reading')
    if any(not c.get('census') for c in cells):
        s += ' (a lower bound: cells without a census)'
    return s


def q6_cells(cells):
    """Q6: the cells whose target (curve or census) lies only above 10^19.09 GeV, and whether every target is of that
    kind."""
    tg = [c for c in cells if c['outcome'] is True]
    tp = [c['key'] for c in tg if c['tp_only']]
    return dict(cells=tp, all_targets_trans_planckian=bool(tg and len(tp) == len(tg)))


SQRT4PI = math.sqrt(4.0 * math.pi)


def strain_roots(cur, census=None):
    """Q7 ("stand-in strain"; recorded, no label effect): every genuine root of a curve -- its fits, its item-2 roots
    and, with a census, the census roots -- with f(k_tr), f(k_tr)/sqrt(4 pi) and the minimum of Phi's quartic on
    [m_R, k_tr) (c_Phi1 of the full running; None where a record keeps none)."""
    out = []

    def add(lk, src_, n, mt, ok, f, cphi, failing):
        out.append(dict(logk=lk, source=src_, n=n, Mt=mt, consistent=bool(ok), failing=failing, f_ktr=f,
                        f_over_sqrt4pi=(float(f) / SQRT4PI) if f is not None else None, c_Phi1_min=cphi))
    for r in [cur['anchor']] + [cur['points'][k] for k in sorted(cur['points'])]:
        lk = r['logk'] if r.get('logk') is not None else LMPLR
        if S.status_of(r) == 'fit':
            c = r.get('consistency') or {}
            add(lk, 'curve', r['n'], r['Mt'], r['consistent'], c.get('f_ktr'),
                c.get('PS_min_lam_h', (r.get('mj') or {}).get('PS_min_lam_phi')), S.failing_of(c))
        for q in (((r.get('item2') or {}).get('scan') or {}).get('roots') or []):
            add(lk, 'item 2', q['n'], q['Mt'], q['consistent'], q.get('f_ktr'), q.get('PS_min_lam_h'), q.get('failing'))
    for cp in (census or {}).get('points', []):
        if cp.get('exception'):
            continue
        for q in ((cp.get('scan') or {}).get('roots') or []):
            c = q.get('consistency') or {}
            add(round(float(cp['logk']), 4), 'census', q['n'], q['Mt'], q['consistent'],
                q.get('f_ktr', c.get('f_ktr')), c.get('PS_min_lam_h'), q.get('failing'))
    return out


def q7_kill(roots):
    """Q7 at a census declaration (FAIL and INCONCLUSIVE paths): the genuine roots in the kill window, consistent or
    not."""
    return [q for q in roots if abs(q['Mt'] - MT_EXP) <= BOUND_EXP + DPRIME_KILL]


def q7_closest(roots):
    """Q7 for a map cell: the root closest to 172.57 GeV, consistent or not (ties: all)."""
    if not roots:
        return []
    best = min(abs(q['Mt'] - MT_EXP) for q in roots)
    return [q for q in roots if abs(q['Mt'] - MT_EXP) == best]


def q7_window(summ, roots):
    """Q7 at B* (PASS path): the consistent curve fits inside W_exp; without any, its closest roots."""
    sel = [q for q in roots if q['source'] == 'curve' and q['consistent']
           and any(iv['lo'] - 1e-9 <= q['logk'] <= iv['hi'] + 1e-9 for iv in summ['W_exp'])]
    return sel if sel else q7_closest(roots)


def joint_label(cells, census_labels=None, census_kill_roots=None, g0_target=None, ctrl_ok=True,
                reading_variants=None):
    """Protocol sec. 3: the label of the map.  cells: the twelve cell_info dicts from each cell's curve-or-census outcome
    (round 2's C1; a code failure in a cell's curve or census voids its outcome, referee r3's m1); census_labels: dict
    cell -> M-Sigma's member label with its census (FAIL and INCONCLUSIVE paths: every map cell; None while one is
    missing); census_kill_roots: the kill-window roots of every censused cell; g0_target: G0's curve target (True/False;
    None if missing); reading_variants: the variants of READING_VARIANTS with a curve target at B* (round 2's M3).  On
    the INCONCLUSIVE path (no curve target, a code failure) a census target gives JOINT-PASS (conditional; census:
    <cells>), else INCONCLUSIVE stands (referee r3's m2).  Returns dict(label (None: INCOMPLETE), reason, via,
    stand_in_limited, baseline, reading_conditional, qualifiers Q1, Q2, Q6)."""
    q = dict(Q1=q1_map(cells), Q2=q2_truncation(cells), Q6=q6_cells(cells))
    res = dict(label=None, reason=None, via=None, stand_in_limited=None, baseline=None, reading_conditional=None,
               qualifiers=q)
    if not ctrl_ok:
        res.update(label='INCONCLUSIVE', reason='a control failed: the run is BROKEN')
        return res
    n = len(cells)
    tg = [c for c in cells if c['outcome'] is True]
    cf = [c for c in cells if c['outcome'] is None]
    bycen = sorted([c for c in tg if c.get('target_source') == 'census'], key=lambda c: c['order'])
    via = ('census: %s' % ', '.join(c['key'] for c in bycen)) if bycen else None
    if len(tg) == n:
        res.update(label='JOINT-PASS (robust)', reason='every map cell has a target', via=via)
        return res
    if tg:
        res.update(label='JOINT-PASS (conditional)', via=via,
                   reason='%d of %d map cells have a target (%d by a census); the cells without one are not excluded '
                          '(one branch per point where no census ran)' % (len(tg), n, len(bycen)))
        return res
    if cf:
        res.update(label='INCONCLUSIVE', reason='no map cell has a target and the cells %s have a code failure'
                   % [c['key'] for c in cf])
        return res
    if census_labels is None:
        res.update(reason='INCOMPLETE: no map cell has a target and the census (stage 1b) is incomplete')
        return res
    lab, cvia = census_label(census_labels)
    res.update(label=lab, via=cvia, reason='no map cell has a target; the census of every map cell: %s'
               % {k: census_labels[k] for k in sorted(census_labels, key=lambda k: MAP[k]['order'])})
    if lab in ('JOINT-FAIL', 'JOINT-FAIL (MARGINAL)'):
        res['stand_in_limited'] = stand_in_limited(list(census_kill_roots or []))
        res['reading_conditional'] = list(reading_variants or []) or None
        if g0_target is None:
            res.update(label=None, reason='INCOMPLETE: the label would be %s, and G0 is missing (M2)' % lab)
        elif g0_target is False:
            res.update(label='INCONCLUSIVE', baseline=True,
                       reason='INCONCLUSIVE (baseline): the label would be %s, but the theta = 0 curve G0 has no target '
                              '(M2)' % lab)
    return res


def ladder_coverage(rung_outcomes):
    """PASS path: rung_outcomes dict rung -> outcome (s_min: B*'s map cell; L1-L3 at B*); the largest rung with a target
    and option 1's strict passes with sin^2(theta) at or below it (a ladder, not a bisection)."""
    s2_of = dict([('s_min', S_MIN)] + [(k, s2) for k, s2, _, _ in LADDER])
    tg = [k for k, o in rung_outcomes.items() if o is True]
    top = max(tg, key=lambda k: s2_of[k]) if tg else None
    return dict(rungs=rung_outcomes, largest_with_target=top,
                largest_s2=(s2_of[top] if top else None), counts=strict_pass_counts(s2_of[top] if top else None))


def q4_phid(cur, summ, path):
    """Q4 ((b)-internal, m10): the phi_d diagonal mass^2 (s^2 M_H^2 - c_pi2R w^2/2)/m_R^2 along B*'s window (PASS path:
    the consistent fits inside W_exp, or the two fits bracketing each interval) or at its closest roots (FAIL path), and
    the kappa_H at which it turns positive at those points."""
    rows = []
    for r in [cur['anchor']] + list(cur['points'].values()):
        mj = r.get('mj') if S.status_of(r) == 'fit' else None
        if mj and mj.get('phid_m2_over_mR2') is not None:
            rows.append(dict(logk=r['logk'] if r.get('logk') is not None else LMPLR, Mt=r['Mt'],
                             consistent=bool(r['consistent']), phid=mj['phid_m2_over_mR2'],
                             kappa_pos=mj.get('kappa_H_phid_positive')))
    rows.sort(key=lambda t: t['logk'])
    pick = []
    if path == 'pass' and summ['W_exp']:
        for iv in summ['W_exp']:
            inside = [t for t in rows if t['consistent'] and iv['lo'] - 1e-9 <= t['logk'] <= iv['hi'] + 1e-9]
            if not inside:
                below = [t for t in rows if t['consistent'] and t['logk'] < iv['lo']]
                above = [t for t in rows if t['consistent'] and t['logk'] > iv['hi']]
                inside = ([below[-1]] if below else []) + ([above[0]] if above else [])
            pick += inside
    else:
        cons = [t for t in rows if t['consistent']]
        pool = cons if cons else rows
        if pool:
            best = min(abs(t['Mt'] - MT_EXP) for t in pool)
            pick = [t for t in pool if abs(t['Mt'] - MT_EXP) == best]
    signs = sorted(set('positive' if t['phid'] > 0 else 'negative' for t in pick))
    kp = [t['kappa_pos'] for t in pick if t['kappa_pos'] is not None]
    return dict(points=pick, sign=(signs[0] if len(signs) == 1 else ('mixed' if signs else None)),
                kappa_H_positive_range=([min(kp), max(kp)] if kp else None))


def q4_census(roots):
    """Q4 at a cell whose target the census found: its census roots in W_exp (consistent, |M_t - 172.57| <= 0.58 GeV),
    with the phi_d mass^2 and the kappa_H at which it turns positive (from R11's log, annotate_roots)."""
    pick = [dict(logk=q['logk'], Mt=q['Mt'], consistent=True, phid=q.get('phid_m2_over_mR2'),
                 kappa_pos=q.get('kappa_H_phid_positive'))
            for q in roots if q.get('consistent') and abs(q['Mt'] - MT_EXP) <= BOUND_EXP]
    signs = sorted(set('positive' if t['phid'] > 0 else 'negative' for t in pick if t['phid'] is not None))
    kp = [t['kappa_pos'] for t in pick if t['kappa_pos'] is not None]
    return dict(points=pick, sign=(signs[0] if len(signs) == 1 else ('mixed' if signs else None)),
                kappa_H_positive_range=([min(kp), max(kp)] if kp else None))


def schedule(cells, stage2_present, census_complete=None, force=None):
    """The schedule (protocol sec. 1.3).  cells: the cell_info dicts of the map cells with a record (stage 1, curve
    alone); stage2_present: the stage-2 keys with a record declared at the current B*; census_complete: dict cell ->
    True if its three census parts are complete.  After stage 1 (all twelve cells): the path, B*, the stage-2 curves
    (PASS: G0, V050, VM3, Vmix, VMPP-light, L1-L3; FAIL and INCONCLUSIVE: G0, V050, VM3, Vmix, VMPP-light, G1, G2) and,
    on the FAIL and INCONCLUSIVE paths, stage 1b: the census of EVERY map cell (round 2's C1; referee r3's m2 for the
    INCONCLUSIVE path), 36 parts queued alongside stage 2 in census_queue's order.  force: MSJ_FORCE_PATH (dry runs
    only)."""
    st = dict(stage1_complete=bool(len(cells) == len(MAP_KEYS)), path=None, bstar=None, census_cells=None,
              census_queue=None, census_required=False, census_complete=None, stage2_keys=None, stage2_complete=False,
              next_jobs=[], forced=(force if force in ('pass', 'fail') else None))
    if not st['stage1_complete']:
        have = {c['key'] for c in cells}
        st['next_jobs'] = ['stage 1: map cells %s' % [k for k in MAP_KEYS if k not in have]]
        return st
    path = path_of(cells, force)
    st['path'] = path
    st['bstar'] = bstar_pass(cells) if path == 'pass' else bstar_fail(cells)
    keys2 = STAGE2_PASS if path == 'pass' else STAGE2_FAIL
    st['stage2_keys'] = list(keys2)
    miss2 = [k for k in keys2 if k not in stage2_present]
    st['stage2_complete'] = bool(not miss2)
    nj = []
    if miss2:
        nj.append('stage 2: curves %s (B* = %s)' % (miss2, st['bstar']))
    if path in ('fail', 'inconclusive'):
        st['census_required'] = True
        st['census_cells'] = census_order(cells)
        st['census_queue'] = census_queue(cells)
        cc = census_complete or {}
        st['census_complete'] = {k: bool(cc.get(k)) for k in st['census_cells']}
        missc = [k for k in st['census_cells'] if not st['census_complete'][k]]
        if missc:
            nj.append('stage 1b: the census (p1, p2, p3) of %s (queue order)' % missc)
    st['next_jobs'] = nj
    return st


def plan_jobs(st, have_maps, have_stage2, have_parts):
    """The jobs the schedule calls for, in launch order (referee r3's m3: the driver msj_drive.py launches only these):
    before stage 1 is complete, the map curves without a record; after it, the stage-2 curves without a record declared
    at B*, then (FAIL and INCONCLUSIVE paths) the census parts without a usable record, in census_queue's order (a cell
    whose census is complete needs none).  have_maps, have_stage2: the keys with a usable record; have_parts: the
    (cell, part) pairs with a usable census record (made from the cell's current curve record).  Each job is a list
    ['curve', key] or ['census', cell, part] (the arguments of msj_run.py)."""
    if not st['stage1_complete']:
        return [['curve', k] for k in MAP_KEYS if k not in have_maps]
    jobs = [['curve', k] for k in (st['stage2_keys'] or []) if k not in have_stage2]
    if st['census_required']:
        done = st['census_complete'] or {}
        jobs += [['census', c, p] for c, p in (st['census_queue'] or [])
                 if not done.get(c) and (c, p) not in have_parts]
    return jobs


def compare_curves(cur, ref):
    """m2: a curve against a reference curve, per point: the statuses and, where both are fits, dn*, dM_t and the
    consistency (G0 against M-Sigma's run-1 central curve; K10 runs it on M-Sigma's curve against itself)."""
    rows = []
    items = [('anchor', cur['anchor'], ref['anchor'])] + [(k, r, ref['points'].get(k))
                                                          for k, r in sorted(cur['points'].items())]
    for k, r, q in items:
        sa, sb = S.status_of(r), S.status_of(q)
        row = dict(point=k, status=sa, status_ref=sb)
        if sa == 'fit' and sb == 'fit':
            row.update(dn=r['n'] - q['n'], dMt=r['Mt'] - q['Mt'], consistent=r['consistent'],
                       consistent_ref=q['consistent'])
        rows.append(row)
    return rows


def compare_summary(rows):
    fits = [r for r in rows if 'dMt' in r]
    return dict(n_common_fits=len(fits), dMt_range=([min(r['dMt'] for r in fits), max(r['dMt'] for r in fits)]
                                                    if fits else None),
                dn_range=([min(r['dn'] for r in fits), max(r['dn'] for r in fits)] if fits else None),
                status_changes=[(r['point'], r['status_ref'], r['status']) for r in rows if r['status'] != r['status_ref']],
                consistency_changes=[(r['point'], r['consistent_ref'], r['consistent']) for r in fits
                                     if r['consistent'] != r['consistent_ref']])


def ladder_from_record():
    """The ladder's rungs from Test BAU-L's record: (key, sin^2, history, card, cls) of H2's least-admixed strict pass,
    H1's second and H1's largest (K2)."""
    rec = read_record('results/baul_run_run1.json')
    sr = rec['verdict']['V6-L pooled']['strict_records']
    h1 = sorted(sr['H1'], key=lambda r: float(r['doublet']['sin2']))
    h2 = sorted(sr['H2'], key=lambda r: float(r['doublet']['sin2']))
    pick = [('L1', 'H2', h2[0]), ('L2', 'H1', h1[1]), ('L3', 'H1', h1[-1])]
    return [(k, float(r['doublet']['sin2']), h, r['card'], int(r['cls'])) for k, h, r in pick]


def _light_flag(d):
    """The light-direction consistency carried by a point record, a census root or an annotated item-2 root (None if
    absent)."""
    if d.get('consistent_light') is not None:
        return bool(d['consistent_light'])
    c = d.get('consistency') or {}
    return None if c.get('consistent_light') is None else bool(c['consistent_light'])


def rv_light_curve(cur):
    """RV-c-light (recorded rule variant): a copy of a curve record whose fits and item-2 roots carry the
    light-direction consistency (consistent_light: (c) on the light-direction tree quartic) in place of 'consistent'.
    Returns (copy, number of records without the light flag, which keep their consistency)."""
    c = json.loads(json.dumps(cur, default=E.json_default))
    unknown = 0
    for r in [c.get('anchor') or {}] + list((c.get('points') or {}).values()):
        if S.status_of(r) == 'fit':
            fl = _light_flag(r)
            if fl is None:
                unknown += 1
            else:
                r['consistent'] = fl
        for q in (((r.get('item2') or {}).get('scan') or {}).get('roots') or []):
            fl = _light_flag(q)
            if fl is None:
                unknown += 1
            else:
                q['consistent'] = fl
    return c, unknown


def rv_light_census(census):
    """RV-c-light for a merged census: every census root's 'consistent' replaced by its light-direction consistency."""
    if census is None:
        return None, 0
    c = json.loads(json.dumps(census, default=E.json_default))
    unknown = 0
    for cp in c.get('points', []):
        for q in ((cp.get('scan') or {}).get('roots') or []):
            fl = _light_flag(q)
            if fl is None:
                unknown += 1
            else:
                q['consistent'] = fl
    return c, unknown


def strict_pass_counts(s_max):
    """Option 1's strict passes (BAU-L record, verdict['V6-L pooled']['strict_records'], doublet.sin2) with
    sin^2(theta) <= s_max, per history."""
    rec = read_record('results/baul_run_run1.json')
    sr = rec['verdict']['V6-L pooled']['strict_records']
    out = {}
    for H in ('H1', 'H2'):
        vals = sorted(float(r['doublet']['sin2']) for r in sr[H])
        out[H] = dict(total=len(vals), le_s_max=(sum(1 for v in vals if v <= s_max) if s_max is not None else 0),
                      min=vals[0] if vals else None, max=vals[-1] if vals else None)
    return out


def s_min_from_record():
    rec = read_record('results/baul_run_run1.json')
    sr = rec['verdict']['V6-L pooled']['strict_records']
    allv = []
    per = {}
    for H in ('H1', 'H2'):
        vals = sorted(float(r['doublet']['sin2']) for r in sr[H])
        per[H] = dict(n=len(vals), min=vals[0], max=vals[-1], cards=sorted(set(r['card'] for r in sr[H])))
        allv += vals
    smin = min(allv)
    who = [dict(H=H, card=r['card'], cls=r['cls'], sin2=r['doublet']['sin2'], w_L=r['doublet']['w_L'],
                y_t_PS=r['doublet']['y_t_PS'], avt=r['avt'], sgn=r['sgn'])
           for H in ('H1', 'H2') for r in sr[H] if float(r['doublet']['sin2']) == smin]
    return smin, per, who


def mj_label_of(summ_label):
    """Protocol sec. 3: the M-J label at s_min from M-Sigma's member label (rules 1-8 of M-Sigma's sec. 3.1, applied to
    the s_min curve with its census and Delta'_kill = 0.381)."""
    if summ_label in S.TARGETS:
        return 'JOINT-PASS'
    if summ_label == 'NO TARGET (robust)':
        return 'JOINT-FAIL'
    if summ_label == 'NO TARGET (marginal)':
        return 'JOINT-FAIL (MARGINAL)'
    return 'INCONCLUSIVE'


def curve_code_failure(cur):
    """A code failure in a curve record (rule 0.2.6): a point (or the anchor) with status 'exception', or a failed solve
    that recorded a code-type exception."""
    out = []
    for lk, r in [('anchor', cur.get('anchor') or {})] + sorted((cur.get('points') or {}).items()):
        if S.status_of(r) == 'exception':
            out.append(dict(point=lk, where='status exception'))
        cf = S.code_failures(r.get('failed_solves'), r.get('wrapper'))
        if cf:
            out.append(dict(point=lk, where='a code-type exception in a failed solve', errors=cf[:3]))
    return out


def same(a, b):
    """Deep equality of JSON-like values with NaN == NaN."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, float) and isinstance(b, float) and a != a and b != b:
        return True
    return a == b


# ----------------------------------------------------------------------------------------------------------------
# 5. start-up, output guard, records (copied from msig_common sec. 6 with M-J's names and switches)
# ----------------------------------------------------------------------------------------------------------------
class _Tee:
    def __init__(self, stream, fh):
        self._stream, self._fh = stream, fh

    def write(self, s):
        self._stream.write(s)
        self._fh.write(s)
        return len(s)

    def flush(self):
        self._stream.flush()
        self._fh.flush()

    def isatty(self):
        return False

    def __getattr__(self, k):
        return getattr(self._stream, k)


def abort(msg, code=2):
    say('ABORT: ' + msg)
    sys.exit(code)


def prefix_hash():
    """(sha256 of the raw bytes up to and including the marker, number of marker occurrences); (None, n) if the
    protocol file is missing (n = -1) or the marker is not unique."""
    if not PROTO.exists():
        return None, -1
    data = PROTO.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def dev_switches():
    return dict(MSJ_DRY=DRY, MSJ_NO_SIGMA=NO_SIGMA, MSJ_GRID=GRID_ENV, MSJ_THETA0_SIGMA=THETA0_SIGMA,
                MSJ_FORCE_PATH=FORCE_PATH)


def guard_mode():
    """A dry run writes only to SR/notes/test_mj_2026-10-01/dry/; a real run only to SR/results, only with a frozen
    EXPECTED_SHA and with no development switch."""
    if DRY:
        if OUT.resolve() == RESULTS.resolve():
            abort('MSJ_DRY=1 must not write into SR/results', 5)
        return
    bad = [k for k, v in (('MSJ_NO_SIGMA', NO_SIGMA), ('MSJ_GRID', GRID_ENV), ('MSJ_THETA0_SIGMA', THETA0_SIGMA),
                          ('MSJ_FORCE_PATH', FORCE_PATH)) if v]
    if bad:
        abort('a real run refuses the development switches %s' % bad, 5)
    if EXPECTED_SHA == 'TO_BE_FROZEN':
        abort('EXPECTED_SHA is TO_BE_FROZEN: the protocol is not frozen; only dry runs (MSJ_DRY=1) are allowed', 5)
    if OUT.resolve() != RESULTS.resolve():
        abort('a real run writes into SR/results only', 5)


def out_path(name):
    p = (OUT / name).resolve()
    if p.parent != OUT.resolve():
        abort('refusing to write outside %s: %s' % (OUT, p), 5)
    if DRY and p.parent == RESULTS.resolve():
        abort('a dry run must not write into SR/results', 5)
    if not DRY and p.parent != RESULTS.resolve():
        abort('a real run writes into SR/results only', 5)
    return p


def declared():
    return dict(S_MIN=S_MIN, T_33=T_33, T_M3=T_M3, T_U3_record=T_U3, MNU_ENGINE=MNU_ENGINE, LADDER=[list(r) for r in LADDER],
                LADDER_TM3=LADDER_TM3, S2_TOP=S2_TOP, READING_VARIANTS=list(READING_VARIANTS),
                KAPPA_GRID=list(KAPPA_GRID), FL_READINGS=list(FL_READINGS), MAP_CELLS=[list(c) for c in MAP_CELLS],
                KAPPA_DEFAULT=KAPPA_DEFAULT, G_R_NOMINAL=G_R_NOMINAL, MATCH=MATCH, MPP=MPP,
                ANCHOR_CONTINUATION=ANCHOR_CONTINUATION, TC_RATIO=TC_RATIO, KC_RATIO=KC_RATIO,
                TC_HALVINGS=TC_HALVINGS,
                c_on='Phi quartic (I-16 option A)', G_S2=G_S2, STAGE2_PASS=list(STAGE2_PASS),
                STAGE2_FAIL=list(STAGE2_FAIL), CENSUS_PARTS=CENSUS_PARTS_MJ, coverage_range=[S.CAP_LO, S.CAP_HI],
                DPRIME_KILL=DPRIME_KILL, BOUND_EXP=BOUND_EXP, LOG_MPL_Q6=LOG_MPL_Q6, n_range=[S.N_LO, S.N_HI],
                item2=S.ITEM2, coverage_min=S.COVERAGE_MIN)


def startup(name, script_file):
    guard_mode()
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = int(args.run)
    OUT.mkdir(parents=True, exist_ok=True)
    log_path = out_path('msj_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        abort('%s exists; failed runs are kept: rerun with a new --run N' % log_path, 3)
    fh = open(log_path, 'w', encoding='ascii', errors='backslashreplace', newline='\n', buffering=1)
    sys.stdout = _Tee(sys.stdout, fh)
    sys.stderr = _Tee(sys.stderr, fh)
    hdr('Test M-J -- msj_%s -- run %d -- started %s%s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
                                                          ' -- DRY RUN (pre-freeze)' if DRY else ''))
    say('log: %s' % log_path)
    say('python %s (%s) numpy %s scipy %s ; platform %s' % (platform.python_version(), sys.executable, np.__version__,
                                                           scipy.__version__, platform.platform()))
    say('development switches: %s' % dev_switches())
    h, nmark = prefix_hash()
    say('protocol %s: %s' % (PROTO.name, 'missing' if nmark == -1 else 'marker occurrences %d' % nmark))
    say('frozen_prefix_sha256 = %s ; EXPECTED_SHA = %s' % (h, EXPECTED_SHA))
    prefix_ok = bool(h is not None and EXPECTED_SHA != 'TO_BE_FROZEN' and h == EXPECTED_SHA)
    say('frozen_prefix_check = %s' % ('PASS' if prefix_ok else ('NOT FROZEN (dry run)' if DRY else 'FAIL')))
    if not prefix_ok and not DRY:
        abort('frozen prefix hash differs from EXPECTED_SHA (K1)', 2)
    pins = {}
    ok_pins = True
    for f, exp in PINS.items():
        got = sha_file(HERE / f)
        pins[f] = dict(sha256=got, expected=exp, ok=bool(got == exp))
        ok_pins &= (got == exp)
        say('%-16s sha256 = %s -> %s' % (f, got, 'PASS' if got == exp else 'FAIL'))
    inputs = {}
    for f, exp in INPUT_PINS.items():
        p = SR / f
        got = sha_file(p) if p.exists() else None
        inputs[f] = dict(sha256=got, expected=exp, ok=bool(got == exp))
        ok_pins &= (got == exp)
        say('%-44s sha256 = %s -> %s' % (f, got, 'PASS' if got == exp else 'FAIL'))
    if not ok_pins:
        abort('a pinned module or input record differs (K1)', 3)
    shas = {}
    for f in (pathlib.Path(script_file).resolve(), pathlib.Path(__file__).resolve()):
        shas[f.name] = sha_file(f)
        say('source_sha256 %s = %s' % (f.name, shas[f.name]))
    rb = rebinding_status()
    say('rebindings: R1 %s ; R3 integrate %s, down_run_sigma under R8 %s ; R5 %s ; R6 %s ; R7 %s ; ps_rhs original %s ; '
        'R8 down_run_mj %s ; R9 diagnostics_mj %s ; R10 consistency_mj %s ; R11 point_record_mj %s ; R12 coverage range '
        '%s ; R13 run_point_mj %s ; context clear %s'
        % (rb['upper_start_is_pl_upper_start'], rb['integrate_is_integrate_sigma'], rb['down_run_is_down_run_sigma'],
           rb['run_point_is_record_only'], rb['q_at_is_record_only'], rb['solve_Q_is_damped_R7'], rb['ps_rhs_is_original'],
           rb['R8_down_run_is_down_run_mj'], rb['R9_diagnostics_is_mj'], rb['R10_consistency_is_mj'],
           rb['R11_point_record_is_mj'], rb['R12_coverage_range'], rb['R13_run_point_is_mj'], rb['mj_context_clear']))
    say('R4 registered contents (M-Sigma): %s ; original mp_common.CONTENTS unchanged %s ; SC_LRT as declared %s'
        % (sorted(rb['registered']), rb['original_contents_unchanged'], rb['SC_LRT_as_declared']))
    if not rebindings_ok(rb):
        abort('rebinding state is not as declared', 3)
    say('declared: %s' % declared())
    return dict(name=name, run=run, log_path=str(log_path), prefix=h, prefix_ok=prefix_ok, pins=pins, inputs=inputs,
                pins_ok=bool(ok_pins), source_sha256=shas, rebindings=rb, t0=time.time())


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, E.Trajectory):
        return 'trajectory'
    return o


def save(ctx, name, obj):
    rec = dict(obj)
    rec.update(run=ctx['run'], frozen_prefix_sha256=ctx['prefix'], expected_sha=EXPECTED_SHA, dry_run=DRY,
               dev_switches=dev_switches(), pins=ctx['pins'], inputs=ctx['inputs'], source_sha256=ctx['source_sha256'],
               declared=declared(), elapsed_s=round(time.time() - ctx['t0'], 1),
               written=time.strftime('%Y-%m-%d %H:%M:%S'))
    txt = json.dumps(_jsonable(rec), indent=1, default=E.json_default)
    p_run = out_path('msj_%s_run%d.json' % (name, ctx['run']))
    if p_run.exists():
        abort('%s exists; records of a run number are never overwritten' % p_run, 3)
    p_run.write_text(txt, encoding='ascii')
    out_path('msj_%s.json' % name).write_text(txt, encoding='ascii')
    say('JSON written: %s, %s' % (p_run.name, 'msj_%s.json' % name))


def load_out(name):
    p = out_path(name)
    return json.loads(p.read_text(encoding='ascii'))


def checkpoint_path(name, run):
    return out_path('msj_%s_run%d_checkpoint.jsonl' % (name, run))


def checkpoint_append(ctx, name, obj):
    """Append-only checkpoint: a header line, then one JSON line per finished census point, flushed to disk; never
    rewritten; the job's final record supersedes it."""
    with open(checkpoint_path(name, ctx['run']), 'a', encoding='ascii', newline='\n') as fh:
        fh.write(json.dumps(_jsonable(obj), default=E.json_default) + '\n')
        fh.flush()
        os.fsync(fh.fileno())


def checkpoint_load(name, run, key='logk'):
    """(header, [items], note) of the checkpoint of run `run`; a torn last line (a crash while writing it) is dropped
    and noted; any other malformed line or a repeated item aborts."""
    p = checkpoint_path(name, run)
    if not p.exists():
        abort('%s not found: nothing to resume' % p.name, 4)
    lines = p.read_text(encoding='ascii').split('\n')
    recs, note = [], None
    for i, ln in enumerate(lines):
        if not ln.strip():
            continue
        try:
            recs.append(json.loads(ln))
        except ValueError:
            if not any(x.strip() for x in lines[i + 1:]):
                note = 'a torn last line (line %d) was dropped' % (i + 1)
                continue
            abort('%s: line %d is not JSON' % (p.name, i + 1), 4)
    if not recs or not recs[0].get('header'):
        abort('%s has no header line' % p.name, 4)
    seen = set()
    for cp in recs[1:]:
        kk = round(float(cp[key]), 10) if key == 'logk' else cp[key]
        if kk in seen:
            abort('%s: item %s appears twice' % (p.name, kk), 4)
        seen.add(kk)
    return recs[0], recs[1:], note


def resume_check(ctx, hd, expect):
    """A resume (a recorded deviation) needs the checkpoint header to match this job: the fields of `expect`, the
    prefix, EXPECTED_SHA, the mode and the switches."""
    sw = hd.get('dev_switches') or {}
    checks = {k: hd.get(k) == v for k, v in expect.items()}
    checks.update(prefix=hd.get('frozen_prefix_sha256') == ctx['prefix'], expected_sha=hd.get('expected_sha') == EXPECTED_SHA,
                  dry_run=bool(hd.get('dry_run')) == DRY, no_sigma=bool(sw.get('MSJ_NO_SIGMA')) == NO_SIGMA,
                  grid=sw.get('MSJ_GRID') == GRID_ENV)
    bad = [k for k, v in checks.items() if not v]
    if bad:
        abort('the checkpoint does not match this job: %s' % bad, 4)
    return bool((hd.get('source_sha256') or {}) != ctx['source_sha256'])


CONTROL_KEYS = ('K1', 'K2', 'K3', 'K4', 'K5', 'K6', 'K7', 'K8', 'K9', 'K10', 'K11', 'K12', 'K13', 'K14')


def require_controls(ctx):
    """The controls record of the same run number and prefix records every control passing, and was made by the same
    msj_common.py.  A dry run checks the dry controls record the same way."""
    p = out_path('msj_controls_run%d.json' % ctx['run'])
    if not p.exists():
        abort('%s not found: run msj_controls.py --run %d first' % (p.name, ctx['run']), 4)
    rec = json.loads(p.read_text(encoding='ascii'))
    same_src = rec.get('source_sha256', {}).get('msj_common.py') == ctx['source_sha256'].get('msj_common.py')
    each = {k: bool(rec.get('controls', {}).get(k, {}).get('ok') is True) for k in CONTROL_KEYS}
    ok = (rec.get('run') == ctx['run'] and rec.get('frozen_prefix_sha256') == ctx['prefix']
          and rec.get('expected_sha') == EXPECTED_SHA and rec.get('all_ok') is True and all(each.values())
          and same_src and bool(rec.get('dry_run')) == DRY)
    say('control gate (run %d): all_ok %s ; each %s ; same prefix %s ; same msj_common.py %s ; dry flag %s'
        % (ctx['run'], rec.get('all_ok'), each, rec.get('frozen_prefix_sha256') == ctx['prefix'], same_src,
           rec.get('dry_run')))
    if not ok:
        abort('the controls record of run %d does not show every control passing for this prefix and code: the run is '
              'BROKEN (the label is INCONCLUSIVE)' % ctx['run'], 4)
    return rec
