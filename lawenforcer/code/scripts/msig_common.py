"""msig_common.py -- shared code for Test M-Sigma, "Test M with the multiplet its n needs" (a closure test).

Protocol: SR/RESULTS_2026-09-30_testMSigma_mpp_sigma_closure.md.  NOT YET FROZEN: EXPECTED_SHA = 'TO_BE_FROZEN', and
every real run refuses to start until the author has frozen the protocol and set EXPECTED_SHA below.

Every script that imports this module calls startup(name, __file__) first.  It guards the output directory (dry or
real), opens the log (a tee of stdout/stderr; an existing log of the same run number is never overwritten), checks the
frozen prefix (K1), the pinned modules and the pinned input records, prints the sha256 of the script and of this
module, and states the run-time rebindings in force.

IMPORTED CODE (unchanged; sha256 pinned in PINS and checked at start-up)
- pt_engine.py, pl_common.py, jl_common.py, mp_common.py: Test M's engine, as in the map's rule 3.
- pbm_common.py: the (k_tr, n) map's shared code in its run-2 version (the validated fit rule with the pole guard,
  deviation 1 of RESULTS_2026-09-27_planck_boundary_map.md).  Its import has no side effect beyond importing
  mp_common (which imports jl_common, pt_engine and pl_common): no hash check, no output, no file access.  Its
  startup(), save_json() and load_json() (which refer to the map's protocol and to SR/results) are NOT called.
  Used unchanged: guess_state, solve_fixed, kw_of, mkstate, snap, point_record, _valid, fmt, TM, C4_VARS, constants.
  None of the pinned modules' startup() is called (they check other protocols' prefixes).
- COPIED from pbm_common.py (sec. 3b below), verbatim except where marked: _fallback_fit, _scan_roots, fit_nstar and
  _fit_nstar_rule, with
    [range]   the n range as a parameter (the author's item 3: [0.25, 6.0] instead of [0.25, 4.0]);
    [item 2]  option (a) of round 1: a validated but inconsistent root triggers the run-2 scan, whose genuine roots are
              RECORDED (they count through the census rule); the curve keeps the rule's root and continues from it;
    [census]  max_fails of the scan as a parameter;
    [records] point records carry y_t(m_R) and M_s/m_R (point_record_x; records only).
  With n_hi = 4.0 and item 2 off they reproduce pbm_common exactly, apart from the added record fields (K10).
- Copied verbatim from pbm_run.py (which cannot be imported: it calls pbm_common.startup at import): windows(),
  pts_first(), edge(), interp() (marked below), and the loop structures of job_controls/job_curve/job_extra
  (in msig_controls.py and msig_run.py).

RUN-TIME REBINDINGS AND ADDITIONS (this process only; disclosed)
 R1  pl_common's rebinding pt_engine.upper_start -> pl_common.pl_upper_start, in force by importing pl_common (as in
     Test M and the map).
 R2  jl_common.swap_content: run-time replacement of pt_engine.CONTENTS['composite'] by a copy with another scalar list
     and recomputed (b, bab), restored afterwards; pbm_common's solve_fixed and the copied fit rule call it.
 R3  the Sigma threshold wrapper: pt_engine.integrate -> integrate_sigma and pt_engine.down_run -> down_run_sigma.
     - With no threshold member set (the default) both are pure pass-throughs: they call the original functions with
       identical arguments, so every result is bit-identical to the unwrapped engine.
     - With a threshold member set (member_ctx), every integration of pt_engine.ps_rhs -- the upward run Lambda -> k_tr
       in pl_upper_start and the downward PS run k_tr -> matching scale in down_run -- uses the content "swapped content
       + Sigma" above t_Sigma = ln(M_Sigma/GeV) and the swapped content itself (LRT) below it.  If t_Sigma lies inside
       the interval the integration is split there (same integrator and tolerances on both pieces) and the two pieces
       are returned as one JoinedSolution with the interface pt_engine uses (t, y, sol, status).  The couplings are
       continuous at M_Sigma (step approximation; no threshold corrections).
     - M_Sigma is set at the start of each down-run from that down-run's x: absolute (thr = ('abs', M) GeV) or
       relative (thr = ('rel', c): M_Sigma = c exp(x[0]) = c m_R of that evaluation).  A ps_rhs integration outside a
       down-run while a threshold member is set raises (fail-safe).
     - The added content is the member's multiplet (Sigma), a null multiplet (sigma None: identical b and bab above
       and below, only the split happens; K8, K13 in dry runs, the Sigma-removed dry runs), or the real bidoublet X
       (K12).
 R4  content registration: five keys are added to mp_common.CONTENTS (existing keys untouched; checked at start-up):
       'LRT+S'  = SC_LRT + [('15','2','2',1)]    complex Sigma: the central member (a plain content swap)
       'LRT+Sr' = SC_LRT + [('15','2','2',0.5)]  real Sigma: the recorded variant
       'LR0+S', 'LR+S'                            Test M's W10/W11 contents plus the complex Sigma (C4)
       'LRT+X'  = SC_LRT + [('1','2','2',0.5)]   a real bidoublet: K12's plain reference (no Sigma)
     pbm_common.solve_fixed and the copied fit rule then run jl_common.swap_content(mp_common.CONTENTS[key]) unchanged.
 R5  RECORD ONLY: pl_common.run_point -> run_point_rec, which records the last exception of a down-run (the last
     integration error) and the first code-type exception (TypeError, KeyError, AttributeError, NameError, IndexError)
     of the current solve, and re-raises it unchanged.
 R6  RECORD ONLY: mp_common.q_at -> q_at_rec, which records every failed solve (n, k_tr, the solver message and its
     exception type, the last integration error during it, and its code-type exception if any) and re-raises the
     same exception.  A failed solve that carries a code-type exception is a code failure (round 3, point b; rule
     0.2.6): pl_common.solve swallows exceptions raised inside run_point (residual 1e3), so they would otherwise look
     like non-convergence.  By code inspection R5 and R6 record and re-raise
     only (a BaseException passes through untouched); K2 and the dry curve anchors, bit-identical to the map's records
     made without them, confirm that they change no result.
 R7  the damped solve (round 2, finding 3): pl_common.solve_Q -> solve_Q_R7, which calls ld_solve_Q below -- COPIED
     VERBATIM from ld_run.py (sha256 1a2813444a137cd4f5130f3cd85a2d5a66979a31dad9a700c0c7936df82026ed, its lines
     188-210; Test LD's declared deviations D1-D2) -- and records whether the damped branch ran.  ld_solve_Q runs Test
     M's pl_common.solve_Q first; on any failure it iterates Mt_in <- (Mt_in + Mt_new)/2 (up to 80 steps) from the
     original guess.  A fixed point of the damped map is a fixed point of the original one, so the model is unchanged;
     where the original converges the result is bit-identical.  Where Test M's solve failed from the continuation
     state, R7 can change the solution: its damped branch acts on q_at's first (state) attempt, before q_at's fallback
     start (round 3, point e).  mp_common.q_at calls C.solve_Q by attribute, so every solve goes through it.
 No other rebinding is made.

DEVELOPMENT SWITCHES (environment; a real run refuses every one of them)
 MSIG_DRY=1       dry run: output to SR/notes/test_msigma_2026-09-30/dry/ (never SR/results); allowed while
                  EXPECTED_SHA = 'TO_BE_FROZEN'.
 MSIG_NO_SIGMA=1  (dry only) Sigma removed from every member: the central member and the real variant use content LRT,
                  the threshold members a null multiplet.  msig_run.py refuses a dry run without it (blindness).
 MSIG_GRID=a,b,.. (dry only) a subset of the log10 k grid (curve and census).
 BLINDNESS GUARD: in a dry run, any ps_rhs integration inside a Q solve, a fit or a starting-guess gauge fit whose
 content carries a (15,2,2) multiplet raises BlindnessViolation (a BaseException, so no except-clause of the engine
 can swallow it).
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
import pbm_common as P                           # the map's shared code, unchanged (imports M, J, E, C)
M, E, C, J = P.M, P.E, P.C, P.J
import numpy as np
import scipy
from scipy.optimize import brentq

# ----------------------------------------------------------------------------------------------------------------
# 0. paths, pins, switches
# ----------------------------------------------------------------------------------------------------------------
SR = HERE.parent
RESULTS = SR / 'results'
NOTES = SR / "studies/test_msigma_2026-09-30"
DRYDIR = NOTES / 'dry'
PROTO = SR / 'RESULTS_2026-09-30_testMSigma_mpp_sigma_closure.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'f83068f12587da355ed1cbdfaf49b7da329c28182c5b040b22a75c93e719ab0c'                    # set by the author at the freeze (sha256 of the prefix)
PINS = {
    'pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
    'pl_common.py': 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e',
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
    'mp_common.py': '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0',
    'pbm_common.py': '5fd41f32b0da041d764d86a754b832f4b0ab62e1887ad4ecf6c7e5aacaa49ef9',
}
INPUT_PINS = {   # records read by this test (relative to SR)
    'results/pbm_curve_LRT.json': '835588f39b1798a922c7418e7bc9192a5382f1c642f1f1a8a49c9a92c4b34990',  # K7-K12
    'results/pbm_collect.json': '0104b7147f57ffd70111e324aeb96ad75bfc0ece632404090c3945c19fdd87ac',    # K9
    'results/pl_Q_run.json': '5f1a9738e531ed16a2eec46741c393e1cfffdc5736a0e9c981b0aedae1246154',       # content_guess
}
DRY = os.environ.get('MSIG_DRY') == '1'
NO_SIGMA = os.environ.get('MSIG_NO_SIGMA') == '1'
GRID_ENV = os.environ.get('MSIG_GRID')
OUT = DRYDIR if DRY else RESULTS

# ----------------------------------------------------------------------------------------------------------------
# 1. declared numbers (protocol sections 0.4, 1 and 3)
# ----------------------------------------------------------------------------------------------------------------
MH_T, MT_EXP = P.MH_T, P.MT_EXP                 # 125.20, 172.57
BOUND_EXP, DPRIME = P.BOUND_EXP, P.DPRIME       # 0.58 (2 sigma experimental), 0.381 (Test M's declared Delta')
MPLR, MPL = P.MPLR, P.MPL                       # 2.435e18, 1.2209e19
LMPLR = math.log10(MPLR)
LOGK = list(P.LOGK)                              # 15.00, 15.25, ..., 19.50 (19 values)
CAP_LO, CAP_HI = 15.25, 18.25                    # the cap counts unsolved points only in this range (F6)
CAP_POINTS = tuple(round(CAP_LO + 0.25 * i, 2) for i in range(13))
UNSOLVED_CAP = 4                                 # NO TARGET -> INCONCLUSIVE for more than 4 unsolved points (F5, F6)
SM_MPP_MT = 170.9                                # question 5 calibration (S1 sec. A8: 170.83-170.94), context only
N_LO = 0.25                                      # the n range of the fit rule: [N_LO, N_HI] (author's item 3)
N_HI = 6.0                                       # (the map's rule used 4.0: N_HI_MAP)
N_HI_MAP = 4.0
ITEM2 = True                                     # item 2, option (a): record the scan's roots, keep the rule's root
COVERAGE_MIN = 58                                # round 2, finding 2: a census point is explored only if it solved at
                                                 # least 58 of its 116 scan points (50 %) and left no unresolved bracket
NEIGHBOUR_FACTOR = 2.0                           # the neighbour rule's margin: 0.58 + 2 Delta'_kill
ABOVE_TOL = 0.15                                 # round 2, finding 12: "above range" if the top consistent n >= 5.85
RT4PI = math.sqrt(4.0 * math.pi)
TARGETS = ('TARGET', 'TARGET (edge-limited)', 'TARGET (census)')
NOTARGETS = ('NO TARGET (robust)', 'NO TARGET (marginal)')
CENSUS_PARTS = dict(p1=('anchor', 18.25, 18.0, 17.75, 17.5, 17.25, 17.0),      # F3: the anchor and 13 grid points
                    p2=(16.75, 16.5, 16.25, 16.0, 15.75, 15.5, 15.25))

SIGMA_C = ('15', '2', '2', 1)                    # complex Sigma (the model)
SIGMA_R = ('15', '2', '2', 0.5)                  # real Sigma (recorded variant)
SIGMA_X = ('1', '2', '2', 0.5)                   # a real bidoublet: K12's non-Sigma test multiplet
SC_LRT_EXPECTED = [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', 0.5),
                   ('1', '3', '1', 0.5)]
_ORIG_CONTENTS = {k: list(v) for k, v in M.CONTENTS.items()}
REGISTERED = {'LRT+S': M.SC_LRT + [SIGMA_C], 'LRT+Sr': M.SC_LRT + [SIGMA_R],
              'LR0+S': M.SC_LR0 + [SIGMA_C], 'LR+S': M.SC_LR + [SIGMA_C], 'LRT+X': M.SC_LRT + [SIGMA_X]}
BASE_OF = {'LRT+S': 'LRT', 'LRT+Sr': 'LRT', 'LR0+S': 'LR0', 'LR+S': 'LR', 'LRT': 'LRT', 'LR0': 'LR0', 'LR': 'LR',
           'composite': 'composite', 'LRT+X': 'LRT+X'}
for _k, _v in REGISTERED.items():                # R4
    if _k in M.CONTENTS:
        raise RuntimeError('content key %s already present in mp_common.CONTENTS' % _k)
    M.CONTENTS[_k] = list(_v)

MEMBERS = {
    'central': dict(key='central', content='LRT+S', thr=None, sigma=SIGMA_C, labelled=True, census='full',
                    desc='labelled: M_Sigma = m_R (Sigma throughout the PS region, matching scale to k_tr; plain content '
                         'swap LRT+Sigma)'),
    'm1e15': dict(key='m1e15', content='LRT', thr=('abs', 1.0e15), sigma=SIGMA_C, labelled=True, census='full',
                  desc='labelled: M_Sigma = 1e15 GeV (LRT below, LRT+Sigma above)'),
    'm3e15': dict(key='m3e15', content='LRT', thr=('abs', 3.0e15), sigma=SIGMA_C, labelled=True, census='full',
                  desc='labelled: M_Sigma = 3e15 GeV (LRT below, LRT+Sigma above)'),
    'm10': dict(key='m10', content='LRT', thr=('rel', 10.0), sigma=SIGMA_C, labelled=False, census=None,
                desc='recorded (curve only, no census, no label): M_Sigma = 10 m_R (m_R of each evaluation)'),
    'real': dict(key='real', content='LRT+Sr', thr=None, sigma=SIGMA_R, labelled=False, census='two',
                 desc='recorded variant (no label): real Sigma (15,2,2,1/2) at the central threshold'),
}
CONTROL_MEMBERS = {
    'K-pass': dict(key='K-pass', content='LRT', thr=('abs', 1.0e30), sigma=SIGMA_C, labelled=False, census=None,
                   desc='control: the wrapper with M_Sigma = 1e30 GeV, above every scale (must equal content LRT)'),
    'K-null10': dict(key='K-null10', content='LRT', thr=('rel', 10.0), sigma=None, labelled=False, census=None,
                     desc='control: split at 10 m_R with a null multiplet (identical b, bab)'),
    'K-null1e15': dict(key='K-null1e15', content='LRT', thr=('abs', 1.0e15), sigma=None, labelled=False, census=None,
                       desc='control: split at 1e15 GeV with a null multiplet (identical b, bab)'),
}
LABELLED = ('central', 'm1e15', 'm3e15')
HEAVY = ('m1e15', 'm3e15')


def member(key):
    """The member's specification; with MSIG_NO_SIGMA (dry only) Sigma is removed from it."""
    m = dict(MEMBERS[key] if key in MEMBERS else CONTROL_MEMBERS[key])
    if NO_SIGMA:
        m['content'] = BASE_OF[m['content']]
        m['sigma'] = None
        m['desc'] += ' [DRY RUN: Sigma removed]'
    return m


def say(*a):
    print(*a, flush=True)


def hdr(title):
    say('\n' + '=' * 118 + '\n' + title + '\n' + '=' * 118)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


# ----------------------------------------------------------------------------------------------------------------
# 2. R3: the Sigma threshold wrapper
# ----------------------------------------------------------------------------------------------------------------
_ORIG_INTEGRATE = E.integrate
_ORIG_DOWN_RUN = E.down_run
_PS_RHS = E.ps_rhs
T_EPS = 1e-12                                    # a threshold this close to an end of the interval is at that end
_THR = dict(mode=None, value=None, sigma=None, t_sigma=None)
STATS = dict(ps_calls=0, splits=0, hi_only=0, lo_only=0, passthrough=0, down_runs=0, lambda_above_msigma=0,
             failed_solves=0, damped_runs=0, damped_ok=0, code_failed_solves=0, code_errors_recovered=0,
             last_t_sigma=None, last_x0=None)
_GUARD = dict(in_q=0)
_HI_CACHE = {}


class BlindnessViolation(BaseException):
    """A dry run touched a Q solve / fit with a (15,2,2) multiplet in the content (not an Exception on purpose)."""


def is_sigma(s):
    return tuple(s[:3]) == ('15', '2', '2')


def _guard(content):
    if DRY and _GUARD['in_q'] > 0 and any(is_sigma(s) for s in content['scalars']):
        raise BlindnessViolation('BLINDNESS GUARD: a dry-run Q solve/fit/guess would use %s' % content['scalars'])


@contextlib.contextmanager
def q_guard():
    _GUARD['in_q'] += 1
    try:
        yield
    finally:
        _GUARD['in_q'] -= 1


def reset_stats():
    for k in ('ps_calls', 'splits', 'hi_only', 'lo_only', 'passthrough', 'down_runs', 'lambda_above_msigma',
              'failed_solves', 'damped_runs', 'damped_ok', 'code_failed_solves', 'code_errors_recovered'):
        STATS[k] = 0
    STATS['last_t_sigma'] = STATS['last_x0'] = None
    del FAILED[:]
    del DAMPED[:]


def stats_snapshot():
    return {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in STATS.items()}


@contextlib.contextmanager
def member_ctx(m):
    """Set (and afterwards restore) the threshold state of member m: thr None = no threshold (pass-through)."""
    saved = dict(_THR)
    if m.get('thr') is None:
        _THR.update(mode=None, value=None, sigma=None, t_sigma=None)
    else:
        mode, val = m['thr']
        if mode not in ('abs', 'rel'):
            raise ValueError('threshold mode must be abs or rel')
        _THR.update(mode=mode, value=float(val), sigma=m.get('sigma'), t_sigma=None)
    try:
        yield
    finally:
        _THR.clear()
        _THR.update(saved)
        _HI_CACHE.clear()


def threshold_t(x):
    """t_Sigma = ln(M_Sigma/GeV) for unknowns x = (ln m_R, ln(Lambda/m_R), 1/alpha_U), or None without a threshold."""
    if _THR['mode'] == 'abs':
        return math.log(_THR['value'])
    if _THR['mode'] == 'rel':
        return float(x[0]) + math.log(_THR['value'])
    return None


@contextlib.contextmanager
def threshold_at(x):
    saved = _THR['t_sigma']
    _THR['t_sigma'] = threshold_t(x)
    try:
        yield _THR['t_sigma']
    finally:
        _THR['t_sigma'] = saved


def content_hi(lo, sigma):
    """The content above M_Sigma: a copy of the swapped content lo with sigma appended and (b, bab) recomputed by
    pt_engine.ps_gauge_coeffs, exactly as jl_common.swap_content computes them.  sigma None: a null multiplet (copy
    with identical scalars, b and bab)."""
    key = (id(lo), sigma)
    hit = _HI_CACHE.get(key)
    if hit is not None and hit[0] is lo:
        return hit[1]
    hi = dict(lo)
    if sigma is None:
        hi['scalars'] = list(lo['scalars'])
        hi['b'], hi['bab'] = np.array(lo['b'], float), np.array(lo['bab'], float)
    else:
        hi['scalars'] = list(lo['scalars']) + [tuple(sigma)]
        hi['b'], hi['bab'] = E.ps_gauge_coeffs(E.FERMIONS_PS, hi['scalars'])
    _HI_CACHE[key] = (lo, hi)                    # holds lo, so its id cannot be reused while cached
    return hi


class JoinedSolution:
    """Two solve_ivp results of pt_engine.integrate joined at the threshold t_Sigma, with the attributes pt_engine,
    pl_common and mp_common use: t (the first piece's points, then the second's without the repeated junction point),
    y (columns likewise), sol (dense output dispatched by side of t_Sigma; t = t_Sigma goes to the first piece; None if
    dense is False), status, success, message."""

    def __init__(self, s1, s2, dense):
        self.pieces = (s1, s2)
        self.t_sigma = float(s1.t[-1])
        self.down = bool(s1.t[0] > s1.t[-1])
        self.t = np.concatenate([s1.t, s2.t[1:]])
        self.y = np.concatenate([s1.y, s2.y[:, 1:]], axis=1)
        self.status = int(max(s1.status, s2.status))
        self.success = bool(s1.success and s2.success)
        self.message = 'joined at t_Sigma = %.12g: [%s] + [%s]' % (self.t_sigma, s1.message, s2.message)
        self.nfev = int(s1.nfev + s2.nfev)
        self.njev = int(s1.njev + s2.njev)
        self.nlu = int(s1.nlu + s2.nlu)
        self.t_events = None
        self.y_events = None
        self.sol = self._sol if dense else None

    def _first(self, ta):
        return (ta >= self.t_sigma) if self.down else (ta <= self.t_sigma)

    def _sol(self, t):
        s1, s2 = self.pieces
        ta = np.asarray(t, dtype=float)
        if ta.ndim == 0:
            return (s1.sol if bool(self._first(ta)) else s2.sol)(float(ta))
        first = self._first(ta)
        out = np.empty((self.y.shape[0],) + ta.shape)
        if np.any(first):
            out[:, first] = s1.sol(ta[first])
        if np.any(~first):
            out[:, ~first] = s2.sol(ta[~first])
        return out


def integrate_sigma(fun, t0, t1, y0, args=(), dense=False, events=None, rtol=E.RTOL, atol=E.ATOL, max_step=np.inf):
    """R3: replaces pt_engine.integrate (same signature and defaults).  Anything but ps_rhs, or ps_rhs without a
    threshold member, goes to the original unchanged."""
    kw = dict(dense=dense, events=events, rtol=rtol, atol=atol, max_step=max_step)
    if fun is not _PS_RHS:
        return _ORIG_INTEGRATE(fun, t0, t1, y0, args=args, **kw)
    STATS['ps_calls'] += 1
    P0 = args[0]
    if _THR['mode'] is None:
        STATS['passthrough'] += 1
        _guard(P0['content'])
        return _ORIG_INTEGRATE(fun, t0, t1, y0, args=args, **kw)
    ts = _THR['t_sigma']
    if ts is None:
        raise RuntimeError('Sigma threshold wrapper: t_Sigma not set (a ps_rhs integration outside a down-run)')
    lo = P0['content']
    tmin, tmax = min(t0, t1), max(t0, t1)
    if ts >= tmax - T_EPS:                        # the whole interval lies below M_Sigma: the call is unchanged
        STATS['lo_only'] += 1
        _guard(lo)
        return _ORIG_INTEGRATE(fun, t0, t1, y0, args=args, **kw)
    hi = content_hi(lo, _THR['sigma'])
    Phi = dict(P0)
    Phi['content'] = hi
    rest = tuple(args[1:])
    if ts <= tmin + T_EPS:                        # the whole interval lies above M_Sigma
        STATS['hi_only'] += 1
        _guard(hi)
        return _ORIG_INTEGRATE(fun, t0, t1, y0, args=(Phi,) + rest, **kw)
    if events is not None:
        raise RuntimeError('Sigma threshold wrapper: events across the threshold are not supported')
    _guard(lo)
    _guard(hi)
    Pa, Pb = (Phi, P0) if t0 > t1 else (P0, Phi)  # downward: above first; upward: below first
    s1 = _ORIG_INTEGRATE(fun, t0, ts, y0, args=(Pa,) + rest, **kw)
    s2 = _ORIG_INTEGRATE(fun, ts, t1, list(s1.y[:, -1]), args=(Pb,) + rest, **kw)
    STATS['splits'] += 1
    return JoinedSolution(s1, s2, dense)


def down_run_sigma(x, n, cfg, t_end=None, dense=False):
    """R3: replaces pt_engine.down_run; sets t_Sigma from this down-run's x (member set), then runs the original.
    Records (F20) the number of down-runs and of those with Lambda above M_Sigma."""
    if _THR['mode'] is None:
        return _ORIG_DOWN_RUN(x, n, cfg, t_end, dense)
    with threshold_at(x) as ts:
        STATS['last_t_sigma'], STATS['last_x0'] = ts, float(x[0])
        STATS['down_runs'] += 1
        if float(x[0]) + float(x[1]) > ts:
            STATS['lambda_above_msigma'] += 1
        return _ORIG_DOWN_RUN(x, n, cfg, t_end, dense)


E.integrate = integrate_sigma                    # R3, disclosed in the module docstring
E.down_run = down_run_sigma

# ----------------------------------------------------------------------------------------------------------------
# 2b. R5, R6: record-only wrappers (the last integration error of every failed solve; F6)
# ----------------------------------------------------------------------------------------------------------------
_ORIG_RUN_POINT = C.run_point
_ORIG_Q_AT = M.q_at
LAST_ERR = dict(msg=None, code=None)
CODE_ERROR_TYPES = (TypeError, KeyError, AttributeError, NameError, IndexError)     # round 3, point b
CODE_ERROR_NAMES = tuple(t.__name__ for t in CODE_ERROR_TYPES)
FAILED = []
FAILED_CAP = 500


def run_point_rec(u, cfg):
    """R5 (record only): pl_common.run_point; an exception is recorded as the last integration error (and, if it is of a
    code type, as the solve's first code error: round 3, point b) and re-raised."""
    try:
        return _ORIG_RUN_POINT(u, cfg)
    except Exception as ex:
        LAST_ERR['msg'] = ('%s: %s' % (type(ex).__name__, ex))[:240]
        if isinstance(ex, CODE_ERROR_TYPES) and LAST_ERR['code'] is None:
            LAST_ERR['code'] = LAST_ERR['msg']
        raise


def q_at_rec(n, kw, state, fallback):
    """R6 (record only): mp_common.q_at; a failed solve is recorded with its exception type, the last integration error
    seen during it and its code-type exception if any (round 3, point b), and the same exception re-raised.  A
    code-type exception in a solve that nevertheless succeeded (from q_at's fallback start) is counted as recovered."""
    LAST_ERR['msg'] = None
    LAST_ERR['code'] = None
    try:
        s = _ORIG_Q_AT(n, kw, state, fallback)
    except Exception as ex:
        STATS['failed_solves'] += 1
        code = LAST_ERR['code'] or (('%s: %s' % (type(ex).__name__, ex))[:240] if isinstance(ex, CODE_ERROR_TYPES)
                                    else None)
        if code:
            STATS['code_failed_solves'] += 1
        if len(FAILED) < FAILED_CAP:
            FAILED.append(dict(n=float(n), k_tr=float(kw.get('k_tr', float('nan'))), error=str(ex)[:200],
                               error_type=type(ex).__name__, last_integration_error=LAST_ERR['msg'], code_error=code))
        raise
    if LAST_ERR['code']:
        STATS['code_errors_recovered'] += 1
    return s


def is_code_error(msg):
    """Round 3, point b: a recorded exception message 'Type: text' of a code type."""
    return bool(msg) and str(msg).split(':', 1)[0].strip() in CODE_ERROR_NAMES


def code_failures(failed, wrapper=None):
    """Round 3, point b: the failed solves of a record that carry a code-type exception (TypeError, KeyError,
    AttributeError, NameError, IndexError), raised inside run_point and swallowed by pl_common.solve, or raised by the
    solve itself.  Rule 0.2.6 makes them code failures.  A shortfall of the capped list against the wrapper's uncapped
    counter is reported as one more entry."""
    out = []
    for f in (failed or []):
        if f.get('code_error') or f.get('error_type') in CODE_ERROR_NAMES or is_code_error(f.get('last_integration_error')):
            out.append(dict(n=f.get('n'), k_tr=f.get('k_tr'),
                            code_error=f.get('code_error') or f.get('last_integration_error') or f.get('error_type')))
    extra = int((wrapper or {}).get('code_failed_solves') or 0) - len(out)
    if extra > 0:
        out.append(dict(n=None, k_tr=None, code_error='%d more (the uncapped counter)' % extra))
    return out


C.run_point = run_point_rec                      # R5
M.q_at = q_at_rec                                # R6

# ----------------------------------------------------------------------------------------------------------------
# 2c. R7: the damped solve.  ld_solve_Q is COPIED VERBATIM from ld_run.py (sha256
#     1a2813444a137cd4f5130f3cd85a2d5a66979a31dad9a700c0c7936df82026ed, lines 188-210).  ORIG['solveQ'] is Test M's
#     pl_common.solve_Q (captured before the rebinding), and C.solve is pl_common.solve, as in ld_run.py.
# ----------------------------------------------------------------------------------------------------------------
_ORIG_SOLVE_Q = C.solve_Q
ORIG = dict(solveQ=_ORIG_SOLVE_Q)


def ld_solve_Q(cfg, guess, tol_Mt=1e-6, itmax=30, point_fn=None):
    """Runs 2-3 (declared deviation): Test M's pl_common.solve_Q first; if it fails for ANY reason (run 3; run 2
    required the 'self-consistency' message), a damped iteration Mt_in <- (Mt_in + Mt_new)/2 (up to 80 steps) from
    the ORIGINAL guess and M_t. A fixed point of the damped map is a fixed point of the original one."""
    s = ORIG['solveQ'](cfg, guess, tol_Mt=tol_Mt, itmax=itmax, point_fn=point_fn)
    if s['ok']:
        return s
    c = dict(cfg)
    u = np.array(guess, float)
    for it in range(80):
        s2 = C.solve(c, 'Q', u, point_fn=point_fn)
        if not s2['ok']:
            s2['Mt_iterations'] = 'damped %d' % it
            return s2
        Mt_new = s2['point']['Mt']
        if abs(Mt_new - c['Mt_in']) < tol_Mt:
            s2['Mt_iterations'] = 'damped %d' % it
            return s2
        c = dict(c); c['Mt_in'] = 0.5 * (c['Mt_in'] + Mt_new)
        u = s2['u']
    s2['ok'] = False
    s2['message'] = 'M_t self-consistency not reached (damped)'
    return s2


# (end of the verbatim copy)


DAMPED = []                                      # per solve: every run of the damped branch (n, k_tr, outcome)
DAMPED_CAP = 500


def solve_Q_R7(cfg, guess, tol_Mt=1e-6, itmax=30, point_fn=None):
    """R7: ld_solve_Q, recording per solve whether its damped branch ran (and whether it converged there)."""
    s = ld_solve_Q(cfg, guess, tol_Mt=tol_Mt, itmax=itmax, point_fn=point_fn)
    mi = s.get('Mt_iterations')
    if (isinstance(mi, str) and mi.startswith('damped')) or str(s.get('message', '')).endswith('(damped)'):
        STATS['damped_runs'] += 1
        if s.get('ok'):
            STATS['damped_ok'] += 1
        if len(DAMPED) < DAMPED_CAP:
            DAMPED.append(dict(n=cfg.get('n_target'), k_tr=cfg.get('k_tr'), ok=bool(s.get('ok')),
                               iterations=mi if isinstance(mi, str) else 'damped 80 (not reached)',
                               message=str(s.get('message', ''))[:120]))
    return s


C.solve_Q = solve_Q_R7                           # R7


def rebinding_status():
    return dict(upper_start_is_pl_upper_start=bool(E.upper_start is C.pl_upper_start),
                integrate_is_integrate_sigma=bool(E.integrate is integrate_sigma),
                down_run_is_down_run_sigma=bool(E.down_run is down_run_sigma),
                run_point_is_record_only=bool(C.run_point is run_point_rec),
                q_at_is_record_only=bool(M.q_at is q_at_rec),
                solve_Q_is_damped_R7=bool(C.solve_Q is solve_Q_R7 and ORIG['solveQ'] is _ORIG_SOLVE_Q),
                ps_rhs_is_original=bool(E.ps_rhs is _PS_RHS),
                original_contents_unchanged=bool(all(list(M.CONTENTS[k]) == v for k, v in _ORIG_CONTENTS.items())),
                SC_LRT_as_declared=bool(list(M.SC_LRT) == SC_LRT_EXPECTED and list(M.CONTENTS['LRT']) == SC_LRT_EXPECTED),
                registered={k: [list(s) for s in M.CONTENTS[k]] for k in REGISTERED})


# ----------------------------------------------------------------------------------------------------------------
# 3. the solve at a point and the fit, per member
# ----------------------------------------------------------------------------------------------------------------
def guess_for(m, log=None):
    """pbm_common.guess_state(content) (Test M's content_guess: the engine gauge fit with that content, Yukawas from
    the sibling) with the member's threshold in force."""
    with member_ctx(m), q_guard():
        return P.guess_state(m['content'], log or say)


def start_guess(m, log=None):
    """Protocol sec. 1.1: the member's starting guess; if its gauge fit fails, the LRT content_guess (Test M's), recorded.
    Returns (guess, note)."""
    log = log or say
    try:
        return guess_for(m, log), 'content_guess of the member (content %s, threshold %s)' % (m['content'], m.get('thr'))
    except Exception as ex:
        base = dict(m, content=BASE_OF[m['content']], thr=None, sigma=None)
        err = ('%s: %s' % (type(ex).__name__, ex))[:200]
        log('  content_guess failed for member %s (%s); fallback: the content_guess of %s without Sigma (sec. 1.1)'
            % (m['key'], err, base['content']))
        return guess_for(base, log), 'fallback: content_guess of %s (the member\'s failed: %s)' % (base['content'], err)


def solve_point(m, k, n, start, fallback, extra=None):
    reset_stats()
    t0 = time.time()
    with member_ctx(m), q_guard():
        rec, sn = P.solve_fixed(m['content'], k, n, start, fallback, extra)
    rec['wrapper'] = stats_snapshot()
    rec['failed_solves'] = list(FAILED)
    rec['damped_solves'] = list(DAMPED)
    rec['wall_s'] = round(time.time() - t0, 1)
    return rec, sn


def fit_point(m, k, start, fallback, n0, log=None, extra=None):
    """The fit rule of sec. 3b (the map's validated rule of run 2 with the n range [0.25, 6.0] and item 2, option (a))
    inside the member's context.  An exception that escapes the rule is a CODE FAILURE (F7): it is recorded with
    method 'exception' and status 'exception', which makes the member INCONCLUSIVE unless repaired as a deviation."""
    reset_stats()
    t0 = time.time()
    try:
        with member_ctx(m), q_guard():
            rec, sn = fit_nstar(m['content'], k, start, fallback, n0, log or say, extra)
    except Exception as ex:
        rec, sn = dict(logk=math.log10(k), error='exception: %s' % str(ex)[:300], traceback=traceback.format_exc()[-3000:],
                       fit=dict(method='exception', n_grid_solved=0), seconds=round(time.time() - t0, 1)), None
    rec['wrapper'] = stats_snapshot()
    rec['failed_solves'] = list(FAILED)
    rec['damped_solves'] = list(DAMPED)
    rec['wall_s'] = round(time.time() - t0, 1)     # the whole fit: rule, validation and (if needed) the scan
    return rec, sn


def pert_of(pt):
    """Round 2, finding 5: the perturbativity maxima of a solved point, per coupling. The PS maxima of y_t, y_nu and f
    are sampled as pt_engine.diagnostics samples them (600 points per segment, mu < k_tr for Planck quartics); the
    quartic and SM maxima are the diagnostics' own."""
    tr, d = pt['tr'], pt['diag']
    mx = dict(yt=0.0, ynu=0.0, f=0.0)
    for (seg, hs, hn) in tr.segments:
        tt = np.linspace(seg.t[0], seg.t[-1], 600)
        tt = tt[tt < tr.t_start - 1e-9] if pt['cfg'].get('quartics') == 'planck' else tt
        if tt.size == 0:
            continue
        Y = np.asarray(seg.sol(tt))
        for key, i in (('yt', 3), ('ynu', 4), ('f', 5)):
            mx[key] = max(mx[key], float(np.nanmax(np.abs(Y[i]))))
    return dict(PS_max_yt=mx['yt'], PS_max_ynu=mx['ynu'], PS_max_f=mx['f'],
                PS_max_abs_lambda=float(d['PS_max_abs_lambda']), SM_max_abs_lambda=float(d['SM_max_abs_lambda']),
                SM_max_yt=float(d['SM_max_yt']))


def failing_of(cons):
    """The failing consistency conditions (a)-(d) of a point record's consistency dict."""
    return [c for c in ('a', 'b', 'c', 'd') if cons is not None and not cons.get(c, True)]


def f_only_of(q):
    """Round 2, finding 5: a genuine root fails only through f (the Majorana stand-in's coupling) if it fails (a)
    and/or (b), (c) and (d) hold, and a failure of (b) comes with f(k_tr) >= sqrt(4 pi) and every other coupling
    perturbative.  (A root that solved fails (a) only through f's range.)"""
    fl = q.get('failing') or []
    if not fl or not set(fl) <= {'a', 'b'}:
        return False
    if 'b' in fl:
        p = q.get('pert') or {}
        if q.get('f_ktr') is None or not q['f_ktr'] >= RT4PI:
            return False
        for key, lim in (('PS_max_yt', RT4PI), ('PS_max_ynu', RT4PI), ('PS_max_abs_lambda', 4 * math.pi),
                         ('SM_max_abs_lambda', 4 * math.pi), ('SM_max_yt', RT4PI)):
            if p.get(key) is None or not p[key] < lim:
                return False
    return True


def point_record_x(s, kw):
    """pbm_common.point_record plus records (F4, F11, round 2 finding 5): y_t at m_R, M_s/m_R (the diagnostics'
    spectrum), and the per-coupling perturbativity maxima."""
    pr = P.point_record(s, kw)
    pt = s['point']
    try:
        pr['y_t_mR'] = float(pt['y_mR'][3])
    except Exception:
        pr['y_t_mR'] = None
    try:
        ms = float(pt['diag']['spectrum']['M_s'])
        pr['Ms_over_mR'] = (ms / float(pt['mR'])) if ms == ms else None
    except Exception:
        pr['Ms_over_mR'] = None
    try:
        pr['pert'] = pert_of(pt)
    except Exception:
        pr['pert'] = None
    return pr


def clebsch_x(n, yt=None):
    """F4: the (15,2,2) admixture r on the small Clebsch branch of n = ((1 - 3r)/(1 + r))^2, r = (1 - sqrt n)/(3 + sqrt n);
    r^2; the truncation indicator 45 r^2 (the dropped Sigma-Yukawa loops relative to Phi's at theta = 45 deg,
    C2(4) (2 sqrt6)^2 r^2 cot^2 theta); and Y15(theta = 45 deg) = 2 sqrt6 |r| y_t(m_R)."""
    s = math.sqrt(max(float(n), 0.0))
    r = (1.0 - s) / (3.0 + s)
    return dict(r_small=r, r2=r * r, r2x45=45.0 * r * r,
                Y15_45=(2.0 * math.sqrt(6.0) * abs(r) * float(yt)) if yt is not None else None)


def top_consistent(grid):
    """Round 2, finding 12: the highest solved consistent scan point (n, M_h) and whether no scan point above it
    solved.  grid rows: (n, h, lam_s, consistent, error) as in pbm_common's scan record."""
    rows = [g for g in (grid or []) if g[4] is None and g[1] is not None]
    cons = [g for g in rows if g[3]]
    if not cons:
        return None
    top = max(cons, key=lambda g: g[0])
    return dict(n=float(top[0]), Mh=float(top[1]) + MH_T, none_solved_above=not any(g[0] > top[0] for g in rows))


def scan_above_range(grid, n_hi=N_HI):
    """F12 as revised in round 2 (finding 12): the highest solved consistent scan point lies within 0.15 of n_hi, its
    M_h is still above 125.20 GeV, and every scan point above it failed (none solved)."""
    t = top_consistent(grid)
    return bool(t and t['n'] >= n_hi - ABOVE_TOL - 1e-9 and t['Mh'] > MH_T and t['none_solved_above'])


def coverage_of(scan):
    """Round 2, finding 2: the coverage of a census scan.  Unsolved n-intervals are the runs of consecutive failed scan
    points.  An unresolved bracket is a root located but not refined: an unsolved run whose solved neighbours have
    opposite signs of M_h - 125.20 and the same sign of lambda_s, a genuine bracket whose brentq failed, or one rejected
    as not valid (round 3, point a).  A census point is explored iff it solved at least COVERAGE_MIN (58) of its scan
    points and left no unresolved bracket.
    Census grid rows: (n, M_h, M_t, lam_s, consistent, error)."""
    rows = sorted((scan or {}).get('grid') or [], key=lambda g: g[0])
    nsol = int((scan or {}).get('n_grid_solved') or 0)
    runs, i = [], 0
    while i < len(rows):
        if rows[i][5] is not None:
            j = i
            while j + 1 < len(rows) and rows[j + 1][5] is not None:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    intervals, unresolved = [], []
    for (i, j) in runs:
        intervals.append([float(rows[i][0]), float(rows[j][0])])
        if i > 0 and j + 1 < len(rows):
            lo, hi = rows[i - 1], rows[j + 1]
            if lo[5] is None and hi[5] is None and lo[1] is not None and hi[1] is not None:
                if (lo[1] - MH_T) * (hi[1] - MH_T) <= 0 and np.sign(lo[3]) == np.sign(hi[3]):
                    unresolved.append(dict(kind='unsolved stretch', n=[float(lo[0]), float(hi[0])]))
    for rj in (scan or {}).get('rejected') or []:
        if str(rj.get('reason', '')).startswith('brentq failed'):
            unresolved.append(dict(kind='bracket not refined', n=rj.get('bracket')))
        elif str(rj.get('reason', '')).startswith('not valid'):                 # round 3, point a
            unresolved.append(dict(kind='bracket not valid', n=rj.get('bracket')))
    return dict(n_solved=nsol, n_grid=len(rows) or (scan or {}).get('n_grid'), unsolved_intervals=intervals,
                unresolved_brackets=unresolved, explored=bool(nsol >= COVERAGE_MIN and not unresolved))


def closest_consistent_Mh(grid):
    """F10: (|M_h - 125.20|, n) of the consistent solved scan point closest to the target, or None."""
    rows = [g for g in (grid or []) if g[4] is None and g[1] is not None and g[3]]
    if not rows:
        return None
    g = min(rows, key=lambda g: abs(g[1]))
    return abs(g[1]), g[0]


def status_of(r):
    """Protocol sec. 1.3: 'fit'; 'no fit' / 'no fit (above range)'; 'unsolved' (no point of the rule's scan was solved);
    'exception' (a code failure, F7)."""
    if r is None:
        return 'not run'
    if 'error' not in r:
        return 'fit'
    f = r.get('fit') or {}
    if f.get('method') == 'exception':
        return 'exception'
    ns = f.get('n_grid_solved')
    if ns is None or ns == 0:
        return 'unsolved'
    return 'no fit (above range)' if scan_above_range(f.get('grid')) else 'no fit'


def annotate(m, rec):
    """Status; for a fit, r(n*), r^2, 45 r^2, Y15(45 deg) and M_Sigma at the solution and its position; for a no-fit
    point the largest and the closest consistent M_h of its scan; the item-2 outcome (records only)."""
    rec['status'] = status_of(rec)
    if 'item2' in rec:
        rec['item2_kept'] = rec['item2'].get('kept')
    if rec['status'] == 'fit':
        rec['clebsch'] = clebsch_x(rec['n'], rec.get('y_t_mR'))
        mR, lam = float(rec['mR']), float(rec['Lambda'])
        if m.get('thr') is None:
            ms, where = mR, 'm_R (matching scale)'
        elif m['thr'][0] == 'rel':
            ms, where = m['thr'][1] * mR, '%g m_R' % m['thr'][1]
        else:
            ms, where = m['thr'][1], '%g GeV' % m['thr'][1]
        rec['M_Sigma'] = dict(GeV=ms, defined_as=where, above_Lambda=bool(ms > lam),
                              below_k_tr=bool(ms < 10.0 ** rec['logk']), multiplet=m.get('sigma'))
    elif rec['status'].startswith('no fit'):
        rec['max_consistent_Mh_scan'] = rec.get('fit', {}).get('max_Mh_consistent_grid')
        rec['closest_consistent_Mh_scan'] = closest_consistent_Mh(rec.get('fit', {}).get('grid'))
    return rec


# ----------------------------------------------------------------------------------------------------------------
# 3b. The fit rule: VERBATIM COPIES of pbm_common.py (sha256 5fd41f32..., the map's run 2) _fallback_fit (its lines
#     151-190), _scan_roots (193-223), fit_nstar (244-293) and _fit_nstar_rule (296-339), changed ONLY where marked:
#     [range]   the n range is a parameter n_hi (pbm_common: 4.0) in the three places the rule uses it -- the secant
#               clamp, Test M's fallback grid 0.25, 0.50, ..., n_hi, and the run-2 scan grid 0.25, 0.30, ..., n_hi --
#               the author's item 3 (default N_HI = 6.0);
#     [item 2]  option (a) of round 1: if the rule returns a validated root that is inconsistent, the run-2 scan is
#               applied anyway and its genuine roots are RECORDED (rec['item2']; they count through the census rule);
#               the curve keeps the rule's root, and the returned snapshot (the continuation) is the rule root's;
#     [census]  _scan_roots takes max_fails (pbm_common: 3); the census uses None (every scan point attempted);
#     [records] point_record_x in place of point_record (adds y_t(m_R) and M_s/m_R to the records only).
#     pbm_common's helpers kw_of, mkstate, snap and _valid are used unchanged (P.*).
#     With n_hi = 4.0 and prefer_consistent = False these copies reproduce pbm_common's functions exactly, apart from
#     the added record fields (control K10).
# ----------------------------------------------------------------------------------------------------------------
def _fallback_fit(kw, state, fb, log, n_hi=N_HI):
    """Test M's rule (bracket (1.30, 1.65) widened by 0.15 up to six times, then the grid 0.25, ..., n_hi, brentq
    xtol 1e-6) with the caller's continuation state."""
    cache = {}

    def hh(n):
        n = float(n)
        if n not in cache:
            cache[n] = M.q_at(n, kw, state, fb)['point']['Mh'] - MH_T
        return cache[n]
    br = None
    a, b = 1.30, 1.65
    try:
        ha, hb = hh(a), hh(b)
        k = 0
        while ha * hb > 0 and k < 6:
            a, b = a - 0.15, b + 0.15
            ha, hb = hh(a), hh(b)
            k += 1
        if ha * hb <= 0:
            br = (a, b)
    except Exception as ex:
        log('    fallback: bracket search failed (%s); trying the grid' % ex)
    if br is None:
        vals = []
        for n in [0.25 * k for k in range(1, int(round(n_hi / 0.25)) + 1)]:      # [range] pbm_common: range(1, 17)
            try:
                vals.append((n, hh(n)))
            except Exception:
                vals.append((n, float('nan')))
        fin = [(n, v) for (n, v) in vals if np.isfinite(v)]
        for (n1, v1), (n2, v2) in zip(fin[:-1], fin[1:]):
            if v1 * v2 <= 0:
                br = (n1, n2)
                break
        if br is None:
            return None, None, dict(method='fallback', error='no n* in [0.25, %.1f]' % n_hi, grid=vals)   # [range]
    nstar = brentq(hh, br[0], br[1], xtol=1e-6)
    s = M.q_at(nstar, kw, state, fb)
    return nstar, s, dict(method='fallback', bracket=list(br))


def _scan_roots(kw, state0, fb, n0, log, step=0.05, lo=0.25, hi=N_HI, max_fails=3):
    """Run-2 completion of the fit rule (a disclosed deviation). Grid scan of h(n) = M_h - 125.20 with continuation,
    outward from n0 in both directions; a genuine bracket is a pair of adjacent solved grid points with a sign change
    of h and the same sign of lambda_s at the removal scale, i.e. not straddling the pole of the Schur complement.
    [range] hi (pbm_common: 4.0); [census] max_fails (pbm_common: 3; None = never stop a direction)."""
    grid = [round(lo + step * i, 4) for i in range(int(round((hi - lo) / step)) + 1)]
    i0 = min(range(len(grid)), key=lambda i: abs(grid[i] - n0))
    rows = {}
    for seq in (grid[i0:], grid[:i0][::-1]):
        st = dict(u=np.array(state0['u'], float), Mt=float(state0['Mt']), s=None)
        fails = 0
        for n in seq:
            try:
                s = M.q_at(n, kw, st, fb)
                cons = M.consistency(s, kw)
                rows[n] = dict(h=float(s['point']['Mh'] - MH_T), Mt=float(s['point']['Mt']),
                               lam_s=float(cons['lam_s_removal']), consistent=bool(cons['consistent']), snap=P.snap(st))
                fails = 0
            except Exception as ex:
                rows[n] = dict(error=str(ex)[:120])
                fails += 1
                if max_fails is not None and fails >= max_fails:                 # [census] pbm_common: fails >= 3
                    break
    ns = sorted(n for n in rows if 'error' not in rows[n])
    brackets = []
    for a, b in zip(ns[:-1], ns[1:]):
        ra, rb = rows[a], rows[b]
        if b - a > 1.01 * step:
            continue
        if ra['h'] * rb['h'] <= 0 and np.sign(ra['lam_s']) == np.sign(rb['lam_s']):
            brackets.append((a, b))
    return rows, brackets


def root_summary(r):
    """[item 2] the record kept of a genuine scan root (its n, masses, consistency and the records of F4/F11 and of
    round 2's finding 5)."""
    pr = r['rec']
    return dict(n=r['n'], Mh=pr['Mh'], Mt=pr['Mt'], consistent=bool(pr['consistent']),
                lam_s_removal=pr['consistency']['lam_s_removal'], y_t_mR=pr.get('y_t_mR'),
                Ms_over_mR=pr.get('Ms_over_mR'), failing=failing_of(pr['consistency']),
                f_ktr=pr['consistency'].get('f_ktr'), f_mR=pr['consistency'].get('f_defined'), pert=pr.get('pert'),
                **clebsch_x(r['n'], pr.get('y_t_mR')))


def fit_nstar(content, k, start, fallback, n0, log=say, extra=None, n_hi=N_HI, prefer_consistent=ITEM2):
    """n* with M_h(n*) = 125.20 GeV at k_tr = k. Returns (record, snapshot); record has 'error' on failure.
    Run 2: the result of Test M's rule is validated (a fit has M_h(n*) = 125.20); if it is not a fit (brentq converged
    to the pole of the Schur complement), the grid scan of _scan_roots finds the genuine roots. A consistent root is
    preferred; among equals, the one nearest n0.
    [item 2] A validated root that is inconsistent also triggers the scan; its genuine roots are recorded, and the
    rule's root is kept (option (a))."""
    rec, sn = _fit_nstar_rule(content, k, start, fallback, n0, log, extra, n_hi)
    item2 = None
    if 'error' not in rec and abs(rec['Mh'] - MH_T) < 1e-3:
        if not (prefer_consistent and not rec['consistent']):                  # [item 2]
            return rec, sn
        item2 = dict(rec=rec, snap=sn)                                          # [item 2]
    if item2 is None:
        bad = None if 'error' in rec else dict(n=rec['n'], Mh=rec['Mh'], lam_s=rec['consistency']['lam_s_removal'])
        log('    log10 k = %.4f: the fit rule returned %s; scanning for genuine roots'
            % (math.log10(k), 'no fit' if bad is None else 'n = %.6f with M_h = %.4f (not a fit)' % (bad['n'], bad['Mh'])))
    else:                                                                       # [item 2]
        bad = dict(n=rec['n'], Mh=rec['Mh'], Mt=rec['Mt'], lam_s=rec['consistency']['lam_s_removal'], validated=True,
                   consistent=False, consistency=rec['consistency'])
        log('    log10 k = %.4f: the fit rule returned a validated but INCONSISTENT root n = %.6f (M_t = %.4f); scanning '
            'to record the genuine roots (item 2; the curve keeps the rule\'s root)' % (math.log10(k), rec['n'], rec['Mt']))
    kw = P.kw_of(k, extra)
    t0 = time.time()
    with J.swap_content(M.CONTENTS[content]):
        fb = (np.array(fallback['u'], float), fallback['Mt'])
        rows, brackets = _scan_roots(kw, start, fb, n0, log, hi=n_hi)          # [range]
        roots = []
        for (a, b) in brackets:
            st = P.mkstate(rows[a]['snap'])

            def hh(n):
                return M.q_at(n, kw, st, fb)['point']['Mh'] - MH_T
            try:
                r = brentq(hh, a, b, xtol=1e-7)
                ok, s = P._valid(kw, st, fb, r)
            except Exception as ex:
                log('    bracket (%.2f, %.2f): brentq failed (%s)' % (a, b, ex))
                continue
            if ok:
                pr = point_record_x(s, kw)                                      # [records]
                roots.append(dict(n=float(r), rec=pr, snap=P.snap(st)))
                log('    genuine root n = %.6f: M_h = %.4f, M_t = %.4f, lam_s(rm) = %+.4f, consistent %s'
                    % (r, pr['Mh'], pr['Mt'], pr['consistency']['lam_s_removal'], pr['consistent']))
        cons_rows = [(n, v) for n, v in rows.items() if 'error' not in v and v['consistent']]
        maxMh = max((v['h'] + MH_T for n, v in cons_rows), default=float('nan'))
        scan_info = dict(method='scan', rule_result=bad, brackets=brackets, n_roots=len(roots),
                         max_Mh_consistent_grid=maxMh, n_grid_solved=sum(1 for v in rows.values() if 'error' not in v),
                         grid=[(n, v.get('h'), v.get('lam_s'), v.get('consistent'), v.get('error')) for n, v in
                               sorted(rows.items())], seconds=round(time.time() - t0, 1))
        if item2 is not None:                                                   # [item 2] record; keep the rule's root
            rec = dict(item2['rec'])
            rec['item2'] = dict(kept='rule root (inconsistent)', rule_root=bad,
                                scan=dict(scan_info, roots=[root_summary(r) for r in roots]))
            log('    item 2: %d genuine roots recorded (%d consistent); the curve keeps the rule\'s root and continues '
                'from it' % (len(roots), sum(1 for r in roots if r['rec']['consistent'])))
            return rec, item2['snap']
        if not roots:
            log('    no genuine root; max M_h over consistent grid points = %.4f GeV' % maxMh)
            return dict(logk=math.log10(k), error='no genuine root (max consistent M_h on the grid %.3f GeV)' % maxMh,
                        fit=scan_info), None
        roots.sort(key=lambda r: (not r['rec']['consistent'], abs(r['n'] - n0)))
        best = roots[0]
        rec = dict(best['rec'])
        rec.update(logk=math.log10(k), n=best['n'], fit=dict(scan_info, other_roots=[
            dict(n=r['n'], Mt=r['rec']['Mt'], consistent=r['rec']['consistent']) for r in roots[1:]]),
            seconds=round(time.time() - t0, 1))
        return rec, best['snap']


def _fit_nstar_rule(content, k, start, fallback, n0, log=say, extra=None, n_hi=N_HI):
    """The frozen rule of protocol 0.3 (run 1's fit_nstar, unchanged). [range] the secant clamp and the fallback grid."""
    kw = P.kw_of(k, extra)
    t0 = time.time()
    with J.swap_content(M.CONTENTS[content]):
        state = P.mkstate(start)
        fb = (np.array(fallback['u'], float), fallback['Mt'])
        res = None
        try:
            na = float(n0)
            sa = M.q_at(na, kw, state, fb); fa = sa['point']['Mh'] - MH_T
            if abs(fa) < 1e-4:
                res = (na, sa, dict(method='secant', iterations=0))
            else:
                nb = na - 0.02
                sb = M.q_at(nb, kw, state, fb); fb_ = sb['point']['Mh'] - MH_T
                it = 0
                while res is None and it < 30:
                    if abs(fb_) < 1e-4:
                        res = (nb, sb, dict(method='secant', iterations=it + 1))
                        break
                    if fb_ == fa:
                        break
                    nc = nb - fb_ * (nb - na) / (fb_ - fa)
                    nc = min(max(nc, 0.25), n_hi)                               # [range] pbm_common: 4.0
                    sc = M.q_at(nc, kw, state, fb); fc = sc['point']['Mh'] - MH_T
                    na, fa, nb, fb_, sb = nb, fb_, nc, fc, sc
                    it += 1
        except Exception as ex:
            log('    secant failed at log10 k = %.4f (%s); Test M fallback rule' % (math.log10(k), ex))
            res = None
        if res is None:
            try:
                nstar, s, info = _fallback_fit(kw, state, fb, log, n_hi)        # [range]
            except Exception as ex:
                return dict(logk=math.log10(k), error='fallback failed: %s' % ex), None
            if nstar is None:
                return dict(logk=math.log10(k), error=info['error'], grid=info.get('grid')), None
            res = (nstar, s, info)
        nstar, s, info = res
        rec = point_record_x(s, kw)                                             # [records]
        rec.update(logk=math.log10(k), n=float(nstar), fit=info, seconds=round(time.time() - t0, 1),
                   Mt_iterations=s.get('Mt_iterations'))
        return rec, P.snap(state)


# (end of the copies)


# ----------------------------------------------------------------------------------------------------------------
# 3c. the census (protocol sec. 1.5)
# ----------------------------------------------------------------------------------------------------------------
def census_scan(m, k, start, fallback, n0, log=None, n_hi=N_HI):
    """The census at one point: the run-2 scan over [0.25, n_hi] with every scan point attempted (max_fails None), then
    every bracket refined and validated exactly as in the fit rule; every genuine root recorded (n, M_h, M_t,
    consistency, lambda_s at removal, M_s/m_R, r, r^2, 45 r^2, Y15(45 deg)), and the rejected brackets too."""
    log = log or say
    reset_stats()
    t0 = time.time()
    kw = P.kw_of(k)
    roots, rejected = [], []
    with member_ctx(m), q_guard():
        with J.swap_content(M.CONTENTS[m['content']]):
            fb = (np.array(fallback['u'], float), fallback['Mt'])
            rows, brackets = _scan_roots(kw, start, fb, n0, log, hi=n_hi, max_fails=None)
            for (a, b) in brackets:
                st = P.mkstate(rows[a]['snap'])

                def hh(n):
                    return M.q_at(n, kw, st, fb)['point']['Mh'] - MH_T
                try:
                    r = brentq(hh, a, b, xtol=1e-7)
                    ok, s = P._valid(kw, st, fb, r)
                except Exception as ex:
                    rejected.append(dict(bracket=[a, b], reason='brentq failed: %s' % str(ex)[:160]))
                    continue
                if not ok:
                    rejected.append(dict(bracket=[a, b], n=float(r), reason='not valid (|M_h - 125.20| or continuity)'))
                    continue
                pr = point_record_x(s, kw)
                roots.append(dict(n=float(r), Mh=pr['Mh'], Mt=pr['Mt'], consistent=pr['consistent'],
                                  lam_s_removal=pr['consistency']['lam_s_removal'], consistency=pr['consistency'],
                                  mR=pr['mR'], Lambda=pr['Lambda'], y_t_mR=pr.get('y_t_mR'),
                                  Ms_over_mR=pr.get('Ms_over_mR'), failing=failing_of(pr['consistency']),
                                  f_ktr=pr['consistency'].get('f_ktr'), f_mR=pr['consistency'].get('f_defined'),
                                  pert=pr.get('pert'), bracket=[a, b], **clebsch_x(r, pr.get('y_t_mR'))))
                log('    census root n = %.6f: M_h = %.4f, M_t = %.4f, lam_s(rm) = %+.4f, M_s/m_R = %s, consistent %s, '
                    '45 r^2 = %.3f' % (r, pr['Mh'], pr['Mt'], pr['consistency']['lam_s_removal'],
                                       ('%.3f' % pr['Ms_over_mR']) if pr.get('Ms_over_mR') is not None else '-',
                                       pr['consistent'], roots[-1]['r2x45']))
    cons_rows = [v for v in rows.values() if 'error' not in v and v['consistent']]
    grid5 = [(n, v.get('h'), v.get('lam_s'), v.get('consistent'), v.get('error')) for n, v in sorted(rows.items())]
    out = dict(logk=math.log10(k), n0=float(n0), n_range=[N_LO, n_hi], roots=roots, rejected=rejected,
               brackets=[list(b) for b in brackets], n_grid=len(rows),
               n_grid_solved=sum(1 for v in rows.values() if 'error' not in v),
               max_Mh_consistent_grid=max((v['h'] + MH_T for v in cons_rows), default=float('nan')),
               above_range=scan_above_range(grid5, n_hi), top_consistent=top_consistent(grid5),
               grid=[(n, (v['h'] + MH_T) if 'error' not in v else None, v.get('Mt'), v.get('lam_s'), v.get('consistent'),
                      v.get('error')) for n, v in sorted(rows.items())],
               failed_solves=list(FAILED), damped_solves=list(DAMPED), wrapper=stats_snapshot(),
               wall_s=round(time.time() - t0, 1))
    out['coverage'] = coverage_of(out)
    return out


def entry_of(cur, logk):
    """The curve's record at log10 k (the anchor for Mbar_Pl)."""
    if abs(logk - LMPLR) < 1e-9:
        return cur['anchor']
    return cur['points'].get('%.2f' % logk)


def scan_grids(r):
    """The scan grids recorded at a curve point: the rule's run-2 scan and item 2's scan."""
    out = []
    f = (r or {}).get('fit') or {}
    if f.get('grid'):
        out.append(f['grid'])
    it = ((r or {}).get('item2') or {}).get('scan') or {}
    if it.get('grid'):
        out.append(it['grid'])
    return out


def census_plan(key, cur, part):
    """F3: the census points of a member and part: 'full' members (the labelled ones) at the anchor and at the 13 grid
    points 15.25-18.25, split into parts p1 (the anchor, 18.25-17.00) and p2 (16.75-15.25), or 'all'; the real
    variant ('two') at the anchor and at its second point (F10).  Returns [(label, log10 k)]."""
    kind = MEMBERS[key]['census']
    if kind == 'full':
        if part == 'all':
            pts = CENSUS_PARTS['p1'] + CENSUS_PARTS['p2']
        elif part in CENSUS_PARTS:
            pts = CENSUS_PARTS[part]
        else:
            raise SystemExit('census part must be p1, p2 or all')
        plan = [('anchor (Mbar_Pl)', LMPLR) if p == 'anchor' else ('grid point', float(p)) for p in pts]
        if GRID_ENV:                                   # dry subsets only
            sub = set(grid())
            plan = [q for q in plan if q[0].startswith('anchor') or round(q[1], 2) in sub]
        return plan
    if kind == 'two':
        if part != 'all':
            raise SystemExit('the real variant has one census part: all')
        return [('anchor (Mbar_Pl)', LMPLR)] + second_census_point(cur)
    raise SystemExit('member %s has no census (a recorded member: curve only)' % key)


def second_census_point(cur):
    """The real variant's second census point: the consistent grid point with the least |M_t - 172.57|; if there is
    none, the grid point whose consistent scan points come closest to M_h = 125.20 GeV (F10)."""
    items = sorted(((float(k), r) for k, r in cur['points'].items()), key=lambda t: t[0])
    cons = [(lk, r) for lk, r in items if status_of(r) == 'fit' and r.get('consistent')]
    if cons:
        lk, r = min(cons, key=lambda t: abs(t[1]['Mt'] - MT_EXP))
        return [('closest approach (consistent; least |M_t - 172.57| = %.4f GeV)' % abs(r['Mt'] - MT_EXP), lk)]
    best = None
    for lk, r in items:
        for g in scan_grids(r):
            c = closest_consistent_Mh(g)
            if c is not None and (best is None or c[0] < best[0]):
                best = (c[0], lk)
    if best is not None:
        return [('no consistent fit: least |M_h - 125.20| over consistent scan points (%.4f GeV)' % best[0], best[1])]
    return []


def census_start(cur, logk, g0):
    """F3: a census point starts from the curve's solution at that point, else the nearest solved curve point (a fit,
    consistent or not, the anchor included), else the member's starting guess.  Returns (state, n0, note)."""
    r = entry_of(cur, logk)
    if r is not None and status_of(r) == 'fit' and r.get('snap') is not None:
        return r['snap'], float(r['n']), "the curve's solution at this point"
    solved = []
    an = cur['anchor']
    if status_of(an) == 'fit' and an.get('snap') is not None:
        solved.append((LMPLR, an))
    for k, q in cur['points'].items():
        if status_of(q) == 'fit' and q.get('snap') is not None:
            solved.append((float(k), q))
    if solved:
        lk, q = min(solved, key=lambda t: (abs(t[0] - logk), t[0]))
        return q['snap'], float(q['n']), 'the nearest solved curve point (log10 k = %.4f)' % lk
    return g0, 1.50, "the member's starting guess"


_MAP = {}


def map_solution_at(k):
    """The map's LRT solution (u, M_t) and n* at k_tr = k (the anchor or a grid point with a fit), or None."""
    if not _MAP:
        _MAP['cur'] = json.loads((SR / 'results' / 'pbm_curve_LRT.json').read_text(encoding='utf-8'))
    cur = _MAP['cur']
    lk = math.log10(k)
    r = cur['anchor'] if abs(lk - LMPLR) < 1e-9 else cur['points'].get('%.2f' % lk)
    if r is None or 'error' in r or r.get('snap') is None:
        return None
    return dict(snap=r['snap'], n=r['n'])


def sigma_homotopy_start(m, k, n=1.50, log=None):
    """Round 2, finding 3 (declared): the Sigma-multiplicity homotopy.  Q at (k, n) with the member's multiplet at
    multiplicity mu = 0, 0.25, 0.5, 0.75, 1 (times its declared multiplicity), from the map's LRT solution at k, each
    solution seeding the next.  Plain members: swap_content(SC_LRT + [multiplet at mu]); threshold members: the swap LRT
    with the wrapper carrying the multiplet at mu.  Returns dict(state = the (u, M_t) snapshot at mu = 1 or None,
    mu_reached, path)."""
    log = log or say
    sig = m.get('sigma')
    if sig is None:
        return dict(state=None, mu_reached=None, path=[], note='no multiplet (null)')
    ms = map_solution_at(k)
    if ms is None:
        return dict(state=None, mu_reached=None, path=[], note='no map solution at this k')
    state = dict(u=np.array(ms['snap']['u'], float), Mt=float(ms['snap']['Mt']), s=None)
    kw = P.kw_of(k)
    path, reached, last = [], None, None
    for mu in (0.0, 0.25, 0.5, 0.75, 1.0):
        smu = (sig[0], sig[1], sig[2], float(sig[3]) * mu)
        try:
            with q_guard():
                if m.get('thr') is None:
                    with J.swap_content(M.SC_LRT + [smu]):
                        s = M.q_at(n, kw, state, None)
                else:
                    with J.swap_content(M.SC_LRT), member_ctx(dict(m, sigma=smu)):
                        s = M.q_at(n, kw, state, None)
            reached, last = mu, s
            path.append(dict(mu=mu, Mh=float(s['point']['Mh']), Mt=float(s['point']['Mt'])))
            log('    homotopy mu = %.2f: M_h = %.4f, M_t = %.4f' % (mu, s['point']['Mh'], s['point']['Mt']))
        except Exception as ex:
            path.append(dict(mu=mu, error=str(ex)[:200]))
            log('    homotopy mu = %.2f: no solution (%s)' % (mu, str(ex)[:120]))
            break
    ok = (reached == 1.0)
    return dict(state=P.snap(state) if ok else None, mu_reached=reached, path=path,
                Mh=float(last['point']['Mh']) if ok else None, Mt=float(last['point']['Mt']) if ok else None)


def anchor_fit(m, g0, guess_note, log=None):
    """Protocol sec. 1.1 as revised in round 2 (finding 3): the anchor fit at Mbar_Pl (n0 = 1.50) with up to three
    declared starts, each tried only if the previous one gave no fit (a code failure, status 'exception', is never
    retried: it stays the anchor's record):
      1. the member's starting guess g0 (its content_guess, or the LRT fallback of sec. 1.1), fallback g0;
      2. the LRT content_guess (Test M's; the fallback of sec. 1.1) as start and fallback, unless g0 already is it;
      3. the Sigma-multiplicity homotopy (sigma_homotopy_start: n = 1.50, from the map's LRT solution at Mbar_Pl): its
         state at multiplicity 1 as start and fallback (members with a multiplet only).
    The anchor record is the first attempt that gives a fit, else the first attempt's; every attempt is recorded.
    Returns (anchor record, anchor snapshot or None, sweep start dict(state, n0, src), homotopy record or None).
    With no fit in any attempt both sweeps start from the homotopy's state (n0 = 1.50) if it reached multiplicity 1,
    else from g0 (n0 = 1.50)."""
    log = log or say
    attempts, homotopy = [], None

    def note(start, rec):
        attempts.append(dict(start=start, status=status_of(rec), error=rec.get('error'), n=rec.get('n'),
                             Mt=rec.get('Mt'), consistent=rec.get('consistent'), wall_s=rec.get('wall_s')))
    anchor, sa = fit_point(m, MPLR, g0, g0, 1.50, log)
    note('starting guess (%s)' % guess_note, anchor)
    used = 'starting guess' if sa is not None else None
    stop = status_of(anchor) == 'exception'
    if sa is None and not stop:
        if str(guess_note).startswith('fallback'):
            attempts.append(dict(start='LRT content_guess', status='skipped: the starting guess already is it'))
        else:
            base = dict(m, content=BASE_OF[m['content']], thr=None, sigma=None)
            try:
                g_lrt = guess_for(base, log)
            except Exception as ex:
                g_lrt = None
                attempts.append(dict(start='LRT content_guess', status='gauge fit failed', error=str(ex)[:200]))
            if g_lrt is not None:
                log('  anchor: no fit from the starting guess; attempt 2 from the LRT content_guess')
                a2, s2 = fit_point(m, MPLR, g_lrt, g_lrt, 1.50, log)
                note('LRT content_guess (the fallback of sec. 1.1)', a2)
                if s2 is not None:
                    anchor, sa, used = a2, s2, 'LRT content_guess'
                elif status_of(a2) == 'exception':
                    anchor, stop = a2, True
    if sa is None and not stop:
        log('  anchor: no fit; attempt 3 from the Sigma-multiplicity homotopy')
        homotopy = sigma_homotopy_start(m, MPLR, 1.50, log)
        if homotopy['state'] is not None:
            a3, s3 = fit_point(m, MPLR, homotopy['state'], homotopy['state'], 1.50, log)
            note('Sigma-multiplicity homotopy (its state at multiplicity 1, n = 1.50)', a3)
            if s3 is not None:
                anchor, sa, used = a3, s3, 'homotopy'
            elif status_of(a3) == 'exception':
                anchor, stop = a3, True
        else:
            attempts.append(dict(start='Sigma-multiplicity homotopy', status='no state (%s)' % (
                homotopy.get('note') or 'multiplicity reached: %s' % homotopy.get('mu_reached'))))
    anchor['anchor_attempts'] = attempts
    anchor['anchor_start_used'] = used
    if sa is not None:
        sweep = dict(state=sa, n0=anchor['n'], src=dict(point='anchor', consistent=bool(anchor['consistent'])))
    elif homotopy is not None and homotopy['state'] is not None:
        sweep = dict(state=homotopy['state'], n0=1.50, src=dict(point='homotopy state (Mbar_Pl, n = 1.50)',
                                                                consistent=None))
    else:
        sweep = dict(state=g0, n0=1.50, src=dict(point='starting guess', consistent=None))
    return anchor, sa, sweep, homotopy


def k13_assess(pairs, tol=1e-5):
    """Round 2, finding 1: K13's pass logic.  pairs: list of dict(name, ref, lim) solve records (a record with 'error'
    did not converge).  A pair is 'not evaluable (solver)' if either solve failed; otherwise it agrees if M_h and M_t
    differ by at most tol, the limit solve split, and the consistency is the same.  K13 fails only if an evaluable pair
    disagrees.  Round 3, point b: a pair whose solves recorded a code-type exception in a failed solve is a code failure
    (not "not evaluable"), and K13 fails.  Returns dict(status, ok, pairs)."""
    out = []
    for p in pairs:
        ref, lim = p['ref'], p['lim']
        cf = (code_failures(ref.get('failed_solves'), ref.get('wrapper')) +
              code_failures(lim.get('failed_solves'), lim.get('wrapper')))
        if cf:
            out.append(dict(name=p['name'], result='code failure', code_errors=cf[:3]))
            continue
        if 'error' in ref or 'error' in lim:
            out.append(dict(name=p['name'], result='not evaluable (solver)',
                            error=ref.get('error') if 'error' in ref else lim.get('error')))
            continue
        d = max(abs(lim['Mh'] - ref['Mh']), abs(lim['Mt'] - ref['Mt']))
        split = bool((lim.get('wrapper') or {}).get('splits', 0) > 0)
        same = bool(lim['consistent'] == ref['consistent'])
        out.append(dict(name=p['name'], result='agree' if (d <= tol and split and same) else 'disagree', max_dM=d,
                        split=split, same_consistency=same))
    ev = [q for q in out if q['result'] != 'not evaluable (solver)']
    if any(q['result'] in ('disagree', 'code failure') for q in ev):
        status = 'FAIL'
    elif not ev:
        status = 'NOT EVALUABLE (solver)'
    elif len(ev) < len(out):
        status = 'PASS (not evaluable: %s)' % [q['name'] for q in out if q['result'] == 'not evaluable (solver)']
    else:
        status = 'PASS'
    return dict(status=status, ok=bool(status != 'FAIL'), pairs=out)


def stand_in_limited(summaries):
    """Round 2, finding 5: the verdict is stand-in-limited if the labelled members' genuine roots in the kill window
    (consistent or not) exist and every one of them fails only through f.  summaries: member -> member_summary."""
    rs, all_f, none, mixed = [], [], [], []
    for k in LABELLED:
        s = summaries.get(k)
        if s:
            mine = [dict(q, member=k) for q in s['stand_in']['roots_in_kill']]
            rs += mine
            if not mine:
                none.append(k)                           # round 3, point c: named in the qualifier line
            elif all(q['f_only'] for q in mine):
                all_f.append(k)
            else:
                mixed.append(k)
    return dict(limited=bool(rs and all(q['f_only'] for q in rs)), n_roots=len(rs), members_all_f_only=all_f,
                members_no_root=none, members_not_f_only=mixed,
                not_f_only=[(q['member'], q['logk'], q['n'], q['Mt'], q['failing']) for q in rs if not q['f_only']])


def grid():
    """The log10 k grid of section 1.1, or (dry only) the MSIG_GRID subset."""
    if not GRID_ENV:
        return list(LOGK)
    sub = sorted({round(float(v), 2) for v in GRID_ENV.split(',') if v.strip()})
    bad = [v for v in sub if v not in LOGK]
    if bad:
        raise SystemExit('MSIG_GRID values %s are not grid points' % bad)
    return sub


# ----------------------------------------------------------------------------------------------------------------
# 4. windows (verbatim from pbm_run.py, lines 419-470: windows, pts_first, edge, interp)
# ----------------------------------------------------------------------------------------------------------------
def windows(pts, bound):
    """Intervals of consecutive consistent points (list sorted by logk; None entries mark breaks) where
    |M_t - 172.57| <= bound, with linearly interpolated edges and the reason for each edge."""
    ivs = []
    cur = None
    prev = None
    for p in pts:
        if p is None or not p.get('ok'):
            if cur is not None:
                cur['hi'], cur['hi_reason'] = prev['logk'], ('unsolved/inconsistent point above' if p is not None
                                                              else 'break')
                ivs.append(cur); cur = None
            prev = None
            continue
        inside = abs(p['Mt'] - P.MT_EXP) <= bound
        if inside and cur is None:
            if prev is None:
                reason = 'domain boundary' if p is pts_first(pts) else 'unsolved/inconsistent point below'
                cur = dict(lo=p['logk'], lo_reason=reason)
            else:
                cur = dict(lo=edge(prev, p, bound), lo_reason='M_t condition')
        elif not inside and cur is not None:
            cur['hi'], cur['hi_reason'] = edge(prev, p, bound), 'M_t condition'
            ivs.append(cur); cur = None
        prev = p
    if cur is not None:
        cur['hi'], cur['hi_reason'] = prev['logk'], 'domain boundary'
        ivs.append(cur)
    for iv in ivs:
        iv['width_decades'] = iv['hi'] - iv['lo']
        iv['width_efolds'] = iv['width_decades'] * math.log(10)
    return ivs


def pts_first(pts):
    for p in pts:
        if p is not None:
            return p
    return None


def edge(p, q, bound):
    """log10 k where |M_t - 172.57| = bound between p and q (linear in log10 k)."""
    for tgt in (P.MT_EXP + bound, P.MT_EXP - bound):
        if (p['Mt'] - tgt) * (q['Mt'] - tgt) <= 0 and p['Mt'] != q['Mt']:
            return p['logk'] + (tgt - p['Mt']) * (q['logk'] - p['logk']) / (q['Mt'] - p['Mt'])
    return 0.5 * (p['logk'] + q['logk'])


def interp(pts, lk, key):
    xs = [p['logk'] for p in pts]; ys = [p[key] for p in pts]
    return float(np.interp(lk, xs, ys))


# (end of the verbatim copy)


# ----------------------------------------------------------------------------------------------------------------
# 5. member summary, labels and verdict (protocol sections 1.4 and 3)
# ----------------------------------------------------------------------------------------------------------------
def curve_rows(cur, grid_used=None):
    """The map's collect table: one row per grid point that was run, plus the anchor (Mbar_Pl), sorted by log10 k."""
    rows = []
    for lk in (grid_used or LOGK):
        r = cur['points'].get('%.2f' % lk)
        st = status_of(r)
        if st == 'not run':
            continue
        fitted = (st == 'fit')
        rows.append(dict(logk=lk, status=st, ok=bool(fitted and r['consistent']), consistent=(r.get('consistent')
                                                                                          if fitted else None),
                         Mt=r.get('Mt') if fitted else None, n=r.get('n') if fitted else None,
                         Lambda=r.get('Lambda') if fitted else None, mR=r.get('mR') if fitted else None,
                         solved=fitted, max_consistent_Mh_scan=(r.get('fit') or {}).get('max_Mh_consistent_grid')
                         if st.startswith('no fit') else None, grid_point=True))
    an = cur['anchor']
    st = status_of(an)
    fitted = (st == 'fit')
    rows.append(dict(logk=LMPLR, status=st, ok=bool(fitted and an['consistent']),
                     consistent=an.get('consistent') if fitted else None, Mt=an.get('Mt') if fitted else None,
                     n=an.get('n') if fitted else None, Lambda=an.get('Lambda') if fitted else None,
                     mR=an.get('mR') if fitted else None, solved=fitted, max_consistent_Mh_scan=None, grid_point=False))
    return sorted(rows, key=lambda p: p['logk'])


def mt_minimum(full):
    """M_t,min over consistent points (grid and anchor); with a three-point parabola in log10 k through the minimum
    and its two neighbours when both are consistent and adjacent in the table (recorded refinement)."""
    okp = [p for p in full if p['ok']]
    if not okp:
        return None
    pm = min(okp, key=lambda p: p['Mt'])
    out = dict(logk=pm['logk'], Mt=pm['Mt'], n=pm['n'], parabola=None)
    i = full.index(pm)
    if 0 < i < len(full) - 1 and full[i - 1]['ok'] and full[i + 1]['ok']:
        xs = np.array([full[i - 1]['logk'], pm['logk'], full[i + 1]['logk']])
        ys = np.array([full[i - 1]['Mt'], pm['Mt'], full[i + 1]['Mt']])
        a, b, c = np.polyfit(xs, ys, 2)
        if a > 0:
            xv = -b / (2 * a)
            if xs[0] <= xv <= xs[2]:
                out['parabola'] = dict(logk=float(xv), Mt=float(c - b * b / (4 * a)))
    return out


def dprime_kill_of(c4):
    """F1: Delta'_kill = max(0.381, Delta'_t of C4 at the central member's C4 point); 0.381 if C4 was not run or has no
    consistent refitted variant.  Returns (value, note)."""
    if not c4:
        return DPRIME, "Test M's Delta' (no C4 record)"
    if c4.get('not_run'):
        return DPRIME, "Test M's Delta' (C4 not run: %s)" % c4.get('not_run')
    d = c4.get('Dprime_t_refit')
    if d is None:
        return DPRIME, "Test M's Delta' (C4 has no consistent refitted variant)"
    return max(DPRIME, float(d)), "max(0.381, C4's Delta'_t = %.4f)" % float(d)


def merge_census(records):
    """The census points of a member from its census records (parts p1, p2 or all); a point in two records is an error."""
    pts = {}
    for rec in records:
        for cp in rec.get('points', []):
            key = round(float(cp['logk']), 4)
            if key in pts:
                raise SystemExit('census point log10 k = %.4f appears in two census records' % key)
            pts[key] = cp
    return dict(points=[pts[k] for k in sorted(pts)])


def _root_of_entry(r, logk):
    c = clebsch_x(r['n'], r.get('y_t_mR'))
    c.update(r.get('clebsch') or {})
    cons = r.get('consistency') or {}
    return dict(logk=logk, source='curve', n=r['n'], Mh=r['Mh'], Mt=r['Mt'], consistent=bool(r['consistent']),
                Ms_over_mR=r.get('Ms_over_mR'), failing=failing_of(cons), f_ktr=cons.get('f_ktr'),
                f_mR=cons.get('f_defined'), pert=r.get('pert'), **c)


def _root_of_census(q, logk, source):
    out = {k: v for k, v in q.items() if k != 'consistency'}
    if 'failing' not in out and q.get('consistency') is not None:
        out['failing'] = failing_of(q['consistency'])
        out['f_ktr'] = q['consistency'].get('f_ktr')
        out['f_mR'] = q['consistency'].get('f_defined')
    out.update(logk=logk, source=source)
    return out


def member_summary(cur, ctrl_ok, grid_used=None, census=None, dprime_kill=DPRIME, extra_code_fail=None):
    """Protocol secs. 1.4 and 3.1 for one member: statuses; the census coverage (round 2, finding 2); windows W_exp and
    the kill window (0.58 + Delta'_kill); the root set of every genuine root (curve fits, item-2 roots, census roots);
    the label with the precedence of F5, the coverage cap, the neighbour rule and the vertex rule (round 2, findings 2
    and 9); the miss; the stand-in records (round 2, finding 5); and the records of F4, F11, F12, F20.
    With census None (a member without a census, or a curve-only synthetic record) the cap counts the curve's unsolved
    points in 15.25-18.25; with a census, it counts the unexplored points there (a missing census point is unexplored),
    except for the real variant, whose census has two points by design: outside them its curve decides (unsolved
    points count), as for a member without a census.
    Round 3, point b: a failed solve with a code-type exception in the curve's records (the anchor included) or in a
    census point's scan is a code failure, as is one passed in extra_code_fail (collect passes C4's for the central
    member)."""
    partial = bool(census is not None and MEMBERS.get(cur.get('member'), {}).get('census') == 'two')
    full = curve_rows(cur, grid_used)
    gridrows = [p for p in full if p['grid_point']]
    cen = {round(float(cp['logk']), 4): cp for cp in (census or {}).get('points', [])}
    code_fail = list(extra_code_fail or [])
    for key, cp in sorted(cen.items()):
        if cp.get('exception'):
            code_fail.append(dict(logk=key, where='census', error=cp.get('exception')))
        else:
            cfc = code_failures(cp['scan'].get('failed_solves'), cp['scan'].get('wrapper'))
            if cfc:
                code_fail.append(dict(logk=key, where='census: a code-type exception in a failed solve', errors=cfc[:3]))
    for p in full:
        cp = cen.get(round(p['logk'], 4))
        p['census'] = None if cp is None else ('exception' if cp.get('exception') else cp['scan'].get('n_grid_solved'))
        p['coverage'] = None if (cp is None or cp.get('exception')) else coverage_of(cp['scan'])
        if p['status'] == 'exception':
            code_fail.append(dict(logk=p['logk'], where='curve'))
        r_ = entry_of(cur, p['logk']) or {}
        cfr = code_failures(r_.get('failed_solves'), r_.get('wrapper'))
        if cfr:
            code_fail.append(dict(logk=p['logk'], where='curve: a code-type exception in a failed solve', errors=cfr[:3]))
        p['in_cap_range'] = bool(p['grid_point'] and CAP_LO - 1e-9 <= p['logk'] <= CAP_HI + 1e-9)
        if census is None or (partial and cp is None):
            p['unexplored'] = bool(p['in_cap_range'] and p['status'] == 'unsolved')
        else:
            p['unexplored'] = bool(p['in_cap_range'] and not (p['coverage'] and p['coverage']['explored']))
    counts = {s: sum(1 for p in gridrows if p['status'] == s) for s in ('fit', 'no fit', 'no fit (above range)',
                                                                         'unsolved', 'exception')}
    counts['fit_consistent'] = sum(1 for p in gridrows if p['ok'])
    counts['fit_inconsistent'] = counts['fit'] - counts['fit_consistent']
    counts['unexplored_for_cap'] = sum(1 for p in gridrows if p['unexplored'])
    unsolved_other = dict(
        outside_cap_range=[p['logk'] for p in gridrows if p['status'] == 'unsolved' and not p['in_cap_range']],
        explored_by_census=[p['logk'] for p in gridrows if p['status'] == 'unsolved' and p['in_cap_range']
                            and not p['unexplored']])
    bound_kill = BOUND_EXP + dprime_kill
    bound_nb = BOUND_EXP + NEIGHBOUR_FACTOR * dprime_kill
    Wexp = windows(full, BOUND_EXP)
    Wkill = windows(full, bound_kill)
    both = any(iv['lo_reason'] == 'M_t condition' and iv['hi_reason'] == 'M_t condition' for iv in Wexp)
    # the root set (F1, F3): every genuine root, consistent or not, with its source
    roots = []
    for p in full:
        r = entry_of(cur, p['logk'])
        if p['status'] == 'fit':
            roots.append(_root_of_entry(r, p['logk']))
        if r is not None and 'item2' in r:
            for q in r['item2']['scan'].get('roots', []):
                roots.append(_root_of_census(q, p['logk'], 'item 2'))
    for key, cp in cen.items():
        if cp.get('exception'):
            continue
        for q in cp['scan']['roots']:
            roots.append(_root_of_census(q, cp['logk'], 'census'))
    cons = [q for q in roots if q['consistent']]

    def dev(q):
        return abs(q['Mt'] - MT_EXP)

    def entry_in_wexp(lk):
        e = [p for p in full if abs(p['logk'] - lk) < 1e-9]
        return bool(e and e[0]['ok'] and abs(e[0]['Mt'] - MT_EXP) <= BOUND_EXP)
    in_exp = [q for q in cons if dev(q) <= BOUND_EXP]
    in_kill = [q for q in cons if dev(q) <= bound_kill]
    fires = [q for q in in_exp if q['source'] != 'curve' and not entry_in_wexp(q['logk'])]
    closest = min(cons, key=dev) if cons else None
    miss = (dev(closest) - BOUND_EXP) if closest else None
    # round 2, finding 2: the neighbour rule -- an unexplored cap-range point (itself or a +-0.25 neighbour) carrying a
    # consistent root with |M_t - 172.57| <= 0.58 + 2 Delta'_kill
    nb_hits = []
    for p in gridrows:
        if not p['unexplored']:
            continue
        near = [q for q in cons if abs(q['logk'] - p['logk']) <= 0.25 + 1e-9 and dev(q) <= bound_nb]
        if near:
            nb_hits.append(dict(unexplored=p['logk'], roots=[(round(q['logk'], 4), q['n'], q['Mt'], q['source'])
                                                             for q in near]))
    # round 2, finding 9: the parabola vertex of M_t,min inside the kill window
    mtmin = mt_minimum(full)
    vertex_in_kill = bool(mtmin and mtmin.get('parabola') and abs(mtmin['parabola']['Mt'] - MT_EXP) <= bound_kill)
    # the label, with the precedence of F5 and round 2's rules
    if not ctrl_ok:
        label, why = 'INCONCLUSIVE', 'a control failed: the run is BROKEN'
    elif code_fail:
        label, why = 'INCONCLUSIVE', 'code failure (method exception) at %s' % code_fail
    elif Wexp:
        label, why = ('TARGET' if both else 'TARGET (edge-limited)'), 'W_exp on the curve is non-empty'
    elif fires:
        label, why = 'TARGET (census)', 'a consistent census or item-2 root in W_exp at a point off the curve\'s W_exp'
    elif counts['unexplored_for_cap'] > UNSOLVED_CAP:
        label, why = 'INCONCLUSIVE', 'no target and %d unexplored points in 15.25-18.25 (cap %d)' % (
            counts['unexplored_for_cap'], UNSOLVED_CAP)
    elif in_kill:
        label, why = 'NO TARGET (marginal)', 'no consistent root in W_exp, but %d in the kill window' % len(in_kill)
    elif nb_hits:
        label, why = 'NO TARGET (marginal)', ('an unexplored point next to a consistent root within %.4f GeV: %s'
                                              % (bound_nb, nb_hits))
    elif vertex_in_kill:
        label, why = 'NO TARGET (marginal)', 'the parabola vertex of M_t,min (%.4f GeV) lies in the kill window' % (
            mtmin['parabola']['Mt'])
    else:
        label, why = 'NO TARGET (robust)', ('no consistent root at the census points, and none on the curve elsewhere, '
                                            'in the kill window')
    # recorded: the map's rule (the curve alone, the map's cap counting every point without a fit)
    n_err = counts['unsolved'] + counts['no fit'] + counts['no fit (above range)'] + counts['exception']
    if not ctrl_ok or n_err > UNSOLVED_CAP:
        label_map = 'INCONCLUSIVE'
    elif not Wexp:
        label_map = 'NO TARGET'
    elif both:
        label_map = 'TARGET'
    else:
        label_map = 'TARGET (edge-limited)'
    okp = [p for p in full if p['ok']]
    nrange = (min(p['n'] for p in okp), max(p['n'] for p in okp)) if okp else None
    Tn = [dict(lo=interp(okp, iv['lo'], 'n'), hi=interp(okp, iv['hi'], 'n')) for iv in Wexp] if okp else []
    an = [p for p in full if not p['grid_point']][0]
    solved = [p for p in full if p['solved']]
    below = []
    for p in gridrows:
        if p['status'] == 'unsolved' and solved:
            q = min(solved, key=lambda s: abs(s['logk'] - p['logk']))
            below.append(dict(logk=p['logk'], Lambda_nearest=q['Lambda'],
                              k_below_Lambda_nearest=bool(p['logk'] <= math.log10(q['Lambda']))))
    # F4 flags: the truncation indicators in W_exp and at M_t,min (curve points), and of every root that fires
    trunc = dict(in_W_exp=[], at_Mt_min=None, census_fires=[])
    for q in roots:
        if q['source'] == 'curve' and q['consistent'] and dev(q) <= BOUND_EXP:
            trunc['in_W_exp'].append(dict(logk=q['logk'], r2x45=q['r2x45'], Y15_45=q['Y15_45'], Ms_over_mR=q['Ms_over_mR']))
        if mtmin and q['source'] == 'curve' and abs(q['logk'] - mtmin['logk']) < 1e-9:
            trunc['at_Mt_min'] = dict(logk=q['logk'], r2x45=q['r2x45'], Y15_45=q['Y15_45'], Ms_over_mR=q['Ms_over_mR'])
    for q in fires:
        trunc['census_fires'].append(dict(logk=q['logk'], n=q['n'], Mt=q['Mt'], r2x45=q.get('r2x45'), Y15_45=q.get('Y15_45'),
                                          Ms_over_mR=q.get('Ms_over_mR'), source=q['source']))
    # round 2, finding 5: every genuine root (consistent or not) in the kill window, with its failing conditions
    kill_roots = []
    for q in roots:
        if dev(q) <= bound_kill:
            kill_roots.append(dict(logk=q['logk'], source=q['source'], n=q['n'], Mt=q['Mt'], consistent=q['consistent'],
                                   failing=q.get('failing'), f_ktr=q.get('f_ktr'), f_mR=q.get('f_mR'),
                                   pert=q.get('pert'), f_only=f_only_of(q)))
    stand_in = dict(roots_in_kill=kill_roots, all_f_only=bool(kill_roots and all(q['f_only'] for q in kill_roots)))
    above = [p['logk'] for p in full if p['status'] == 'no fit (above range)']
    above += [cp['logk'] for cp in cen.values() if not cp.get('exception') and cp['scan'].get('above_range')]
    item2 = []
    for p in full:
        r = entry_of(cur, p['logk'])
        if r is not None and 'item2' in r:
            item2.append(dict(logk=p['logk'], kept=r['item2'].get('kept'), rule_n=r['item2']['rule_root'].get('n'),
                              rule_Mt=r['item2']['rule_root'].get('Mt'),
                              scan_roots=[(q['n'], q['Mt'], q['consistent']) for q in r['item2']['scan'].get('roots', [])]))
    hi_only = {}
    for p in full:
        r = entry_of(cur, p['logk'])
        w = (r or {}).get('wrapper') or {}
        if w.get('down_runs'):
            hi_only['%.4f' % p['logk']] = dict(down_runs=w.get('down_runs'), lambda_above_msigma=w.get('lambda_above_msigma'),
                                               hi_only=w.get('hi_only'))
    coverage = {('%.4f' % p['logk']): p['coverage'] for p in full if p['coverage'] is not None}
    return dict(label=label, label_reason=why, label_map_rule=label_map, dprime_kill=dprime_kill, bound_kill=bound_kill,
                bound_neighbour=bound_nb, counts=counts, unsolved_not_counted=unsolved_other, W_exp=Wexp, W_kill=Wkill,
                n_consistent_roots=len(cons), roots_in_W_exp=in_exp, roots_in_kill=in_kill, census_fires=fires,
                neighbour_hits=nb_hits, vertex_in_kill=vertex_in_kill, miss=miss, closest_root=closest, Mt_min=mtmin,
                n_range_consistent=nrange, T_n=Tn, truncation=trunc, stand_in=stand_in, coverage=coverage,
                above_range_points=sorted(set(above)), item2=item2, lambda_above_msigma=hi_only,
                code_failures=code_fail, census_points=sorted(cen), census_present=bool(census),
                anchor_coverage=an.get('coverage'), code_errors_recovered=sum(
                    int(((entry_of(cur, p['logk']) or {}).get('wrapper') or {}).get('code_errors_recovered') or 0)
                    for p in full) + sum(int((cp.get('scan', {}).get('wrapper') or {}).get('code_errors_recovered') or 0)
                                        for cp in cen.values()),
                census_design='two points (the curve decides elsewhere)' if partial else ('full' if census else 'none'),
                anchor=dict(logk=an['logk'], status=an['status'], Mt=an['Mt'], n=an['n'], consistent=an['consistent']),
                unsolved_vs_Lambda=below, curve=full)


def verdict_of(labels, ctrl_ok):
    """Protocol sec. 3.2 (the first rule that applies).  labels: member -> label for central, m1e15, m3e15."""
    if not ctrl_ok:
        return 'INCONCLUSIVE', 'a control failed: the run is BROKEN (rule 2.2)'
    c = labels.get('central')
    if c == 'INCONCLUSIVE':
        return 'INCONCLUSIVE', 'the central member is INCONCLUSIVE'
    if c in TARGETS:
        return 'SURVIVES', 'the central member has a target (%s)' % c
    if c not in NOTARGETS:
        return None, 'the central member has no label (%s)' % c
    heavy = {k: labels.get(k) for k in HEAVY}
    hits = [k for k, v in heavy.items() if v in TARGETS]
    if hits:
        return 'SURVIVES-HEAVY-SIGMA-ONLY', 'central %s; target at %s' % (c, ', '.join(hits))
    every = [c] + list(heavy.values())
    if all(v == 'NO TARGET (robust)' for v in every):
        return 'CLOSED', 'NO TARGET (robust) at every labelled member'
    if all(v in NOTARGETS for v in every):
        return 'CLOSED (MARGINAL)', 'NO TARGET at every labelled member, marginal at %s' % [
            k for k in LABELLED if labels.get(k) == 'NO TARGET (marginal)']
    if any(v == 'INCONCLUSIVE' for v in heavy.values()):
        return 'INCONCLUSIVE', 'central %s, no member with a target, and a heavy member INCONCLUSIVE (%s)' % (c, heavy)
    return None, 'a heavy member has no label (%s)' % heavy


# ----------------------------------------------------------------------------------------------------------------
# 6. start-up, output guard, records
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
    return dict(MSIG_DRY=DRY, MSIG_NO_SIGMA=NO_SIGMA, MSIG_GRID=GRID_ENV)


def guard_mode():
    """A dry run writes only to SR/notes/test_msigma_2026-09-30/dry/; a real run only to SR/results, only with a frozen
    EXPECTED_SHA and with no development switch."""
    if DRY:
        if OUT.resolve() == RESULTS.resolve():
            abort('MSIG_DRY=1 must not write into SR/results', 5)
        return
    bad = [k for k, v in (('MSIG_NO_SIGMA', NO_SIGMA), ('MSIG_GRID', GRID_ENV)) if v]
    if bad:
        abort('a real run refuses the development switches %s' % bad, 5)
    if EXPECTED_SHA == 'TO_BE_FROZEN':
        abort('EXPECTED_SHA is TO_BE_FROZEN: the protocol is not frozen; only dry runs (MSIG_DRY=1) are allowed', 5)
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


def startup(name, script_file):
    guard_mode()
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = int(args.run)
    OUT.mkdir(parents=True, exist_ok=True)
    log_path = out_path('msig_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        abort('%s exists; failed runs are kept: rerun with a new --run N' % log_path, 3)
    fh = open(log_path, 'w', encoding='ascii', errors='backslashreplace', newline='\n', buffering=1)
    sys.stdout = _Tee(sys.stdout, fh)
    sys.stderr = _Tee(sys.stderr, fh)
    hdr('Test M-Sigma -- msig_%s -- run %d -- started %s%s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
                                                             ' -- DRY RUN (pre-freeze)' if DRY else ''))
    say('log: %s' % log_path)
    say('python %s (%s) numpy %s scipy %s ; platform %s' % (platform.python_version(), sys.executable, np.__version__,
                                                           scipy.__version__, platform.platform()))
    say('development switches: %s' % dev_switches())
    # K1: the frozen prefix
    h, nmark = prefix_hash()
    say('protocol %s: %s' % (PROTO.name, 'missing' if nmark == -1 else 'marker occurrences %d' % nmark))
    say('frozen_prefix_sha256 = %s ; EXPECTED_SHA = %s' % (h, EXPECTED_SHA))
    prefix_ok = bool(h is not None and EXPECTED_SHA != 'TO_BE_FROZEN' and h == EXPECTED_SHA)
    say('frozen_prefix_check = %s' % ('PASS' if prefix_ok else ('NOT FROZEN (dry run)' if DRY else 'FAIL')))
    if not prefix_ok and not DRY:
        abort('frozen prefix hash differs from EXPECTED_SHA (K1)', 2)
    # K1: the pinned modules and input records
    pins = {}
    ok_pins = True
    for f, exp in PINS.items():
        got = sha_file(HERE / f)
        pins[f] = dict(sha256=got, expected=exp, ok=bool(got == exp))
        ok_pins &= (got == exp)
        say('%-14s sha256 = %s -> %s' % (f, got, 'PASS' if got == exp else 'FAIL'))
    inputs = {}
    for f, exp in INPUT_PINS.items():
        p = SR / f
        got = sha_file(p) if p.exists() else None
        inputs[f] = dict(sha256=got, expected=exp, ok=bool(got == exp))
        ok_pins &= (got == exp)
        say('%-28s sha256 = %s -> %s' % (f, got, 'PASS' if got == exp else 'FAIL'))
    if not ok_pins:
        abort('a pinned module or input record differs (K1)', 3)
    shas = {}
    for f in (pathlib.Path(script_file).resolve(), pathlib.Path(__file__).resolve()):
        shas[f.name] = sha_file(f)
        say('source_sha256 %s = %s' % (f.name, shas[f.name]))
    rb = rebinding_status()
    say('rebindings: R1 upper_start -> pl_upper_start %s ; R3 integrate -> integrate_sigma %s, down_run -> '
        'down_run_sigma %s ; R5 run_point record-only %s ; R6 q_at record-only %s ; R7 solve_Q damped %s ; ps_rhs '
        'original %s' % (rb['upper_start_is_pl_upper_start'], rb['integrate_is_integrate_sigma'],
                         rb['down_run_is_down_run_sigma'], rb['run_point_is_record_only'], rb['q_at_is_record_only'],
                         rb['solve_Q_is_damped_R7'], rb['ps_rhs_is_original']))
    say('R4 registered contents: %s ; original mp_common.CONTENTS unchanged %s ; SC_LRT as declared %s'
        % (rb['registered'], rb['original_contents_unchanged'], rb['SC_LRT_as_declared']))
    if not (rb['upper_start_is_pl_upper_start'] and rb['integrate_is_integrate_sigma'] and rb['down_run_is_down_run_sigma']
            and rb['run_point_is_record_only'] and rb['q_at_is_record_only'] and rb['solve_Q_is_damped_R7']
            and rb['ps_rhs_is_original'] and rb['original_contents_unchanged'] and rb['SC_LRT_as_declared']):
        abort('rebinding state is not as declared', 3)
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
               elapsed_s=round(time.time() - ctx['t0'], 1), written=time.strftime('%Y-%m-%d %H:%M:%S'))
    txt = json.dumps(_jsonable(rec), indent=1, default=E.json_default)
    p_run = out_path('msig_%s_run%d.json' % (name, ctx['run']))
    if p_run.exists():
        abort('%s exists; records of a run number are never overwritten' % p_run, 3)
    p_run.write_text(txt, encoding='ascii')
    out_path('msig_%s.json' % name).write_text(txt, encoding='ascii')
    say('JSON written: %s, %s' % (p_run.name, 'msig_%s.json' % name))


def load_out(name):
    p = out_path(name)
    return json.loads(p.read_text(encoding='ascii'))


def checkpoint_path(name, run):
    return out_path('msig_%s_run%d_checkpoint.jsonl' % (name, run))


def checkpoint_append(ctx, name, obj):
    """Round 2, finding 10: the census checkpoint, append-only -- a header line, then one JSON line per finished census
    point, flushed to disk; never rewritten; the job's final record supersedes it."""
    with open(checkpoint_path(name, ctx['run']), 'a', encoding='ascii', newline='\n') as fh:
        fh.write(json.dumps(_jsonable(obj), default=E.json_default) + '\n')
        fh.flush()
        os.fsync(fh.fileno())


def checkpoint_load(name, run):
    """(header, [census points], note) of the checkpoint of run `run`; a torn last line (a crash while writing it) is
    dropped and noted; any other malformed line or a repeated census point aborts."""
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
        key = round(float(cp['logk']), 4)
        if key in seen:
            abort('%s: census point log10 k = %.4f appears twice' % (p.name, key), 4)
        seen.add(key)
    return recs[0], recs[1:], note


def resume_census(ctx, name, run_from, key, part, plan, curve_run):
    """Round 2, finding 10 (a recorded deviation when used): the census points finished in the checkpoint of run
    run_from, which must match this census (member, part, plan, curve run, prefix, mode and switches).  Returns
    (dict round(log10 k, 4) -> census point, the 'resumed' record)."""
    hd, pts, note = checkpoint_load(name, run_from)

    def norm(pl):
        return [[str(a), round(float(b), 6)] for a, b in pl]
    sw = hd.get('dev_switches') or {}
    checks = dict(member=hd.get('member') == key, part=hd.get('part') == part,
                  plan=norm(hd.get('plan', [])) == norm(plan), curve_run=hd.get('curve_run') == curve_run,
                  prefix=hd.get('frozen_prefix_sha256') == ctx['prefix'], expected_sha=hd.get('expected_sha') == EXPECTED_SHA,
                  dry_run=bool(hd.get('dry_run')) == DRY, no_sigma=bool(sw.get('MSIG_NO_SIGMA')) == NO_SIGMA,
                  grid=sw.get('MSIG_GRID') == GRID_ENV)
    bad = [k for k, v in checks.items() if not v]
    if bad:
        abort('the checkpoint of run %d does not match this census: %s' % (run_from, bad), 4)
    done = {round(float(cp['logk']), 4): cp for cp in pts}
    src = hd.get('source_sha256') or {}
    rec = dict(from_run=run_from, points_from_checkpoint=sorted(done), checkpoint_source_sha256=src,
               source_differs=bool(src != ctx['source_sha256']), torn_line=note,
               note='DEVIATION (round 2, finding 10): census points taken from the checkpoint of run %d' % run_from)
    return done, rec


CONTROL_KEYS = ('K1', 'K2', 'K3', 'K4', 'K5', 'K6', 'K7', 'K8', 'K9', 'K10', 'K11', 'K11b', 'K12', 'K13', 'K14')


def require_controls(ctx):
    """Rule 0.2.5: the controls record of the same run number and prefix records every control passing, and was made
    by the same msig_common.py.  A dry run checks the dry controls record the same way."""
    p = out_path('msig_controls_run%d.json' % ctx['run'])
    if not p.exists():
        abort('%s not found: run msig_controls.py --run %d first' % (p.name, ctx['run']), 4)
    rec = json.loads(p.read_text(encoding='ascii'))
    same_src = rec.get('source_sha256', {}).get('msig_common.py') == ctx['source_sha256'].get('msig_common.py')
    each = {k: bool(rec.get('controls', {}).get(k, {}).get('ok') is True) for k in CONTROL_KEYS}
    ok = (rec.get('run') == ctx['run'] and rec.get('frozen_prefix_sha256') == ctx['prefix']
          and rec.get('expected_sha') == EXPECTED_SHA and rec.get('all_ok') is True and all(each.values())
          and same_src and bool(rec.get('dry_run')) == DRY)
    say('control gate (run %d): all_ok %s ; each %s ; same prefix %s ; same msig_common.py %s ; dry flag %s'
        % (ctx['run'], rec.get('all_ok'), each, rec.get('frozen_prefix_sha256') == ctx['prefix'], same_src,
           rec.get('dry_run')))
    if not ok:
        abort('the controls record of run %d does not show every control passing for this prefix and code: the run is '
              'BROKEN (every label INCONCLUSIVE)' % ctx['run'], 4)
    return rec
