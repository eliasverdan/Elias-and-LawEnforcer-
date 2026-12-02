"""baul_common.py -- Test BAU-L (protocol SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md): pins, start-up,
development guards, the doublet rules (the type-II coefficient vt = (P^2 on fermions)(P^2 on X) w_BAU |w_L/w_d|^2 from the
X_L vev, with the two co-decisive X-parity declarations: L-II (X-parity P, vt < 0) and L-II+ (X-parity P o Z2^L, vt > 0);
the chart ceiling vt_ceil (y_t^PS(m_R) <= sqrt(4 pi)); the EFT type-II vertex f = 1), run-time overrides of frozen Test
BAU module names (VT_HI, vt_chart, _vt_mp, M_DELTA, eps_total, S_SCAN, IN['cap'], and passes during the RV-YT1 label),
the per-point doublet quantities (w_L, sin^2 theta, tan theta, y_t^PS, mu_Phi/(kappa_L w_d)), the job runner, the labels
(Test BAU's per card; the L-II union of L-II and its sub-scans L-II-U and L-II-Y; the pooled labels of V3-L and V-capG
with the L-II union and of V6-L with the L-II union and L-II+; RV-YT1 over the y_t^PS <= 1 points of each union; the
doublet-content label = the better of L-II and L-II+, with its sub-flags; EW-DOMINATED, CEILING, TUNE-EDGE), the verdict
line and card F-L.  The Test BAU scripts bau_common.py and bau_run.py are imported unchanged (their sha256 is pinned).

Status: NOT FROZEN.  EXPECTED_L_SHA = 'TO_BE_FROZEN' makes every script refuse a real run; the development modes
BAUL_DRY=1 (controls and runs; output only to SR/notes/test_bau_l_2026-09-30/dry/) and BAUL_DRY=1 BAUL_SYNTH=1 (the run on
a synthetic texture at tiny sizes) are allowed (protocol rule 7)."""
import os
import sys
import json
import math
import time
import argparse
import platform
import pathlib
import traceback

import bau_common as B          # sets the environment pins and the power-throttling opt-out before numpy
import bau_run as R

np = B.np
mp = B.mp
say, hdr = B.say, B.hdr

SR = pathlib.Path(__file__).resolve().parent.parent
NOTES = SR / "studies/test_bau_l_2026-09-30"
PROTO_L = SR / 'RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md'
DRAFT_L = NOTES / 'protocol_draft_v4.txt'          # prefix source of the dry-run C0 if the protocol file is absent
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_L_SHA = '1ac71075bad30068f79052ccf57fb20816e229fb743f3dc32881ce1a071df50f'
TESTBAU_PREFIX = '2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63'
PINS = {'bau_common.py': '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da',
        'bau_controls.py': 'ea33a0eaf0dc0d581376a7ebaabbbec90e0251c08901f1418124d5e28e93b66d',
        'bau_run.py': 'ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621'}
RUN1_JSON = SR / 'results' / 'bau_run_run1.json'
RUN1_SHA = 'bac736816bc79ae52d68735c11b1d58250c82f95a0a2cf911837d21cd82df886'

# ---- declared constants (protocol sec. 0.4, 1.4, 2, 3, 0.6) -----------------------------------------------------
W_BAU = B.IN['w']                          # Test BAU's w (M_WR = g_R w/sqrt2); G = M_R/w_BAU in every frozen code path
W_D = math.sqrt(2.0) * W_BAU               # the doublet carrier's w (M_WR = g_R w_d/2) = 2 M_WR/g_R
V174 = B.V_EW                              # 174 GeV (Test BAU: h = m_D/v)
V246 = math.sqrt(2.0) * V174               # v in M_W = g v/2
VT_EW = V246 ** 2 / (2 * W_BAU)            # = 174^2/w_BAU = 2.5623822e-10 GeV: |vt| = w_L^2/(2 w_BAU) < v^2/(2 w_BAU)
MT_MR = float(B.IN['MD'][2])               # m_t(m_R) = 79.823 GeV (DIP's T0 Dirac mass, dip_run.json via Test BAU's K0)
YT_PERT = math.sqrt(4 * math.pi)           # the decisive ceiling: y_t^PS(m_R) <= sqrt(4 pi)
SIN2_PERT = 1.0 - (MT_MR / (V174 * YT_PERT)) ** 2           # = 0.9832525059135196
VT_CEIL = min(VT_EW * (1.0 - B.U_EPS), SIN2_PERT * VT_EW)   # = 0.98325 vt_EW = 2.519468732009486e-10 GeV
VT_HI_L = math.log10(VT_CEIL)              # chart ceiling (L-II, L-II+ with w sigma_1^2/4, V3-L, V4-L, V-capG, V6-L)
SIN2_YT1 = 1.0 - (MT_MR / V174) ** 2       # RV-YT1: y_t^PS(m_R) = m_t(m_R)/(174 cos theta) <= 1  <=>  sin^2 <= 0.789545
VT_YT1 = min(VT_EW * (1.0 - B.U_EPS), SIN2_YT1 * VT_EW)     # = 2.0231e-10 GeV: chart ceiling of the sub-scan L-II-Y
VT_HI_Y = math.log10(VT_YT1)
UNTUNED_K = (B.TUNE ** 2 - 1.0) / 4.0      # = 24.75: vt < 0 has Delta = sqrt(1 + 4|vt|/(w sigma_1^2)) <= 10 iff
#                                            |vt| <= 24.75 w sigma_1^2 (the chart edge of the sub-scan L-II-U)
SIN2_EWDOM = 0.5                           # EW-DOMINATED: sin^2 theta > 1/2 at every strict pass of every PASS history
YT_FLAG, CEIL_FRAC = 2.0, 0.9              # CEILING: every strict pass has y_t^PS > 2 or |vt| >= 0.9 vt_ceil
TUNE_EDGE = 9.0                            # TUNE-EDGE: every strict pass of every PASS history has Delta > 9
DELTA_GOOD = 5.0                           # reported: the number of strict passes with Delta <= 5
CAP = float(B.IN['cap'])                   # Test BAU's physical cap M_3 <= f_max w = 1.876547346944294e14 GeV
CAP_G = 2.0 * CAP                          # V-capG
S_SCAN_L = dict(A=20260930400000, B=20260930900000)
S_CTRL_L = 20260930960                     # controls: S_CTRL_L + 10 k
TYPED = dict(vt_EW=2.5623822129684784e-10, sin2_yt1=0.7895447824474986, w_d=1.670973580666771e14,
             cap_G=3.753094693888588e14, m_t=79.82319316226037, sin2_pert=0.9832525059135196,
             vt_ceil=2.519468732009486e-10, VT_HI_L=-9.598691027107778, vt_yt1=2.0231155068855378e-10,
             untuned_k=24.75, sin2_yt2=0.9473861956118746, sin2_ceilfrac=0.8849272553221676,
             yt_ceilfrac=1.352364035274489, tune_edge=9.0, delta_good=5.0)   # the numbers typed in the protocol (sec. 0.4)
REPRO_TOL = 1e-9                           # F-L: recomputed heavy masses, m_1 and vt against the record (mpmath route)
CEIL_TOL = 1e-12                           # rule 5: a job raises on an exact point with |vt| > ceiling (1 + 1e-12)
NPROC = 8
SIZES_TINY = (8, 2, 2, 2, 1, ('A', 'B'))   # development (BAUL_SYNTH) and control C5
PARITY = {'L-II': 'X-parity P', 'L-II+': 'X-parity P o Z2^L'}

DRY = os.environ.get('BAUL_DRY') == '1'
SYNTH = os.environ.get('BAUL_SYNTH') == '1'
DRY_OUT = NOTES / 'dry'
OUT = DRY_OUT if DRY else B.RESULTS

# the frozen objects that the wrappers replace for the duration of a job (restored afterwards)
_ORIG = dict(VT_HI=B.VT_HI, M_DELTA=tuple(B.M_DELTA), eps_total=B.eps_total, S_SCAN=dict(B.S_SCAN), cap=CAP,
             passes=B.passes, vt_chart=B.vt_chart, _vt_mp=B._vt_mp)

IMPLEMENTATION_CHOICES = [
    'the Test BAU scripts are imported unchanged; VT_HI, vt_chart, _vt_mp, M_DELTA, eps_total, S_SCAN and IN[cap] are '
    'module names of bau_common set at run time inside the worker process for the duration of one job and restored '
    'afterwards; passes is swapped only inside the RV-YT1 label computation',
    'the EFT type-II vertex f = 1 is the frozen eps_total called with MDelta = None (its own f = 1 branch); M_DELTA is '
    'set to the single value m_R, the key of the central configuration, so the bracket has no M_Delta axis',
    'the chart of |vt| is the frozen vt_chart and _vt_mp with VT_HI = log10(vt_ceil), the y_t^PS <= sqrt(4 pi) ceiling '
    '(L-II-Y: log10 of the RV-YT1 threshold); L-II-U wraps vt_chart and _vt_mp for vt < 0 with the point-dependent edge '
    'min(vt_ceil, 24.75 w sigma_1^2 (1 - 1e-9)) in the frozen code\'s own form; a card keeps the eight classes of its '
    'sign (vt < 0: ids 0-7; L-II+: ids 8-15; V6-L: the eight branch classes of Test BAU\'s complex-vt card)',
    'w_L, sin^2 theta, tan theta, y_t^PS and mu_Phi/(kappa_L w_d) are computed from each exact point\'s |vt| and stored '
    'in its record under "doublet"; an exact point above its chart ceiling (1 + 1e-12), of the wrong sign, or TUNED in '
    'L-II-U raises (the job is INCOMPLETE)',
    'RV-YT1 is the frozen label_of with the frozen passes wrapped by the extra condition sin^2 theta <= 0.789545',
    'the union labels (L-II with L-II-U and L-II-Y; V3-L and V-capG pooled with the L-II union; V6-L pooled with the '
    'L-II union and L-II+; RV-YT1 over the y_t^PS <= 1 points of each union) follow Test BAU-S\'s union rule: PASS if a '
    'strict pass exists in the union, FINE-TUNED-ONLY if a pass, otherwise from the component labels; every labelled '
    'verdict records its strict passes with their source card',
    'best R_pass = min(R_lo, 2 R_core_lo) over the accepted, non-DL2, HIERARCHICAL, untuned exact points: such a point is '
    'a strict pass iff R_pass >= R_thr (Test BAU\'s pass rule)',
    'card F-L evaluates the recorded run-1 points with Test BAU\'s own chart (so vt is the recorded value) and the f = 1 '
    'vertex; its reproduction check compares the mpmath-route heavy masses of the exact evaluation with the record',
    'jobs run in a pool of worker processes, longest first; results do not depend on the pool size or the order',
]


# ==================================================================================================================
# pins, start-up, guards, records
# ==================================================================================================================


def prefix_hash(path):
    """(sha256 of the raw bytes up to and including the marker, marker count); (None, 0) if the file is missing."""
    p = pathlib.Path(path)
    if not p.exists():
        return None, 0
    data = p.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return B.hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def scan_seed_sets():
    """(this test's scan seeds, the superset of every scan seed Test BAU, BAU-E, BAU-S and BAU-D can have used)."""
    mine = set()
    for spec in job_specs():
        name, vi, kind, kw, sizes, sgn, cap, chart = spec
        ids = range(8, 16) if sgn > 0 else range(0, 8)
        for sk in ('A', 'B'):
            for cls in ids:
                for h in (0, 1):
                    mine.add(S_SCAN_L[sk] + 10000 * vi + 10 * cls + h)
    other = set()
    tb = dict(A=20260929000000, B=20260929500000)                 # Test BAU (cards 0-1, variants 0-7, draws 0-9)
    te = dict(A=20260929200000, B=20260929700000)                 # BAU-E (card 0, variants 0-1)
    ts = dict(A=20260930000000, B=20260930500000)                 # BAU-S (card 0, variants 0-4, draws 0-9)
    for base, cards, variants, draws in ((tb, (0, 1), range(8), range(10)), (te, (0,), range(2), (0,)),
                                         (ts, (0,), range(5), range(10))):
        for sk in ('A', 'B'):
            for c in cards:
                for v in variants:
                    for d in draws:
                        for cls in range(16):
                            for h in (0, 1):
                                other.add(base[sk] + 100000 * c + 10000 * v + 1000 * d + 10 * cls + h)
    for base in (20260930200000, 20260930700000, 20260930300000, 20260930800000):   # BAU-D stages 1, 2 (56 cells)
        for cell in range(56):
            for cls in range(16):
                for h in (0, 1):
                    other.add(base + 1000 * cell + 10 * cls + h)
    return mine, other


def pins_check(log=say):
    """C0: this protocol's prefix, the Test BAU prefix, the Test BAU scripts, the run-1 record, Test BAU's K0, the
    derived constants and the seeds."""
    h, n = prefix_hash(PROTO_L)
    ok_l = (n == 1 and h == EXPECTED_L_SHA)
    src = PROTO_L
    if DRY and not ok_l:
        src = PROTO_L if PROTO_L.exists() else DRAFT_L
        h, n = prefix_hash(src)
        ok_l = (n == 1)
        log('C0 [DRY] protocol not frozen (EXPECTED_L_SHA = %s): prefix of %s: markers %d, sha256 %s -> %s'
            % (EXPECTED_L_SHA, src.name, n, h, 'marker unique' if ok_l else 'MARKER PROBLEM'))
    else:
        log('C0 Test BAU-L prefix: marker occurrences %d ; sha256 %s ; expected %s -> %s'
            % (n, h, EXPECTED_L_SHA, 'MATCH' if ok_l else 'MISMATCH'))
    hb, nb = B.protocol_prefix_hash()
    ok_b = (nb == 1 and hb == TESTBAU_PREFIX == B.EXPECTED_PREFIX_SHA)
    log('C0 Test BAU prefix: %s -> %s' % (hb, 'MATCH' if ok_b else 'MISMATCH'))
    ok_f = True
    for f, sha in PINS.items():
        got = B.sha256_file(SR / 'scripts' / f)
        ok_f &= (got == sha)
        log('C0 %-16s sha256 %s -> %s' % (f, got, 'MATCH' if got == sha else 'MISMATCH'))
    got = B.sha256_file(RUN1_JSON) if RUN1_JSON.exists() else None
    ok_j = (got == RUN1_SHA)
    log('C0 %-24s sha256 %s -> %s' % (RUN1_JSON.name, got, 'MATCH' if ok_j else 'MISMATCH'))
    k0 = B.k0_check(log)
    rows = [('w_d = 2 M_WR/g_R (typed, sec. 0.4)', 2 * B.M_WR / B.G_R, TYPED['w_d']),
            ('vt_EW = v^2/(2 w_BAU) (typed)', VT_EW, TYPED['vt_EW']),
            ('sin^2 max of RV-YT1 (typed)', SIN2_YT1, TYPED['sin2_yt1']),
            ('cap of V-capG = 2 f_max w (typed)', 2 * B.IN['fmax'] * B.IN['w'], TYPED['cap_G']),
            ('m_t(m_R) = T0 Dirac mass 3 (typed)', MT_MR, TYPED['m_t']),
            ('sin^2 of the ceiling y_t^PS = sqrt(4 pi) (typed)', SIN2_PERT, TYPED['sin2_pert']),
            ('chart ceiling vt_ceil (typed)', VT_CEIL, TYPED['vt_ceil']),
            ('VT_HI_L = log10 vt_ceil (typed)', VT_HI_L, TYPED['VT_HI_L']),
            ('L-II-Y ceiling = RV-YT1 threshold (typed)', VT_YT1, TYPED['vt_yt1']),
            ('L-II-U edge factor (TUNE^2 - 1)/4 (typed)', UNTUNED_K, TYPED['untuned_k']),
            ('CEILING: sin^2 at y_t^PS = 2 (typed)', 1.0 - (MT_MR / (YT_FLAG * V174)) ** 2, TYPED['sin2_yt2']),
            ('CEILING: sin^2 at 0.9 vt_ceil (typed)', CEIL_FRAC * VT_CEIL / VT_EW, TYPED['sin2_ceilfrac']),
            ('CEILING: y_t^PS at 0.9 vt_ceil (typed)', doublet_of(CEIL_FRAC * VT_CEIL)['y_t_PS'], TYPED['yt_ceilfrac']),
            ('TUNE-EDGE threshold on Delta (typed)', TUNE_EDGE, TYPED['tune_edge']),
            ('reported Delta count threshold (typed)', DELTA_GOOD, TYPED['delta_good'])]
    ok_c = True
    for name, a, b in rows:
        rel = abs(a - b) / abs(b)
        ok_c &= rel <= 1e-12
        log('C0 constant %-44s %.16e (typed %.16e) rel %.1e' % (name, a, b, rel))
    log('C0 vt_EW = %.10e GeV ; vt_ceil %.10e GeV (y_t^PS = sqrt(4 pi), sin^2 %.10f ; below vt_EW (1 - 1e-9): %s) ; '
        'L-II-Y ceiling %.10e GeV (sin^2 %.6f)' % (VT_EW, VT_CEIL, SIN2_PERT, VT_CEIL < VT_EW * (1 - B.U_EPS), VT_YT1,
                                                   SIN2_YT1))
    mine, other = scan_seed_sets()
    mine7 = mine | {s + 7 for s in mine}
    other7 = other | {s + 7 for s in other}
    ctrl = {S_CTRL_L + 10 * k for k in range(8)} | {S_CTRL_L + 15}          # + 15: C1 (d) (iii)
    ctrl_other = {20260929000 + 10 * k for k in range(18)} | {20260929000 + 5000 + k for k in range(10)} | \
        {20260929900 + 10 * k for k in range(10)} | {20260930900 + 10 * k for k in range(6)} | \
        {20260930900 + 20000 + k for k in range(6000)}
    n_expect = 32 * len(job_specs())
    ok_s = (len(mine) == n_expect) and not (mine7 & other7) and not (ctrl & ctrl_other)
    log('C0 scan seeds: %d (%d jobs x 8 classes x 2 keys x 2 histories), disjoint (with the calibration offsets +7) '
        'from Test BAU, BAU-E, BAU-S and BAU-D: %s ; control seeds disjoint: %s'
        % (len(mine), len(job_specs()), not (mine7 & other7), not (ctrl & ctrl_other)))
    ok = ok_l and ok_b and ok_f and ok_j and k0['pass'] and ok_c and ok_s
    log('C0: %s%s' % ('PASS' if ok else 'FAIL', ' [DRY: prefix not pinned]' if DRY else ''))
    return dict(pass_=bool(ok), l_prefix=h, l_prefix_source=src.name, testbau_prefix=hb, scripts_ok=bool(ok_f),
                run1_json=got, k0_pass=bool(k0['pass']), constants_ok=bool(ok_c), seeds_ok=bool(ok_s), dry=DRY)


def guard_out():
    """Protocol rule 7: a dry run writes only into SR/notes/test_bau_l_2026-09-30/dry, a real run only into SR/results;
    a real run needs the frozen prefix."""
    if DRY and OUT.resolve() == B.RESULTS.resolve():
        print('ABORT: BAUL_DRY=1 must not write into SR/results', flush=True)
        sys.exit(5)
    if not DRY and OUT.resolve() != B.RESULTS.resolve():
        print('ABORT: a real run writes into SR/results only', flush=True)
        sys.exit(5)
    if not DRY and (SYNTH or EXPECTED_L_SHA == 'TO_BE_FROZEN'):
        print('ABORT: %s' % ('BAUL_SYNTH needs BAUL_DRY' if SYNTH else
                             'the protocol is not frozen (EXPECTED_L_SHA = TO_BE_FROZEN): a real run is refused; '
                             'development runs need BAUL_DRY=1'), flush=True)
        sys.exit(5)


def startup(name):
    guard_out()
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = args.run
    OUT.mkdir(parents=True, exist_ok=True)
    log_path = OUT / ('baul_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept: rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='utf-8', newline='\n', buffering=1)
    sys.stdout = B._Tee(sys.stdout, fh)
    sys.stderr = B._Tee(sys.stderr, fh)
    hdr('Test BAU-L -- baul_%s.py -- run %d -- started %s%s' % (
        name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
        (' -- DRY RUN (pre-freeze development%s)' % (', SYNTHETIC texture' if SYNTH else '')) if DRY else ''))
    say('log: %s' % log_path)
    say('python %s (%s) ; power throttling of this process off: %s' % (platform.python_version(), sys.executable,
                                                                        B.POWER_THROTTLING_OFF))
    pins = pins_check(say)
    shas = {}
    for f in (pathlib.Path(sys.argv[0]).resolve(), pathlib.Path(__file__).resolve()):
        shas[f.name] = B.sha256_file(f)
        say('source_sha256 %s = %s (recorded)' % (f.name, shas[f.name]))
    say('IMPLEMENTATION CHOICES: ' + ' | '.join(IMPLEMENTATION_CHOICES))
    if not pins['pass_'] and not DRY:
        B.abort('C0 fails at start-up: Test BAU-L: BROKEN')
    return dict(name=name, run=run, log_path=str(log_path), pins=pins, source_sha256=shas, t0=time.time())


def save(ctx, obj):
    rec = dict(obj)
    rec.update(run=ctx['run'], frozen_prefix_sha256=EXPECTED_L_SHA, testbau_prefix_sha256=TESTBAU_PREFIX,
               source_sha256=ctx['source_sha256'], pins=ctx['pins'], elapsed_s=time.time() - ctx['t0'],
               written=time.strftime('%Y-%m-%d %H:%M:%S'), dry_run=DRY, synthetic=SYNTH)
    txt = json.dumps(B._jsonable(rec), indent=1)
    paths = [OUT / ('baul_%s.json' % ctx['name']), OUT / ('baul_%s_run%d.json' % (ctx['name'], ctx['run']))]
    for p in paths:
        p.write_text(txt, encoding='utf-8')
    say('JSON written: %s' % ', '.join(str(p) for p in paths))


CONTROL_NAMES = ('C0', 'C1', 'C2', 'C3', 'C4', 'C5')


def require_controls(run):
    p = OUT / 'baul_controls.json'
    if not p.exists():
        B.abort('baul_controls.json not found in %s: run baul_controls.py --run %d first' % (OUT, run))
    rec = json.loads(p.read_text(encoding='utf-8'))
    ok = (rec.get('run') == run and rec.get('frozen_prefix_sha256') == EXPECTED_L_SHA and rec.get('all_pass') is True
          and all(rec.get('controls', {}).get(k, {}).get('pass') is True for k in CONTROL_NAMES)
          and rec.get('dry_run') is DRY)
    say('control gate (run %d): all_pass = %s ; %s' % (run, rec.get('all_pass'), 'ok' if ok else 'NOT SATISFIED'))
    if not ok and not DRY:
        B.abort('a control failed or is missing, or another run/prefix: Test BAU-L: BROKEN')
    return rec


# ==================================================================================================================
# the doublet rules (protocol sec. 1)
# ==================================================================================================================


def eps_total_f1(e1, e2, M, dil, MDelta):
    """The EFT type-II vertex: the frozen eps_total with MDelta = None, its f = 1 branch (Test BAU sec. 1.6 at
    y -> infinity).  The M_Delta argument is ignored."""
    return _ORIG['eps_total'](e1, e2, M, dil, None)


def vt_chart_U(kind, sgn, uvt, uth, sig1, w):
    """L-II-U: for real vt < 0, Test BAU's chart with the point-dependent edge min(vt_ceil, 24.75 w sigma_1^2 (1 - 1e-9))
    (the frozen s > 0 branch's form with the untuned edge); every other chart is the frozen one."""
    if kind != 'R' or sgn > 0:
        return _ORIG['vt_chart'](kind, sgn, uvt, uth, sig1, w)
    n = len(sig1)
    with np.errstate(divide='ignore'):
        hi = np.minimum(np.full(n, B.VT_HI), np.log10(UNTUNED_K * w * np.asarray(sig1) ** 2 * (1.0 - B.U_EPS)))
    ex = hi > B.VT_LO
    uu = np.clip(uvt, 0.0, 1.0 - B.U_EPS)
    avt = np.where(ex, 10 ** (B.VT_LO + uu * (np.where(ex, hi, B.VT_LO + 1) - B.VT_LO)), 0.0)
    return sgn * avt + 0j, ex, np.ones(n), 10 ** hi


def _vt_mp_U(spec, sig1, wm):
    """L-II-U in mpmath (the frozen _vt_mp otherwise)."""
    if spec[0] != 'R' or spec[1] > 0:
        return _ORIG['_vt_mp'](spec, sig1, wm)
    sgn, uvt = spec[1], min(max(float(spec[2]), 0.0), 1 - B.U_EPS)
    hi = min(mp.mpf(B.VT_HI), mp.log10(mp.mpf(UNTUNED_K) * wm * sig1 ** 2 * (1 - mp.mpf(B.U_EPS))))
    if hi <= B.VT_LO:
        return None
    return sgn * mp.power(10, B.VT_LO + mp.mpf(uvt) * (hi - B.VT_LO))


CHART_CEIL = {'L': VT_CEIL, 'U': VT_CEIL, 'Y': VT_YT1}


def install(chart='L', vertex='f1', cap=None, scan=True):
    """Set the overridden module names of bau_common: chart 'L' (VT_HI = log10 vt_ceil), 'U' (L plus the untuned edge),
    'Y' (VT_HI = log10 of the RV-YT1 threshold) or 'BAU' (frozen); vertex 'f1' (EFT, one configuration) or 'band'
    (frozen M_Delta band); the cap; this test's scan seeds."""
    B.VT_HI = {'L': VT_HI_L, 'U': VT_HI_L, 'Y': VT_HI_Y}.get(chart, _ORIG['VT_HI'])
    B.vt_chart = vt_chart_U if chart == 'U' else _ORIG['vt_chart']
    B._vt_mp = _vt_mp_U if chart == 'U' else _ORIG['_vt_mp']
    if vertex == 'f1':
        B.eps_total = eps_total_f1
        B.M_DELTA = (B.IN['mR'],)
    else:
        B.eps_total = _ORIG['eps_total']
        B.M_DELTA = _ORIG['M_DELTA']
    B.IN['cap'] = CAP if cap is None else float(cap)
    B.S_SCAN = dict(S_SCAN_L) if scan else dict(_ORIG['S_SCAN'])


def restore():
    B.VT_HI = _ORIG['VT_HI']
    B.vt_chart = _ORIG['vt_chart']
    B._vt_mp = _ORIG['_vt_mp']
    B.M_DELTA = _ORIG['M_DELTA']
    B.eps_total = _ORIG['eps_total']
    B.IN['cap'] = _ORIG['cap']
    B.S_SCAN = dict(_ORIG['S_SCAN'])
    B.passes = _ORIG['passes']


def state():
    return dict(VT_HI=B.VT_HI, vt_chart=B.vt_chart.__name__, _vt_mp=B._vt_mp.__name__, M_DELTA=list(B.M_DELTA),
                eps_total=B.eps_total.__name__, cap=B.IN['cap'], S_SCAN=dict(B.S_SCAN), passes=B.passes.__name__)


def is_restored():
    return bool(B.VT_HI == _ORIG['VT_HI'] and B.vt_chart is _ORIG['vt_chart'] and B._vt_mp is _ORIG['_vt_mp']
                and tuple(B.M_DELTA) == _ORIG['M_DELTA'] and B.eps_total is _ORIG['eps_total']
                and B.IN['cap'] == _ORIG['cap'] and B.S_SCAN == _ORIG['S_SCAN'] and B.passes is _ORIG['passes'])


def doublet_of(avt):
    """Per-point doublet quantities from |vt| (sec. 1.4): w_L = sqrt(2 w_BAU |vt|), sin^2 theta = w_L^2/v^2 = |vt|/vt_EW,
    tan theta, y_t^PS(m_R) = m_t(m_R)/(174 cos theta), and mu_Phi/(kappa_L w_d) = tan theta/sqrt2 (sec. 1.3's
    normalisation: canonical neutral components, <phi_1^0> = kappa/sqrt2 carrying the bidoublet vev, m_chi^2 =
    kappa_L w_d^2/2; Test LR D7's normalisation gives tan theta/2)."""
    avt = float(avt)
    sin2 = avt / VT_EW
    yt = MT_MR / (V174 * math.sqrt(1.0 - sin2)) if sin2 < 1.0 else math.inf
    tan = math.sqrt(sin2 / (1.0 - sin2)) if sin2 < 1.0 else math.inf
    near = avt >= CEIL_FRAC * VT_CEIL
    return dict(w_L=math.sqrt(2.0 * W_BAU * avt), sin2=sin2, y_t_PS=yt, tan_theta=tan,
                mu_over_kLwd=tan / math.sqrt(2.0), inside_edge=bool(avt < VT_EW),
                inside_L=bool(avt <= VT_CEIL * (1 + CEIL_TOL)), yt_le_1=bool(sin2 <= SIN2_YT1),
                yt_le_sqrt4pi=bool(yt <= YT_PERT * (1 + CEIL_TOL)),
                yt_bin=('le1' if sin2 <= SIN2_YT1 else ('1to2' if yt <= YT_FLAG else 'gt2')),
                near_ceiling=bool(near), ceiling_point=bool(yt > YT_FLAG or near),
                ew_dominated=bool(sin2 > SIN2_EWDOM))


def annotate(res, sgn, chart):
    """Adds the doublet record to every exact point; raises on a point of the wrong sign (0 for the complex card V6-L),
    above its chart ceiling (1 + 1e-12), or TUNED in the untuned sub-scan L-II-U (the charts make all three
    impossible)."""
    ceil = CHART_CEIL[chart]
    for e in res['exact']:
        if e.get('sgn') != sgn:
            raise RuntimeError('exact point of the wrong sign (%s) in a card of sign %+d' % (e.get('sgn'), sgn))
        if not (float(e['avt']) <= ceil * (1 + CEIL_TOL)):
            raise RuntimeError('exact point at |vt| = %.10e above the chart ceiling %.10e' % (float(e['avt']), ceil))
        if chart == 'U' and e.get('exists') and float(e.get('Delta', 1.0)) > B.TUNE * (1 + 1e-9):
            raise RuntimeError('TUNED exact point (Delta %.6f) in the untuned sub-scan' % float(e['Delta']))
        e['doublet'] = doublet_of(e['avt'])
    return res


def passes_yt1(e, tune=B.TUNE, hier_key='hierarchical', seq=False):
    """RV-YT1: the frozen pass rule and sin^2 theta <= 1 - (m_t(m_R)/174)^2."""
    p, g = _ORIG['passes'](e, tune, hier_key, seq)
    d = e.get('doublet') or doublet_of(e['avt'])
    return bool(p) and d['sin2'] <= SIN2_YT1, g


def _clean_reasons(rs):
    """Unique reasons in order; 'near-miss' (Test BAU's "no other reason") is dropped when another reason is present."""
    out = []
    for r in rs:
        if r not in out:
            out.append(r)
    if len(out) > 1 and 'near-miss' in out:
        out.remove('near-miss')
    return out


def label_yt1(res):
    """RV-YT1 label with the frozen label_of (passes wrapped); THEORY-LIMITED gets the reason 'yt' first when some
    accepted point passes under the frozen rule but not under RV-YT1 ('near-miss' is then dropped)."""
    B.passes = passes_yt1
    try:
        lab, dg = B.label_of(res)
    finally:
        B.passes = _ORIG['passes']
    reasons = []
    if lab == 'THEORY-LIMITED':
        acc = [e for e in res['exact'] if e.get('accepted')]
        reasons = _clean_reasons((['yt'] if any(_ORIG['passes'](e)[0] for e in acc) else []) +
                                 B.theory_limited_reasons(res))
    return lab, dg, reasons


# ==================================================================================================================
# jobs (protocol sec. 2)
# ==================================================================================================================


def job_specs():
    """(name, variant index, card kind, card keywords, sizes, sign of vt (0: complex), cap, chart).  The job keys of the
    records are '<name>|<history>'."""
    return [('L-II', 0, 'R', dict(), R.SIZES['primary'], -1, CAP, 'L'),
            ('L-II+', 1, 'R', dict(), R.SIZES['primary'], +1, CAP, 'L'),
            ('V3-L', 2, 'R', dict(free_osc=True), R.SIZES['variant'], -1, CAP, 'L'),
            ('V4-L', 3, 'R', dict(order='IO'), R.SIZES['variant'], -1, CAP, 'L'),
            ('V-capG', 4, 'R', dict(), R.SIZES['primary'], -1, CAP_G, 'L'),
            ('V6-L', 5, 'C', dict(), R.SIZES['primary'], 0, CAP, 'L'),
            ('L-II-U', 6, 'R', dict(), R.SIZES['variant'], -1, CAP, 'U'),
            ('L-II-Y', 7, 'R', dict(), R.SIZES['variant'], -1, CAP, 'Y')]


def synth_kw():
    """The synthetic texture of the development runs and of C5: Haar V_L (seed S_CTRL_L + 50), D = (2e-3, 1, 60) GeV."""
    return dict(VLbase=B.haar_unitary(np.random.default_rng(S_CTRL_L + 50)), D=np.array([2e-3, 1.0, 60.0]))


def expected_seeds(vi, sgn, hist):
    ids = range(8, 16) if sgn > 0 else range(0, 8)
    h = 0 if hist == 'H1' else 1
    return {S_SCAN_L[sk] + 10000 * vi + 10 * cls + h for sk in ('A', 'B') for cls in ids}


def job_cost(task):
    idx, name, vi, kind, kw, sizes, sgn, cap, chart, hist = task
    m, npol, nex, nover, ncal, seeds = sizes
    per = npol * 1.3 + (nex + ncal) * (5.0 if hist == 'H1' else 2.5) + 2 ** m * 3e-5
    return len(seeds) * (8 * per + nover * 3.0) * (2 if kw.get('free_osc') else 1)


def rng_of(recs, key, scale=1.0):
    v = [e[key] for e in recs if e.get(key) is not None]
    return (min(v) * scale, max(v) * scale) if v else None


def strict_ranges(strict, T_c, kind='R'):
    """Ranges and counts over a list of strict passes (protocol sec. 3)."""
    d = dict(n_strict=len(strict))
    if not strict:
        return d
    for k in ('ml', 'Sigma', 'mbb', 'Delta', 'delta', 's23', 'avt'):
        d[k] = rng_of(strict, k)
    if kind == 'C':
        d['vt'] = None
        d['thvt'] = rng_of(strict, 'thvt')
        d['window'] = rng_of(strict, 'window')
    else:
        vts = [e['sgn'] * e['avt'] for e in strict]
        d['vt'] = (min(vts), max(vts))
    for k in ('sin2', 'w_L', 'y_t_PS', 'tan_theta', 'mu_over_kLwd'):
        v = [e['doublet'][k] for e in strict]
        d[k] = (min(v), max(v))
    d['n_ew_dominated'] = sum(1 for e in strict if e['doublet']['ew_dominated'])
    d['n_yt_le_1'] = sum(1 for e in strict if e['doublet']['yt_le_1'])
    d['n_yt_bins'] = {b: sum(1 for e in strict if e['doublet']['yt_bin'] == b) for b in ('le1', '1to2', 'gt2')}
    d['n_ceiling_points'] = sum(1 for e in strict if e['doublet']['ceiling_point'])
    d['n_delta_le_5'] = sum(1 for e in strict if float(e['Delta']) <= DELTA_GOOD)
    d['n_tune_edge'] = sum(1 for e in strict if float(e['Delta']) > TUNE_EDGE)
    md = [e['M'][e['dominant']] for e in strict if e.get('dominant') is not None]
    d['M_dom'] = (min(md), max(md)) if md else None
    d['z_dom'] = (min(m / T_c for m in md), max(m / T_c for m in md)) if md else None
    d['classes'] = sorted({int(e['cls']) for e in strict})
    return d


def untuned_hier(e):
    return bool(e.get('hierarchical')) and float(e.get('Delta', 1.0)) <= B.TUNE


def r_pass(e):
    """min(R_lo, 2 R_core_lo): an accepted, non-DL2, HIERARCHICAL, untuned point is a strict pass iff r_pass >= R_thr
    (Test BAU's pass rule: R_lo >= R_thr and R_core_lo >= R_thr/2)."""
    return min(float(e['R_lo']), 2.0 * float(e['R_core_lo']))


def best_r_pass(points, cond=None):
    """The largest r_pass over the accepted, non-DL2, HIERARCHICAL, untuned points that satisfy cond (None if none)."""
    v = [r_pass(e) for e in points if e.get('accepted') and not e.get('DL2') and untuned_hier(e)
         and (cond is None or cond(e))]
    return max(v) if v else None


def job_extra(res, T_c, kind='R'):
    allx = res['exact']
    ex = [e for e in allx if e.get('accepted')]
    passing = [e for e in ex if B.passes(e)[0]]
    strict = [e for e in passing if B.passes(e)[1]]
    lab_yt, dg_yt, reasons_yt = label_yt1(res)
    out = dict(kind=kind, n_exact=len(allx), n_accepted=len(ex), n_passing=len(passing), n_strict=len(strict),
               label_RV_YT1=lab_yt, RV_YT1_reasons=reasons_yt, RV_YT1_diagnostics=dg_yt,
               strict=strict_ranges(strict, T_c, kind),
               max_abs_vt=max((float(e['avt']) for e in allx), default=0.0),
               n_outside_ceiling=sum(1 for e in allx if not e['doublet']['inside_L']),
               n_tuned_accepted=sum(1 for e in ex if float(e.get('Delta', 1.0)) > B.TUNE),
               sin2_range_accepted=(rng_of([e['doublet'] for e in ex], 'sin2') if ex else None),
               best_R_pass=best_r_pass(allx),
               best_R_pass_yt_le_1=best_r_pass(allx, lambda e: e['doublet']['yt_le_1']),
               seeds={int(s['seed']) for s in res['stats']}, classes={int(s['cls']) for s in res['stats']})
    if strict:
        b = max(strict, key=lambda e: e['R_lo'])
        out['best_strict'] = dict(R_lo=b['R_lo'], R_hi=b['R_hi'], R_core_lo=b['R_core_lo'], cls=b['cls'],
                                  avt=b['avt'], vt=(None if kind == 'C' else b['sgn'] * b['avt']),
                                  thvt=(b.get('thvt') if kind == 'C' else None), ml=b['ml'], Sigma=b['Sigma'],
                                  mbb=b['mbb'], M=b['M'], Delta=b['Delta'], doublet=b['doublet'],
                                  z_dom=(b['M'][b['dominant']] / T_c if b.get('dominant') is not None else None))
    return out


def run_l_job(task):
    """One card-history job of sec. 2 inside a worker process: the doublet overrides are installed for the job and
    restored afterwards."""
    idx, name, vi, kind, kw, sizes, sgn, cap, chart, hist = task
    t0 = time.time()
    lines = []
    try:
        install(chart, 'f1', cap)
        during = state()
        card = B.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history=hist, **kw)
        card.classes = [c for c in card.classes if c[1] == sgn]
        res = B.run_card(card, R._TABS, 0, vi, 0, sizes, log=lines.append)
        annotate(res, sgn, chart)
        summary = R.summarise('%s %s' % (name, hist), res, log=lines.append)
        extra = job_extra(res, card.T_c, kind)
        extra['state_during'] = during
        extra['chart'] = chart
        exp = expected_seeds(vi, sgn, hist)
        if extra['seeds'] != exp:
            raise RuntimeError('scan seeds of the job differ from the protocol (rule 4)')
        lines.append('  %s %s: RV-YT1 %s ; strict %d (EW-dominated %s, y_t bins %s, ceiling points %s, Delta %s, '
                     'Delta <= 5 %s, Delta > 9 %s) ; max |vt| %.10e GeV (chart ceiling %.10e) ; sin^2 of accepted '
                     'points %s ; best R_pass (hierarchical untuned) %s, y_t <= 1 %s'
                     % (name, hist, lab_yt1_str(extra), extra['n_strict'], extra['strict'].get('n_ew_dominated'),
                        extra['strict'].get('n_yt_bins'), extra['strict'].get('n_ceiling_points'),
                        fmt_range(extra['strict'].get('Delta'), f='%.9g'), extra['strict'].get('n_delta_le_5'),
                        extra['strict'].get('n_tune_edge'), extra['max_abs_vt'], CHART_CEIL[chart],
                        fmt_range(extra['sin2_range_accepted'], f='%.10g'), fmt_num(extra['best_R_pass']),
                        fmt_num(extra['best_R_pass_yt_le_1'])))
    except Exception:
        lines.append('JOB FAILED: ' + ' | '.join(traceback.format_exc().strip().splitlines()))
        return idx, None, None, None, lines, time.time() - t0
    finally:
        restore()
    return idx, res, summary, extra, lines, time.time() - t0


def lab_yt1_str(extra):
    r = extra.get('RV_YT1_reasons') or []
    return extra['label_RV_YT1'] + ('(%s)' % ','.join(r) if r else '')


# ==================================================================================================================
# labels and the verdict line (protocol sec. 3)
# ==================================================================================================================


def fmt_range(r, scale=1.0, f='%.3g'):
    if not r:
        return '-'
    return ('[' + f + ', ' + f + ']') % (r[0] * scale, r[1] * scale)


def fmt_num(x, f='%.3g'):
    return '-' if x is None else f % x


def better(l1, l2):
    return l1 if B.RANK[l1] >= B.RANK[l2] else l2


FLAG_KEYS = ('marginal', 'ew_dominated', 'ceiling', 'tune_edge')
UNION_CARDS = ('L-II', 'L-II-U', 'L-II-Y')        # L-II's label: the union of the card and its two sub-scans


def card_flags(pass_strict_lists):
    """EW-DOMINATED, CEILING and TUNE-EDGE over the strict passes of the PASS histories (a list of lists of strict
    passes): each holds iff it holds at every strict pass of every PASS history."""
    if not pass_strict_lists:
        return False, False, False
    ew = all(s and all(e['doublet']['ew_dominated'] for e in s) for s in pass_strict_lists)
    ce = all(s and all(e['doublet']['ceiling_point'] for e in s) for s in pass_strict_lists)
    te = all(s and all(float(e['Delta']) > TUNE_EDGE for e in s) for s in pass_strict_lists)
    return bool(ew), bool(ce), bool(te)


def strict_of(exacts, passfn=None):
    """The strict passes (pass and HIERARCHICAL and not TUNED) among the accepted exact points."""
    passfn = passfn or _ORIG['passes']
    out = []
    for e in exacts:
        if e.get('accepted'):
            p, g = passfn(e)
            if p and g:
                out.append(e)
    return out


def strict_records(pairs):
    """Compact records of strict passes [(source card, exact point)] (for the report and for Test S)."""
    return [dict(card=n, cls=int(e['cls']), u=e['u'], seed_key=e.get('seed_key'), R_lo=e['R_lo'], R_hi=e['R_hi'],
                 R_core_lo=e['R_core_lo'], avt=e['avt'], sgn=e['sgn'], thvt=e.get('thvt'), Delta=e['Delta'],
                 ml=e['ml'], Sigma=e['Sigma'], mbb=e['mbb'], M=e['M'], doublet=e['doublet']) for n, e in pairs]


def card_verdict(name, rH1, rH2):
    """A card's own labels: per history, primary (the better history), MARGINAL, the sub-flags, the rule variants, the
    strict ranges and the strict records."""
    s1, s2 = rH1['summary'], rH2['summary']
    x1, x2 = rH1['extra'], rH2['extra']
    v = {}
    for key, get in (('label', lambda s, x: s['label']), ('label_RV_HIER10', lambda s, x: s['label_RV_HIER10']),
                     ('label_RV_TUNE100', lambda s, x: s['label_RV_TUNE100']),
                     ('label_RV_SEQ', lambda s, x: s['label_RV_SEQ']), ('label_RV_YT1', lambda s, x: x['label_RV_YT1'])):
        l1, l2 = get(s1, x1), get(s2, x2)
        v[key] = dict(primary=better(l1, l2), H1=l1, H2=l2)
    v['marginal'] = bool((s1['label'] == 'PASS' and s1['marginal']) or (s2['label'] == 'PASS' and s2['marginal'])) \
        and not ((s1['label'] == 'PASS' and not s1['marginal']) or (s2['label'] == 'PASS' and not s2['marginal']))
    strict = {'H1': strict_of(rH1['res']['exact']), 'H2': strict_of(rH2['res']['exact'])}
    v['ew_dominated'], v['ceiling'], v['tune_edge'] = card_flags(
        [strict[h] for h, s in (('H1', s1), ('H2', s2)) if s['label'] == 'PASS'])
    v['reasons'] = dict(H1=s1.get('theory_limited_reasons', []), H2=s2.get('theory_limited_reasons', []))
    v['RV_YT1_reasons'] = dict(H1=x1.get('RV_YT1_reasons', []), H2=x2.get('RV_YT1_reasons', []))
    v['strict'] = dict(H1=x1['strict'], H2=x2['strict'])
    v['strict_records'] = {h: strict_records([(name, e) for e in strict[h]]) for h in ('H1', 'H2')}
    v['kind'] = x1.get('kind', 'R')
    return v


def pool_points(comps):
    """[(source card, exact point)] over the components [(card, job result)]."""
    return [(n, e) for n, r in comps for e in r['res']['exact']]


def history_union(comp_labels, pairs, passfn=None):
    """Test BAU-S's union rule for one history over pooled exact points [(card, point)]: PASS if some strict pass,
    FINE-TUNED-ONLY if some pass; with no pass, FAIL only if every component is FAIL or EMPTY with at least one FAIL, EMPTY
    only if all are EMPTY, otherwise THEORY-LIMITED if any component is THEORY-LIMITED, else SEARCH-LIMITED.  Returns
    (label, strict, passing) as lists of (card, point)."""
    passfn = passfn or _ORIG['passes']
    strict, passing = [], []
    for n, e in pairs:
        if e.get('accepted'):
            p, g = passfn(e)
            if p:
                passing.append((n, e))
                if g:
                    strict.append((n, e))
    if strict:
        return 'PASS', strict, passing
    if passing:
        return 'FINE-TUNED-ONLY', strict, passing
    vals = set(comp_labels)
    if vals <= {'FAIL', 'EMPTY'} and 'FAIL' in vals:
        lab = 'FAIL'
    elif vals == {'EMPTY'}:
        lab = 'EMPTY'
    elif 'THEORY-LIMITED' in vals:
        lab = 'THEORY-LIMITED'
    else:
        lab = 'SEARCH-LIMITED'
    return lab, strict, passing


UNION_KEYS = {'label': dict(), 'label_RV_HIER10': dict(hier_key='hierarchical_alt'),
              'label_RV_TUNE100': dict(tune=B.TUNE_ALT), 'label_RV_SEQ': dict(seq=True)}


def pooled_verdict(parts, T_c_by_h, kind='R'):
    """Labels over the union of the exact points of the components (protocol sec. 3), with Test BAU-S's union rule: the
    primary label and RV-HIER10, RV-TUNE100, RV-SEQ with their pass rules; RV-YT1 over the components' points with
    y_t^PS <= 1 (component labels: their RV-YT1 labels); MARGINAL and the sub-flags on the pooled strict passes; the
    strict ranges and records (with the source card); the components' own labels.
    parts: {history: [(card, job result), ...]}."""
    v = {}
    strict_by, marg_by, reasons_by = {}, {}, {}
    for key, kw in UNION_KEYS.items():
        labs = {}
        for h, comps in parts.items():
            lab, strict, passing = history_union([r['summary'][key] for n, r in comps], pool_points(comps),
                                                 lambda e, kw=kw: _ORIG['passes'](e, **kw))
            labs[h] = lab
            if key == 'label':
                strict_by[h] = strict
                marg_by[h] = bool(lab == 'PASS' and max(e['R_lo'] for n, e in strict) < 3 * B.R_THR)
                reasons_by[h] = (_clean_reasons([x for n, r in comps
                                                 for x in r['summary'].get('theory_limited_reasons', [])
                                                 if r['summary']['label'] == 'THEORY-LIMITED'])
                                 if lab == 'THEORY-LIMITED' else [])
        v[key] = dict(primary=better(labs['H1'], labs['H2']), H1=labs['H1'], H2=labs['H2'])
    labs, rs_by = {}, {}
    for h, comps in parts.items():
        pts = pool_points(comps)
        lab, _, _ = history_union([r['extra']['label_RV_YT1'] for n, r in comps],
                                  [(n, e) for n, e in pts if e['doublet']['yt_le_1']], passes_yt1)
        labs[h] = lab
        rs = []
        if lab == 'THEORY-LIMITED':
            if any(e.get('accepted') and _ORIG['passes'](e)[0] and not e['doublet']['yt_le_1'] for n, e in pts):
                rs.append('yt')
            rs += [x for n, r in comps for x in (r['extra'].get('RV_YT1_reasons') or [])
                   if r['extra']['label_RV_YT1'] == 'THEORY-LIMITED']
        rs_by[h] = _clean_reasons(rs)
    v['label_RV_YT1'] = dict(primary=better(labs['H1'], labs['H2']), H1=labs['H1'], H2=labs['H2'])
    v['RV_YT1_reasons'] = rs_by
    lab_ = v['label']
    v['marginal'] = bool((lab_['H1'] == 'PASS' and marg_by['H1']) or (lab_['H2'] == 'PASS' and marg_by['H2'])) and \
        not ((lab_['H1'] == 'PASS' and not marg_by['H1']) or (lab_['H2'] == 'PASS' and not marg_by['H2']))
    v['ew_dominated'], v['ceiling'], v['tune_edge'] = card_flags(
        [[e for n, e in strict_by[h]] for h in ('H1', 'H2') if lab_[h] == 'PASS'])
    v['reasons'] = reasons_by
    v['strict'] = {h: strict_ranges([e for n, e in strict_by[h]], T_c_by_h[h], kind) for h in ('H1', 'H2')}
    v['strict_records'] = {h: strict_records(strict_by[h]) for h in ('H1', 'H2')}
    v['components'] = {n: dict(H1=r1['summary']['label'], H2=r2['summary']['label'])
                       for (n, r1), (_, r2) in zip(parts['H1'], parts['H2'])}
    v['kind'] = kind
    return v


def doublet_content(v_lii, v_plus):
    """The doublet-content (cone) label: the better of L-II (X-parity P; the union) and L-II+ (X-parity P o Z2^L), with the
    parity that gives it and that card's sub-flags (both: the flags both carry)."""
    a, b = v_lii['label']['primary'], v_plus['label']['primary']
    if B.RANK[a] > B.RANK[b]:
        out, src = dict(label=a, parity=PARITY['L-II']), [v_lii]
    elif B.RANK[b] > B.RANK[a]:
        out, src = dict(label=b, parity=PARITY['L-II+']), [v_plus]
    else:
        out, src = dict(label=a if a == b else '%s/%s' % (a, b), parity='both'), [v_lii, v_plus]
    out.update(L_II=a, L_II_plus=b)
    out.update({k: all(bool(x.get(k)) for x in src) for k in FLAG_KEYS})
    return out


def assemble(tasks, results):
    """Labels of every card (its own), the L-II union, the pooled labels and the composite items (protocol sec. 3)."""
    by = {}
    for t in tasks:
        by.setdefault(t[1], {})[t[9]] = results[t[0]]
    V = {name: card_verdict(name, d['H1'], d['H2']) for name, d in by.items()}
    T_c = {h: B.HISTORIES[h]['T_c'] for h in ('H1', 'H2')}
    union = {h: [(n, by[n][h]) for n in UNION_CARDS] for h in ('H1', 'H2')}
    V['L-II union'] = pooled_verdict(union, T_c)
    V['V3-L pooled'] = pooled_verdict({h: [('V3-L', by['V3-L'][h])] + union[h] for h in ('H1', 'H2')}, T_c)
    V['V-capG pooled'] = pooled_verdict({h: [('V-capG', by['V-capG'][h])] + union[h] for h in ('H1', 'H2')}, T_c)
    V['V6-L pooled'] = pooled_verdict({h: [('V6-L', by['V6-L'][h])] + union[h] + [('L-II+', by['L-II+'][h])]
                                       for h in ('H1', 'H2')}, T_c, kind='C')
    V['doublet content'] = doublet_content(V['L-II union'], V['L-II+'])
    V['bests'] = {}
    for h in ('H1', 'H2'):
        pts = [e for n, e in pool_points(union[h])]
        V['bests'][h] = dict(untuned_hierarchical=best_r_pass(pts),
                             yt_le_1=best_r_pass(pts, lambda e: e['doublet']['yt_le_1']))
    return V


def _flags(v):
    return (' (MARGINAL)' if v.get('marginal') else '') + (' EW-DOMINATED' if v.get('ew_dominated') else '') + \
        (' CEILING' if v.get('ceiling') else '') + (' TUNE-EDGE' if v.get('tune_edge') else '')


def verdict_line(V, FL, fl_status='ok'):
    def lab(n, key='label', flags=True):
        x = V[n][key]
        return '%s%s [H1 %s, H2 %s]' % (x['primary'], _flags(V[n]) if (flags and key == 'label') else '', x['H1'], x['H2'])

    def rngs(n):
        out = []
        for h in ('H1', 'H2'):
            d = V[n]['strict'][h]
            if not d.get('n_strict'):
                out.append('%s none' % h)
                continue
            out.append('%s m1 %s meV Sigma %s meV mbb %s meV sin2 %s y_t %s tan %s Delta %s (Delta <= 5: %d of %d)' % (
                h, fmt_range(d['ml'], 1e3), fmt_range(d['Sigma'], 1e3), fmt_range(d['mbb'], 1e3),
                fmt_range(d['sin2'], f='%.6g'), fmt_range(d['y_t_PS'], f='%.4g'), fmt_range(d['tan_theta'], f='%.4g'),
                fmt_range(d['Delta'], f='%.9g'), d['n_delta_le_5'], d['n_strict']))
        return ', '.join(out)
    dc = V['doublet content']
    U = V['L-II union']
    bs = V['bests']
    fl = FL.get('counts') if FL else None
    line = ('Test BAU-L: doublet content (cone) %s%s under %s ; L-II (X-parity P, with L-II-U and L-II-Y) %s ; L-II+ '
            '(X-parity P o Z2^L) %s ; strict ranges L-II %s ; strict ranges L-II+ %s ; RV-YT1 (y_t <= 1 points of the '
            'L-II union) %s ; RV-HIER10 %s, RV-TUNE100 %s, RV-SEQ %s ; best R_pass (hierarchical untuned, L-II union) H1 '
            '%s H2 %s, y_t <= 1 H1 %s H2 %s ; V3-L (+ L-II union) %s ; V4-L (IO) %s ; V-capG (+ L-II union) %s ; option 1 '
            '(Test M content) V6-L (+ L-II union + L-II+) %s ; F-L: %s'
            % (dc['label'], _flags(dc), dc['parity'], lab('L-II union'), lab('L-II+'), rngs('L-II union'),
               rngs('L-II+'), lab('L-II union', 'label_RV_YT1', False), U['label_RV_HIER10']['primary'],
               U['label_RV_TUNE100']['primary'], U['label_RV_SEQ']['primary'], fmt_num(bs['H1']['untuned_hierarchical']),
               fmt_num(bs['H2']['untuned_hierarchical']), fmt_num(bs['H1']['yt_le_1']), fmt_num(bs['H2']['yt_le_1']),
               lab('V3-L pooled'), lab('V4-L'), lab('V-capG pooled'), lab('V6-L pooled'), fl))
    if fl_status != 'ok':
        line += '; card F-L FAILED'
    return line


# ==================================================================================================================
# card F-L (determination on the recorded run-1 strict passes with vt < 0)
# ==================================================================================================================


def _numeric(e):
    e = dict(e)
    for k, v in list(e.items()):
        if isinstance(v, str) and v in ('inf', '-inf', 'nan'):
            e[k] = float(v)
    return e


def recorded_strict(card_rec):
    out = []
    for e in card_rec['exact']:
        e = _numeric(e)
        if e.get('accepted'):
            p, g = _ORIG['passes'](e)
            if p and g:
                out.append(e)
    return out


def fl_points():
    """The recorded strict passes of Test BAU run 1, card T0-P(real), with vt < 0 (both histories): (history, record)."""
    run1 = json.loads(RUN1_JSON.read_text(encoding='utf-8'))
    pts = []
    for h in ('H1', 'H2'):
        for e in recorded_strict(run1['cards']['T0-P(real)|' + h]):
            if int(e['sgn']) < 0:
                pts.append((h, e))
    return pts


def fl_counts(rows, synth=False):
    """Card F-L's counts: rows not evaluated, not reproduced, and among the reproduced rows those inside the EW edge,
    inside the L-II domain (|vt| <= vt_ceil), passing and strict inside the L-II domain, and passing RV-YT1."""
    if synth:
        return dict(n=len(rows), synthetic=True, evaluated=sum(1 for x in rows if x.get('evaluated')))
    ok_rows = [x for x in rows if x.get('evaluated') and x.get('reproduced')]
    return dict(n=len(rows), not_reproduced=sum(1 for x in rows if x.get('evaluated') and not x.get('reproduced')),
                not_evaluated=sum(1 for x in rows if not x.get('evaluated')),
                inside_edge=sum(1 for x in ok_rows if x['doublet']['inside_edge']),
                inside_L=sum(1 for x in ok_rows if x['doublet']['inside_L']),
                passes=sum(1 for x in ok_rows if x['passes_L']), strict=sum(1 for x in ok_rows if x['strict_L']),
                passes_RV_YT1=sum(1 for x in ok_rows if x['passes_yt1']))


def card_FL(synth=False, log=say):
    """Card F-L: each recorded vt < 0 strict pass of Test BAU run 1 evaluated with the f = 1 vertex at its recorded chart
    point (Test BAU's chart, so vt is the recorded value).  Inside the EW edge iff |vt| < vt_EW; inside the L-II domain iff
    |vt| <= vt_ceil (y_t^PS <= sqrt(4 pi)).  L-II pass = inside the L-II domain and the Test BAU pass rule; strict = also
    HIERARCHICAL and not TUNED; RV-YT1 as sec. 3.  synth=True (development): a synthetic Dirac block and V_L, the
    recorded u_vt replaced by a synthetic draw, and the recorded vt not written (no classification of a recorded point
    before the freeze)."""
    rows = []
    r = np.random.default_rng(S_CTRL_L + 60)
    for h, e in fl_points():
        kw = synth_kw() if synth else {}
        card = B.Card('T0-P(real)', 'R', history=h, **kw)
        cls = [c for c in card.classes if c[0] == int(e['cls'])][0]
        u = list(e['u'])
        if synth:
            u[card.coords.index('u_vt')] = float(r.uniform())
        install(chart='BAU', vertex='f1', cap=CAP, scan=False)
        try:
            f = B.exact_eval(card, u, cls)
        finally:
            restore()
        f = _numeric(f)
        row = dict(history=h, cls=int(e['cls']))
        if not synth:
            row.update(vt_recorded=e['sgn'] * e['avt'], R_lo_recorded=e['R_lo'], R_hi_recorded=e['R_hi'],
                       Delta_recorded=e['Delta'])
        if not (f.get('exists') and f.get('accepted')):
            row.update(evaluated=False, accepted=bool(f.get('accepted')), exists=bool(f.get('exists')))
            rows.append(row)
            continue
        dev = max(float(np.max(np.abs(np.array(f['M']) - np.array(e['M'])) / np.array(e['M']))),
                  abs(f['ml'] - e['ml']) / e['ml'], abs(f['avt'] - e['avt']) / e['avt'])
        d = doublet_of(f['avt'])
        p, g = _ORIG['passes'](f)
        f['doublet'] = d
        row.update(evaluated=True, repro=dev, reproduced=bool(dev <= REPRO_TOL) and not synth, vt=f['sgn'] * f['avt'],
                   doublet=d, R_lo=f['R_lo'], R_hi=f['R_hi'], R_core_lo=f['R_core_lo'], R_c=f['R_c'],
                   R_seq_lo=f['R_seq_lo'], R_seq_hi=f['R_seq_hi'], Delta=f['Delta'], hierarchical=f['hierarchical'],
                   DL2=f['DL2'], DL2_max=f['DL2_max'], M=f['M'], n_configs=f['n_configs'], passes=bool(p),
                   strict=bool(p and g), passes_L=bool(p and d['inside_L']),
                   strict_L=bool(p and g and d['inside_L']), passes_yt1=bool(p and d['inside_L'] and d['yt_le_1']))
        rows.append(row)
    counts = fl_counts(rows, synth)
    for x in rows:
        if x.get('evaluated'):
            log('  F-L %s cls %d vt %+.4e GeV sin2 %.4f inside L-II %s | R_lo %.3e R_hi %.3e R_core_lo %.3e Delta %.2f '
                'hier %s DL2 %s | pass %s strict %s (L-II: %s / %s) | repro %.1e%s'
                % (x['history'], x['cls'], x['vt'], x['doublet']['sin2'], x['doublet']['inside_L'], x['R_lo'],
                   x['R_hi'], x['R_core_lo'], x['Delta'], x['hierarchical'], x['DL2'], x['passes'], x['strict'],
                   x['passes_L'], x['strict_L'], x['repro'], ' [SYNTHETIC]' if synth else ''))
        else:
            log('  F-L %s cls %d: not evaluated (exists %s, accepted %s)' % (x['history'], x['cls'], x.get('exists'),
                                                                           x.get('accepted')))
    return dict(rows=rows, counts=counts, synthetic=bool(synth))
