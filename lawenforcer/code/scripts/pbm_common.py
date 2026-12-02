"""pbm_common.py -- shared code for the frozen (k_tr, n) map, RESULTS_2026-09-27_planck_boundary_map.md (frozen at
creation on 27 Sep 2026, prefix sha256 f1c3c13e...139f).

Every script that imports this module calls startup(__file__) first. It recomputes the sha256 of the frozen prefix,
prints it and aborts on mismatch; it checks the four imported engines (K1) and prints the sources' sha256.

IMPORTED CODE (protocol rule 3).
- pt_engine.py, pl_common.py, jl_common.py and mp_common.py unchanged. pl_common's run-time rebinding
  E.upper_start = pl_upper_start and jl_common.swap_content are in force, as in Test M. No startup() of theirs is
  called; no other rebinding is made.

THE SOLVE (protocol 0.3). A point (k, n) is mp_common.q_at(n, dict(k_tr=k, ...), state, fallback) inside
jl_common.swap_content(mp_common.CONTENTS[content]); consistency is mp_common.consistency (Test M's (a)-(d)).
The fit n*(k): secant from n0 (n1 = n0 - 0.02) to |M_h - 125.20| < 1e-4 GeV; if that fails, Test M's bracket/grid rule
with the caller's continuation state (as T4's run-2 fallback).
"""
import sys, pathlib, hashlib, math, json, time, copy
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import mp_common as M                      # imports jl_common, pt_engine and pl_common unchanged
import numpy as np
import scipy
from scipy.optimize import brentq

E, C, J = M.E, M.C, M.J
ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_planck_boundary_map.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'f1c3c13ef50a11d55d39fa1fbee89b4c8d5560d41d658ec3e3a6007cdd71139f'
ENGINE_HASHES = {
    'pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
    'pl_common.py': 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e',
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
    'mp_common.py': '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0',
}
MH_T, MT_EXP, SMT, SMH = 125.20, 172.57, 0.29, 0.11
BOUND_EXP = 2 * SMT                         # 0.58 GeV
DPRIME = 0.381                              # Test M's largest consistent shift that does not move k_tr (declared)
BOUND_TH = BOUND_EXP + DPRIME               # 0.961 GeV
BOUND_H = 2 * SMH                           # 0.22 GeV
MPLR = E.MPL_RED                            # 2.435e18
MPL = 1.2209e19
LOGK = [round(15.0 + 0.25 * i, 2) for i in range(19)]
NGRID = [round(1.0 + 0.1 * i, 2) for i in range(11)]
# Test M's records (declared inputs, section 0.4)
TM = dict(n=1.5583386, Mt=173.527657, W1a=(1.4305, 172.942), W1b=(1.6412, 174.249),
          S1={1.00: 143.085, 1.25: 135.426, 1.50: 127.149, 1.75: 118.861, 2.00: 110.896},
          T4C=(1.620797, 174.0194))
# Test M's variants that do not move k_tr (mp_run.py's list), for C4
C4_VARS = [('W2', 'LRT', dict(ps_gl=1)), ('W5', 'LRT', dict(sm_loops=3)), ('W6a', 'LRT', dict(alphas=0.1171)),
           ('W6b', 'LRT', dict(alphas=0.1189)), ('W7a', 'LRT', dict(dlam=+0.00030, dyt=+0.00050)),
           ('W7b', 'LRT', dict(dlam=-0.00030, dyt=-0.00050)), ('W8', 'LRT', dict(mnu_target=C.MNU_TARGET_W8)),
           ('W10', 'LR0', {}), ('W11', 'LR', {})]


def say(*a):
    print(*a, flush=True)


def protocol_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup(script_file):
    h = protocol_hash()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    ok = True
    for name, exp in ENGINE_HASHES.items():
        s = sha_file(HERE / name)
        say('%s sha256 = %s -> %s' % (name, s, 'PASS' if s == exp else 'FAIL'))
        ok = ok and s == exp
    if not ok:
        say('ABORT: an imported engine differs (K1)')
        sys.exit(3)
    for f in (script_file, __file__):
        p = pathlib.Path(f).resolve()
        say('source_sha256', p.name, '=', sha_file(p))
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
    say('upper_start rebinding in force:', E.upper_start is C.pl_upper_start)


def save_json(name, obj):
    (RESULTS / name).write_text(json.dumps(obj, indent=1, default=E.json_default), encoding='utf-8')


def load_json(name):
    return json.loads((RESULTS / name).read_text(encoding='utf-8'))


# ----------------------------------------------------------------------------------------------------------------
# states: (u, Mt) snapshots for continuation
# ----------------------------------------------------------------------------------------------------------------
def snap(state):
    return dict(u=[float(v) for v in state['u']], Mt=float(state['Mt']))


def mkstate(sn):
    return dict(u=np.array(sn['u'], float), Mt=float(sn['Mt']), s=None)


def guess_state(content, log=say):
    u0, Mt0 = M.content_guess(content, log)
    return dict(u=[float(v) for v in u0], Mt=float(Mt0))


# ----------------------------------------------------------------------------------------------------------------
# a point at fixed (k, n), and the fit n*(k)
# ----------------------------------------------------------------------------------------------------------------
def kw_of(k, extra=None):
    kw = dict(k_tr=float(k))
    if extra:
        kw.update(extra)
    return kw


def point_record(s, kw):
    pt = s['point']
    cons = M.consistency(s, kw)
    return dict(Mh=float(pt['Mh']), Mt=float(pt['Mt']), mR=float(pt['mR']), Lambda=float(pt['Lambda']),
                y_ktr=[float(v) for v in pt['y_ktr']], consistency=cons, consistent=bool(cons['consistent']))


def solve_fixed(content, k, n, start, fallback, extra=None):
    """M_h, M_t and consistency at fixed (k, n). Returns (record, snapshot) or (dict(error=...), None)."""
    kw = kw_of(k, extra)
    with J.swap_content(M.CONTENTS[content]):
        st = mkstate(start)
        fb = (np.array(fallback['u'], float), fallback['Mt'])
        try:
            s = M.q_at(n, kw, st, fb)
        except Exception as ex:
            return dict(error=str(ex)), None
        rec = point_record(s, kw)
        rec.update(n=float(n), logk=math.log10(k))
        return rec, snap(st)


def _fallback_fit(kw, state, fb, log):
    """Test M's rule (bracket (1.30, 1.65) widened by 0.15 up to six times, then the grid 0.25, ..., 4.0, brentq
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
        for n in [0.25 * k for k in range(1, 17)]:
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
            return None, None, dict(method='fallback', error='no n* in [0.25, 4.0]', grid=vals)
    nstar = brentq(hh, br[0], br[1], xtol=1e-6)
    s = M.q_at(nstar, kw, state, fb)
    return nstar, s, dict(method='fallback', bracket=list(br))


def _scan_roots(kw, state0, fb, n0, log, step=0.05, lo=0.25, hi=4.0):
    """Run-2 completion of the fit rule (a disclosed deviation). Grid scan of h(n) = M_h - 125.20 with continuation,
    outward from n0 in both directions; a genuine bracket is a pair of adjacent solved grid points with a sign change
    of h and the same sign of lambda_s at the removal scale, i.e. not straddling the pole of the Schur complement."""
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
                               lam_s=float(cons['lam_s_removal']), consistent=bool(cons['consistent']), snap=snap(st))
                fails = 0
            except Exception as ex:
                rows[n] = dict(error=str(ex)[:120])
                fails += 1
                if fails >= 3:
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


def _valid(kw, state, fb, n):
    """|h(n)| < 1e-3 GeV and h continuous through n (|h(n +- 1e-4)| < 0.1 GeV)."""
    s = M.q_at(n, kw, state, fb)
    h0 = s['point']['Mh'] - MH_T
    if abs(h0) >= 1e-3:
        return False, s
    st2 = dict(u=np.array(state['u'], float), Mt=float(state['Mt']), s=None)
    for d in (1e-4, -1e-4):
        try:
            hd = M.q_at(n + d, kw, st2, fb)['point']['Mh'] - MH_T
        except Exception:
            return False, s
        if abs(hd) >= 0.1:
            return False, s
    s = M.q_at(n, kw, state, fb)            # restore the continuation state at n
    return True, s


def fit_nstar(content, k, start, fallback, n0, log=say, extra=None):
    """n* with M_h(n*) = 125.20 GeV at k_tr = k. Returns (record, snapshot); record has 'error' on failure.
    Run 2: the result of Test M's rule is validated (a fit has M_h(n*) = 125.20); if it is not a fit (brentq converged
    to the pole of the Schur complement), the grid scan of _scan_roots finds the genuine roots. A consistent root is
    preferred; among equals, the one nearest n0."""
    rec, sn = _fit_nstar_rule(content, k, start, fallback, n0, log, extra)
    if 'error' not in rec and abs(rec['Mh'] - MH_T) < 1e-3:
        return rec, sn
    bad = None if 'error' in rec else dict(n=rec['n'], Mh=rec['Mh'], lam_s=rec['consistency']['lam_s_removal'])
    log('    log10 k = %.4f: the fit rule returned %s; scanning for genuine roots'
        % (math.log10(k), 'no fit' if bad is None else 'n = %.6f with M_h = %.4f (not a fit)' % (bad['n'], bad['Mh'])))
    kw = kw_of(k, extra)
    t0 = time.time()
    with J.swap_content(M.CONTENTS[content]):
        fb = (np.array(fallback['u'], float), fallback['Mt'])
        rows, brackets = _scan_roots(kw, start, fb, n0, log)
        roots = []
        for (a, b) in brackets:
            st = mkstate(rows[a]['snap'])

            def hh(n):
                return M.q_at(n, kw, st, fb)['point']['Mh'] - MH_T
            try:
                r = brentq(hh, a, b, xtol=1e-7)
                ok, s = _valid(kw, st, fb, r)
            except Exception as ex:
                log('    bracket (%.2f, %.2f): brentq failed (%s)' % (a, b, ex))
                continue
            if ok:
                pr = point_record(s, kw)
                roots.append(dict(n=float(r), rec=pr, snap=snap(st)))
                log('    genuine root n = %.6f: M_h = %.4f, M_t = %.4f, lam_s(rm) = %+.4f, consistent %s'
                    % (r, pr['Mh'], pr['Mt'], pr['consistency']['lam_s_removal'], pr['consistent']))
        cons_rows = [(n, v) for n, v in rows.items() if 'error' not in v and v['consistent']]
        maxMh = max((v['h'] + MH_T for n, v in cons_rows), default=float('nan'))
        scan_info = dict(method='scan', rule_result=bad, brackets=brackets, n_roots=len(roots),
                         max_Mh_consistent_grid=maxMh, n_grid_solved=sum(1 for v in rows.values() if 'error' not in v),
                         grid=[(n, v.get('h'), v.get('lam_s'), v.get('consistent'), v.get('error')) for n, v in
                               sorted(rows.items())], seconds=round(time.time() - t0, 1))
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


def _fit_nstar_rule(content, k, start, fallback, n0, log=say, extra=None):
    """The frozen rule of protocol 0.3 (run 1's fit_nstar, unchanged)."""
    kw = kw_of(k, extra)
    t0 = time.time()
    with J.swap_content(M.CONTENTS[content]):
        state = mkstate(start)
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
                    nc = min(max(nc, 0.25), 4.0)
                    sc = M.q_at(nc, kw, state, fb); fc = sc['point']['Mh'] - MH_T
                    na, fa, nb, fb_, sb = nb, fb_, nc, fc, sc
                    it += 1
        except Exception as ex:
            log('    secant failed at log10 k = %.4f (%s); Test M fallback rule' % (math.log10(k), ex))
            res = None
        if res is None:
            try:
                nstar, s, info = _fallback_fit(kw, state, fb, log)
            except Exception as ex:
                return dict(logk=math.log10(k), error='fallback failed: %s' % ex), None
            if nstar is None:
                return dict(logk=math.log10(k), error=info['error'], grid=info.get('grid')), None
            res = (nstar, s, info)
        nstar, s, info = res
        rec = point_record(s, kw)
        rec.update(logk=math.log10(k), n=float(nstar), fit=info, seconds=round(time.time() - t0, 1),
                   Mt_iterations=s.get('Mt_iterations'))
        return rec, snap(state)


def fmt(rec):
    if 'error' in rec:
        return 'log10 k = %.4f  NO FIT (%s)' % (rec['logk'], rec['error'])
    c = rec['consistency']
    return ('log10 k = %.4f  n* = %.6f  M_h = %.4f  M_t = %.4f  m_R = %.3e  Lambda = %.3e  f(k) = %.3f  '
            'min lam_h = %+.1e  lam_s(rm) = %+.4f  consistent %s (a %s b %s c %s d %s)  [%s, %.0f s]'
            % (rec['logk'], rec['n'], rec['Mh'], rec['Mt'], rec['mR'], rec['Lambda'], c['f_ktr'],
               c['PS_min_lam_h'], c['lam_s_removal'], rec['consistent'], c['a'], c['b'], c['c'], c['d'],
               rec['fit']['method'], rec.get('seconds', 0)))
