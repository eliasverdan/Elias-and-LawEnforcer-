"""ldp_run.py -- Test LD-P, the frozen protocol RESULTS_2026-09-28_testLD_P_joint_continuation.md: deciding Test LD's
variant P by pseudo-arclength continuation of the augmented Q system G(z; n, eps) = 0, z = (u, M_t,in).
Method A: the fitted curve (n free, M_h = 125.20) continued in eps from the legs-off fits S1 and S1'.
Method B: the (n, eps) map -- the eps = 0 branch continued in n, then an eps path at each grid n.
Every continuation carries a lambda_s sign guard (a sign change of lambda_s at the removal scale rejects the step):
the two sides of the Schur-complement pole are disconnected sheets. The model is ld_run.py's (hash-pinned); the one
disclosed change (protocol 0.2 rule 4): eps also scales the exponent of the variant-P Weinberg correction.
"""
import sys, os, pathlib, hashlib, math, json, time
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import ld_run as L                         # imports mp_common (M), jl_common (J), pt_engine (E), pl_common (C)
import numpy as np
import scipy
from scipy.optimize import root, brentq
from scipy.integrate import quad

E, C, M, J = L.E, L.C, L.M, L.J
ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-28_testLD_P_joint_continuation.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'b7e663dfb12f7c196054ffa052a316b527cea6d81a369806999f64d6a6519293'
LD_RUN_SHA = '1a2813444a137cd4f5130f3cd85a2d5a66979a31dad9a700c0c7936df82026ed'
K1 = E.K1
MH_T = 125.20
SIG_Z = np.array([1.0, 1.0, 1.0, 0.1, 0.1, 0.1, 1.0])
SIG_P = 0.1
TOL_G = 1e-8
SENTINEL = 1e3
DS0, DS_MIN, DS_MAX, MAX_STEPS = 0.05, 1e-4, 0.5, 400
DIST_FAC = 0.25
POLE_LAM = 1e-3
GRID = [round(0.25 + 0.05 * j, 4) for j in range(76)]
REC = dict(controls={}, A={}, B={}, records={}, labels={})
T0 = time.time()
RANK = [0, 0]                              # [rank-deficient tangents, all tangents] in this process (C-P5)
ORIG_LD_DIAG = L.ld_diag                   # kept for C-P6


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def protocol_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def save():
    REC['seconds'] = round(time.time() - T0, 1)
    txt = json.dumps(REC, indent=1, default=E.json_default)
    (RESULTS / 'ldp_run.json').write_text(txt, encoding='utf-8')
    tag = os.environ.get('LDP_RUN')
    if tag:
        (RESULTS / ('ldp_run_%s.json' % tag)).write_text(txt, encoding='utf-8')


def ctrl(name, ok, detail=''):
    REC['controls'][name] = dict(ok=bool(ok), detail=detail)
    say('%-6s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail))
    return ok


# ----------------------------------------------------------------------------------------------------------------
# 0. the one disclosed change: eps scales the P Weinberg exponent (installed by ld_mode through L.ld_diag)
# ----------------------------------------------------------------------------------------------------------------
def ldp_diag(tr, cfg):
    d = L.ORIG['diag'](tr, cfg)
    info = dict(I_extra=0.0, eps=L.S['eps'])
    if L.S['variant'] == 'P' and not L.S['passthrough']:
        tN = math.log(d['neutrino']['M_N'])
        tm = tr.tm
        if tr.v3 is None and tN > tm:
            I = quad(lambda t: K1 * 7.5 * E.ps_state(tr, t)[0][5] ** 2, tm, tN, limit=200, epsabs=1e-13,
                     epsrel=1e-11)[0]
            fac = math.exp(-L.S['eps'] * I)
            for k in ('m_nu3_min_eV', 'eta_W', 'eta_W_PS_part'):
                d['neutrino'][k] *= fac
            info['I_extra'] = I
    d['ld'] = info
    return d


L.ld_diag = ldp_diag                       # ld_mode installs E.diagnostics = L.ld_diag for variant P


# ----------------------------------------------------------------------------------------------------------------
# 1. the augmented system
# ----------------------------------------------------------------------------------------------------------------
def G(z, n, eps):
    """(7 residuals, point). Raises on an engine failure."""
    L.S['eps'] = float(eps)
    c = C.cfg_pl(n_target=float(n))
    c['Mt_in'] = float(z[6])
    res, r = C.residual(np.array(z[:6], float), c, 'Q')
    return np.concatenate([np.asarray(res, float), [r['Mt'] - z[6]]]), r


def point_info(r):
    s = dict(ok=True, point=r)
    cons = M.consistency(s, {})
    return dict(Mh=float(r['Mh']), Mt=float(r['Mt']), lam_s=float(cons['lam_s_removal']),
                lam_hs=float(r['tr'].yps_m[7]), consistent=bool(cons['consistent']), a=bool(cons['a']),
                b=bool(cons['b']), c=bool(cons['c']), d=bool(cons['d']), f_ktr=float(cons['f_ktr']),
                f_mR=float(cons['f_defined']), mR=float(r['mR']), Lambda=float(r['Lambda']))


class Problem:
    """x = (z[7], params...) with the free parameters `free` (subset of 'n', 'eps'); fixed values in `fixed`.
    extra_mh: add the equation (M_h - 125.20) = 0."""

    def __init__(self, free, fixed, extra_mh=False):
        self.free, self.fixed, self.extra_mh = list(free), dict(fixed), extra_mh
        self.sig = np.concatenate([SIG_Z, [SIG_P] * len(self.free)])
        self.m = 7 + (1 if extra_mh else 0)

    def params(self, x):
        p = dict(self.fixed)
        for i, k in enumerate(self.free):
            p[k] = float(x[7 + i])
        return p

    def F(self, x):
        p = self.params(x)
        g, r = G(x[:7], p['n'], p['eps'])
        if self.extra_mh:
            g = np.concatenate([g, [r['Mh'] - MH_T]])
        return g, r

    def Fs(self, y):
        try:
            g, _ = self.F(y * self.sig)
            if not np.all(np.isfinite(g)):
                return np.full(self.m, SENTINEL)
            return g
        except Exception:
            return np.full(self.m, SENTINEL)

    def lam(self, y):
        try:
            _, r = self.F(y * self.sig)
            return float(r['tr'].yps_m[8])
        except Exception:
            return float('nan')


def jac(prob, y, h=1e-6):
    """Forward-difference Jacobian in scaled coordinates; None if any evaluation hit the failure sentinel."""
    g0 = prob.Fs(y)
    if np.any(np.abs(g0) >= SENTINEL):
        return None
    Jm = np.zeros((len(g0), len(y)))
    for i in range(len(y)):
        yy = y.copy(); yy[i] += h
        gi = prob.Fs(yy)
        if np.any(np.abs(gi) >= SENTINEL):
            return None
        Jm[:, i] = (gi - g0) / h
    return Jm


def tangent(prob, y, prev=None, par_index=None, par_sign=1.0):
    Jm = jac(prob, y)
    if Jm is None:
        return None
    U, sv, Vt = np.linalg.svd(Jm)
    t = Vt[-1]
    RANK[1] += 1
    if sv[-1] < 1e-10 * sv[0]:
        RANK[0] += 1
    if prev is not None:
        if float(np.dot(t, prev)) < 0:
            t = -t
    elif par_index is not None and t[par_index] * par_sign < 0:
        t = -t
    return t / np.linalg.norm(t)


def correct_fixed(prob, y0, fix_index, fix_value, lam_sign=None):
    """Square solve with one scaled coordinate fixed. ok requires |G| < TOL_G and, if lam_sign is given, the same
    sign of lambda_s (the Schur-pole sheet guard)."""
    idx = [i for i in range(len(y0)) if i != fix_index]

    def fun(v):
        y = y0.copy(); y[idx] = v; y[fix_index] = fix_value
        return prob.Fs(y)
    sol = root(fun, y0[idx], method='hybr', options=dict(xtol=1e-12, maxfev=800))
    y = y0.copy(); y[idx] = sol.x; y[fix_index] = fix_value
    g = prob.Fs(y)
    ok = bool(np.max(np.abs(g)) < TOL_G)
    lam = prob.lam(y) if ok else float('nan')
    if ok and lam_sign is not None and np.sign(lam) != lam_sign:
        ok = False
    return y, ok, float(np.max(np.abs(g))), lam


def corrector(prob, y_pred, t):
    def fun(y):
        return np.concatenate([prob.Fs(y), [float(np.dot(t, y - y_pred))]])
    sol = root(fun, y_pred, method='hybr', options=dict(xtol=1e-12, maxfev=800))
    y = sol.x
    g = prob.Fs(y)
    plane = abs(float(np.dot(t, y - y_pred)))
    return y, bool(np.max(np.abs(g)) < TOL_G and plane < 1e-8), float(np.max(np.abs(g)))


def continue_path(prob, y0, par_index, par_sign, stop_fn, log_fn=None):
    """Pseudo-arclength from a converged y0 with the lambda_s sheet guard. stop_fn(y, t, hist, folds) -> label/None.
    Ends: a stop label, 'POLE' (verified approach to lambda_s = 0: rejections, of any cause, down to ds_min with
    0 < |lambda_s| < 1e-3 at the last point and decreasing over the last 3 accepted points) or 'NUMERICAL'."""
    y = y0.copy()
    lam = prob.lam(y)
    t = tangent(prob, y, par_index=par_index, par_sign=par_sign)
    if t is None or not np.isfinite(lam):
        return dict(end='NUMERICAL', reason='no tangent or lambda_s at the start', y=y, hist=[], folds=[], steps=0)
    ds = DS0
    hist = [dict(y=y.copy(), t=t.copy(), lam=lam)]
    folds = []
    for step in range(MAX_STEPS):
        flips = 0
        while True:
            y_pred = y + ds * t
            y_new, ok, gmax = corrector(prob, y_pred, t)
            dist_ok = ok and np.linalg.norm(y_new - y_pred) <= DIST_FAC * ds
            lam_new = prob.lam(y_new) if dist_ok else float('nan')
            flip = dist_ok and np.isfinite(lam_new) and np.sign(lam_new) != np.sign(lam)
            t_new = tangent(prob, y_new, prev=t) if (dist_ok and not flip and np.isfinite(lam_new)) else None
            if t_new is not None:
                break
            flips = flips + 1 if flip else 0
            ds /= 2.0
            if ds < DS_MIN:
                lams = [abs(h['lam']) for h in hist[-3:]]
                verified = (0 < abs(lam) < POLE_LAM and len(lams) == 3 and lams[0] > lams[1] > lams[2])
                return dict(end='POLE' if verified else 'NUMERICAL',
                            reason=('verified approach to lambda_s = 0 (|lambda_s| = %.2e)' % abs(lam)) if verified
                            else 'ds below 1e-4 (last |G| %.1e, flip rejections %d, |lambda_s| %.2e)'
                            % (gmax, flips, abs(lam)), y=y, hist=hist, folds=folds, steps=step)
        if np.sign(t_new[par_index]) != np.sign(t[par_index]) and t[par_index] != 0:
            folds.append(dict(step=step, par=float(y_new[par_index] * prob.sig[par_index]),
                              par_prev=float(y[par_index] * prob.sig[par_index])))
        y, t, lam = y_new, t_new, lam_new
        hist.append(dict(y=y.copy(), t=t.copy(), lam=lam))
        if log_fn:
            log_fn(step, y, t, lam)
        label = stop_fn(y, t, hist, folds)
        if label is not None:
            return dict(end=label, y=y, hist=hist, folds=folds, steps=step + 1)
        ds = min(ds * 1.5, DS_MAX)
    return dict(end='NUMERICAL', reason='400 steps', y=y, hist=hist, folds=folds, steps=MAX_STEPS)


# ----------------------------------------------------------------------------------------------------------------
# 2. Method B pieces (top level, so that worker processes can import them)
# ----------------------------------------------------------------------------------------------------------------
def eps_path_at_n(args):
    """Worker: at fixed n, continue in eps from the eps = 0 solution z0 (lambda_s > 0 sheet). Plain dict out."""
    n, z0, variant = args
    t0 = time.time()
    RANK[0] = RANK[1] = 0
    out = dict(n=n, variant=variant)
    try:
        with L.ld_mode(variant):
            prob = Problem(['eps'], dict(n=n))
            y0 = np.concatenate([np.array(z0, float), [0.0]]) / prob.sig
            y0, ok, gmax, lam0 = correct_fixed(prob, y0, 7, 0.0, lam_sign=1.0)
            if not ok:
                out.update(cls='UNDECIDED', reason='eps = 0 start not converged on lambda_s > 0 (%.1e)' % gmax)
                return out
            emax = [0.0]

            def stop(y, t, hist, folds):
                e = y[7] * prob.sig[7]
                emax[0] = max(emax[0], e)
                if e >= 1.0:
                    return 'REACHED'
                if folds and e < 0.0:
                    return 'FOLDED'
                return None
            res = continue_path(prob, y0, 7, +1.0, stop)
            out.update(eps_max=emax[0], folds=res['folds'], steps=res.get('steps'),
                       lam_path=[float(h['lam']) for h in res['hist']][-5:])
            if res['end'] == 'REACHED':
                sgn = float(np.sign(res['hist'][-1]['lam']))
                yA, yB = res['hist'][-2]['y'], res['y']
                eA, eB = yA[7] * prob.sig[7], yB[7] * prob.sig[7]
                w = (1.0 - eA) / (eB - eA) if eB != eA else 1.0
                ok, gmax = False, float('nan')
                for ys in (yA + w * (yB - yA), yA, yB):          # run 2: interpolated landing first
                    y1, ok, gmax, lam1 = correct_fixed(prob, ys, 7, 1.0 / prob.sig[7], lam_sign=sgn)
                    if ok:
                        break
                if not ok:
                    out.update(cls='UNDECIDED', reason='eps = 1 correction failed or changed sheet (%.1e)' % gmax)
                    return out
                g, r = prob.F(y1 * prob.sig)
                out.update(cls='SOLVED', z=[float(v) for v in (y1 * prob.sig)[:7]], **point_info(r))
            elif res['end'] == 'FOLDED':
                out.update(cls='FOLDED')
            elif res['end'] == 'POLE':
                out.update(cls='POLE', reason=res['reason'], eps_at_pole=float(res['y'][7] * prob.sig[7]))
            else:
                out.update(cls='UNDECIDED', reason=res.get('reason'))
    except Exception as ex:
        out.update(cls='UNDECIDED', reason='exception: %s' % str(ex)[:160])
    finally:
        out['rank'] = list(RANK)
        out['seconds'] = round(time.time() - t0, 1)
    return out


def solve_fixed_n_eps(n, eps, z_guess, lam_sign=None):
    """Square solve at fixed (n, eps) from z_guess, inside the caller's ld_mode."""
    prob = Problem(['eps'], dict(n=n))
    y0 = np.concatenate([np.array(z_guess, float), [eps]]) / prob.sig
    y, ok, gmax, lam = correct_fixed(prob, y0, 7, eps / prob.sig[7], lam_sign=lam_sign)
    return (y * prob.sig)[:7], ok, gmax, lam


# ----------------------------------------------------------------------------------------------------------------
# 3. startup, controls, methods, decision
# ----------------------------------------------------------------------------------------------------------------
def startup():
    h = protocol_hash()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if EXPECTED_SHA is not None and h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs'); sys.exit(2)
    say('frozen_prefix_check =', 'PASS' if EXPECTED_SHA is not None else 'NOT SET (draft run: C-P0 FAILS)')
    if not sys.version.startswith('3.12'):
        say('ABORT: the Codex CPython 3.12 runtime is required'); sys.exit(4)
    ok = sha_file(L.__file__) == LD_RUN_SHA
    say('ld_run.py sha256 = %s -> %s' % (sha_file(L.__file__), 'PASS' if ok else 'FAIL'))
    for name, (path, exp) in L.PINNED.items():
        s = sha_file(path)
        say('%s sha256 = %s -> %s' % (name, s, 'PASS' if s == exp else 'FAIL'))
        ok = ok and s == exp
    say('source_sha256 ldp_run.py =', sha_file(__file__))
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
    say('run_started', time.strftime('%Y-%m-%d %H:%M:%S'))
    ctrl('C-P0', ok and EXPECTED_SHA is not None and h == EXPECTED_SHA, 'prefix %s' % h)
    if not ok:
        sys.exit(3)


def test_m_point():
    g0 = M.content_guess('LRT', log=lambda *a: None)
    k1 = M.fit('LRT', {}, 'TM', log=lambda *a: None, guess=g0)
    s = L.solve_at('LRT', k1['n'], {}, g0)
    return np.concatenate([np.array(s['u'], float), [s['point']['Mt']]]), float(k1['n'])


def s1_point():
    rec = json.loads((RESULTS / 'ld_run_run3.json').read_text(encoding='utf-8'))
    s1 = rec['records']['S1-legs-off']
    return np.concatenate([np.array(s1['u'], float), [s1['Mt']]]), float(s1['n']), rec


def fitted_at_eps0(z, n):
    """Correct the fitted system (n free, M_h = 125.20) at eps = 0 from (z, n); inside ld_mode('P')."""
    prob = Problem(['n'], dict(eps=0.0), extra_mh=True)
    y0 = np.concatenate([np.array(z, float)[:7], [n]]) / prob.sig
    sol = root(lambda y: prob.Fs(y), y0, method='hybr', options=dict(xtol=1e-12, maxfev=800))
    g, r = prob.F(sol.x * prob.sig)
    return sol.x * prob.sig, float(np.max(np.abs(g))), r


def controls():
    say('\n================ controls ================')
    zM, nM = test_m_point()
    with L.ld_mode('P', eps=0.0, passthrough=True):
        g, r = G(zM, nM, 0.0)
        ok1a = np.max(np.abs(g[:6])) < 1e-6 and abs(g[6]) < 1e-6
        zp = zM.copy(); zp[6] += 1.0
        z1, ok, gmax, _ = solve_fixed_n_eps(nM, 0.0, zp)
        g1, r1 = G(z1, nM, 0.0)
    ctrl('C-P1', ok1a and ok and abs(r1['Mt'] - 173.52766) < 1e-4 and L.restored_ok(),
         "Test M point (re-solved): |G[:6]| %.1e, |G[6]| %.1e GeV; from M_t,in + 1 GeV: M_t = %.6f (ok %s); "
         "restored %s" % (np.max(np.abs(g[:6])), abs(g[6]), r1['Mt'], ok, L.restored_ok()))
    zS, nS, rec3 = s1_point()
    with L.ld_mode('P'):
        xS, gS, rS = fitted_at_eps0(zS, nS)
        # C-P6: ldp_diag against the original ld_diag at eps = 1, and exp(-0.5 I) at eps = 0.5
        cfg = C.cfg_pl(n_target=float(xS[7])); cfg['Mt_in'] = float(xS[6])
        L.S['eps'] = 0.0                    # the S1 trajectory itself (legs off); the factors are compared on it
        rp = C.run_point(np.array(xS[:6], float), cfg)
        tr = rp['tr']
        L.S['eps'] = 1.0
        d_new = ldp_diag(tr, cfg)
        d_old = ORIG_LD_DIAG(tr, cfg)
        e1 = abs(d_new['neutrino']['m_nu3_min_eV'] / d_old['neutrino']['m_nu3_min_eV'] - 1.0)
        L.S['eps'] = 0.5
        d_half = ldp_diag(tr, cfg)
        d_base = L.ORIG['diag'](tr, cfg)
        I = d_half['ld']['I_extra']
        e2 = abs(d_half['neutrino']['m_nu3_min_eV'] / d_base['neutrino']['m_nu3_min_eV'] - math.exp(-0.5 * I))
        L.S['eps'] = 1.0
    okS = gS < TOL_G and abs(xS[7] - 1.4906) < 1e-3 and abs(rS['Mt'] - 178.843) < 0.01
    ctrl('C-P2', okS and L.restored_ok(), 'legs-off fit (eps = 0, P model): n* = %.5f, M_t = %.4f, M_h = %.4f, |F| %.1e'
         % (xS[7], rS['Mt'], rS['Mh'], gS))
    ctrl('C-P6', e1 < 1e-12 and e2 < 1e-12 and I > 0 and L.restored_ok(),
         'ldp_diag = ld_diag at eps = 1 (rel. %.1e); factor exp(-0.5 I) at eps = 0.5 (dev %.1e); I_extra = %.4f'
         % (e1, e2, I))
    return zM, nM, xS, rec3


def eps0_branch(xS):
    """Method B step 1: the eps = 0 branch continued in n from S1 (lambda_s > 0 sheet, sign-guarded) to both ends;
    correct at every grid n on the same sheet (retrying from the nearer path point on failure)."""
    starts, info = {}, dict(folds=[], ends={}, failed=[])
    with L.ld_mode('P'):
        prob = Problem(['n'], dict(eps=0.0))
        y_start = np.concatenate([xS[:7], [xS[7]]]) / prob.sig
        for direction in (+1.0, -1.0):
            pending = sorted([g for g in GRID if g >= xS[7]]) if direction > 0 else \
                sorted([g for g in GRID if g < xS[7]], reverse=True)

            def stop(y, t, hist, fl):
                n = y[7] * prob.sig[7]
                prev_n = hist[-2]['y'][7] * prob.sig[7]
                while pending and ((direction > 0 and pending[0] <= n) or (direction < 0 and pending[0] >= n)):
                    nj = pending.pop(0)
                    if nj in starts:
                        continue
                    ya, yb = hist[-2]['y'], y
                    w = (nj - prev_n) / (n - prev_n) if n != prev_n else 1.0
                    got = False
                    for yj in (ya + w * (yb - ya), yb, ya):
                        yc, ok, gmax, lam = correct_fixed(prob, yj, 7, nj / prob.sig[7], lam_sign=1.0)
                        if ok:
                            starts[nj] = [float(v) for v in (yc * prob.sig)[:7]]
                            got = True
                            break
                    if not got:
                        info['failed'].append(nj)
                if n > 4.0 + 1e-9 or n < 0.25 - 1e-9 or not pending:
                    return 'END'
                return None
            res = continue_path(prob, y_start, 7, direction, stop)
            info['folds'] += [dict(direction=direction, **f) for f in res['folds']]
            info['ends'][str(direction)] = dict(end=res['end'], reason=res.get('reason'),
                                                n_end=float(res['y'][7] * prob.sig[7]), steps=res.get('steps'),
                                                remaining=list(pending))
            say('  eps = 0 branch, direction %+d: end %s (%s) at n = %.4f; %d grid starts so far; folds %s'
                % (direction, res['end'], res.get('reason'), res['y'][7] * prob.sig[7], len(starts), res['folds']))
    return starts, info


def find_s1_prime(starts):
    """The second legs-off fit on the lambda_s > 0 sheet (the pre-freeze review's S1', n* ~ 0.456)."""
    near = sorted([n for n in starts if n <= 0.8], key=lambda n: abs(n - 0.456))
    with L.ld_mode('P'):
        for n0 in near[:3]:
            x, g, r = fitted_at_eps0(starts[n0], n0)
            if g < TOL_G and point_info(r)['lam_s'] > 0 and x[7] < 1.0:
                return x, point_info(r)
    return None, None


def method_A(variant, x_start, label):
    """The fitted curve (n free, M_h = 125.20) continued in eps from a legs-off fit (sheet-guarded)."""
    rows = []
    with L.ld_mode(variant):
        prob = Problem(['n', 'eps'], {}, extra_mh=True)
        y0 = np.concatenate([np.array(x_start[:7], float), [x_start[7], 0.0]]) / prob.sig

        def logf(step, y, t, lam):
            x = y * prob.sig
            try:
                _, r = prob.F(x)
                pi = point_info(r)
            except Exception:
                pi = {}
            rows.append(dict(step=step, eps=float(x[8]), n=float(x[7]), Mt=pi.get('Mt'), lam_s=lam,
                             lam_hs=pi.get('lam_hs'), f_ktr=pi.get('f_ktr'), consistent=pi.get('consistent')))

        def stop(y, t, hist, folds):
            x = y * prob.sig
            e, n = x[8], x[7]
            if e >= 1.0:
                return 'REACHED'
            if n > 4.0 or n < 0.25:
                return 'EXIT'
            if folds and e < 0.0:
                return 'FOLD-BACK'
            return None
        res = continue_path(prob, y0, 8, +1.0, stop, log_fn=logf)
        out = dict(start=label, end=res['end'], reason=res.get('reason'), folds=res['folds'],
                   steps=res.get('steps'), path=rows)
        if res['end'] == 'REACHED':
            sgn = float(np.sign(res['hist'][-1]['lam']))
            yfix, ok, gmax, lam = correct_fixed(prob, res['y'], 8, 1.0 / prob.sig[8], lam_sign=sgn)
            x = yfix * prob.sig
            if ok and 0.25 <= x[7] <= 4.0:
                _, r = prob.F(x)
                out['fit'] = dict(n=float(x[7]), z=[float(v) for v in x[:7]], **point_info(r))
            else:
                out['end'] = 'NUMERICAL'
                out['reason'] = 'eps = 1 correction failed, changed sheet or left [0.25, 4] (%.1e)' % gmax
    return out


def validate_root(variant, n, z_guess, lam_sign):
    with L.ld_mode(variant):
        z, ok, gmax, lam = solve_fixed_n_eps(n, 1.0, z_guess, lam_sign=lam_sign)
        if not ok:
            return False, None
        _, r = G(z, n, 1.0)
        if abs(r['Mh'] - MH_T) >= 1e-3:
            return False, r
        for dn in (1e-4, -1e-4):
            z2, ok2, _, _ = solve_fixed_n_eps(n + dn, 1.0, z, lam_sign=lam_sign)
            if not ok2:
                return False, r
            _, r2 = G(z2, n + dn, 1.0)
            if abs(r2['Mh'] - MH_T) >= 0.1:
                return False, r
        return True, r


def refine_brackets(variant, table):
    solved = sorted([v for v in table.values() if v['cls'] == 'SOLVED'], key=lambda v: v['n'])
    roots = []
    for a, b in zip(solved[:-1], solved[1:]):
        if abs(b['n'] - a['n']) > 0.0501:
            continue
        if (a['Mh'] - MH_T) * (b['Mh'] - MH_T) <= 0 and np.sign(a['lam_s']) == np.sign(b['lam_s']):
            sgn = float(np.sign(a['lam_s']))
            zl = [np.array(a['z'], float)]

            def h(n):
                with L.ld_mode(variant):
                    z, ok, gmax, lam = solve_fixed_n_eps(n, 1.0, zl[0], lam_sign=sgn)
                    if not ok:
                        raise RuntimeError('fixed-n solve failed or changed sheet at %.6f' % n)
                    zl[0] = z
                    _, r = G(z, n, 1.0)
                    if abs(n - b['n']) < 1e-12 and abs(r['Mt'] - b['Mt']) > 0.01:
                        raise RuntimeError('the continuation reached a different solution at the bracket end')
                return r['Mh'] - MH_T
            try:
                r_n = brentq(h, a['n'], b['n'], xtol=1e-7)
                ok, r = validate_root(variant, r_n, zl[0], sgn)
            except Exception as ex:
                roots.append(dict(bracket=[a['n'], b['n']], valid=False, error=str(ex)[:160]))
                continue
            roots.append(dict(bracket=[a['n'], b['n']], n=r_n, valid=ok, **(point_info(r) if r is not None else {})))
    return roots


def tier(f):
    if f['a'] and f['b'] and f['c'] and f['d']:
        return 0
    if f['a'] and f['b']:
        return 1
    return 2


def main():
    import multiprocessing as mp
    startup()
    zM, nM, xS, rec3 = controls()
    save()
    say('\n================ Method B, step 1: the eps = 0 branch in n (lambda_s > 0 sheet) ================')
    t = time.time()
    RANK[0] = RANK[1] = 0
    starts, info0 = eps0_branch(xS)
    rank_steps, rank_bad = RANK[1], RANK[0]
    REC['records']['S3_eps0'] = dict(info0, n_starts=len(starts))
    say('eps = 0 branch: %d of 76 grid starts; failed corrections %s (%.0f s)' % (len(starts), info0['failed'],
                                                                                  time.time() - t))
    xS2, infoS2 = find_s1_prime(starts)
    REC['records']['S1_prime'] = None if xS2 is None else dict(n=float(xS2[7]), **infoS2)
    say("S1' (second legs-off fit): %s" % REC['records']['S1_prime'])
    save()
    say('\n================ Method B, step 2: eps paths (P at every grid n; R at 1.10, 1.45, 2.50) ================')
    rerun = os.environ.get('LDP_RERUN_FROM')
    prev = None
    if rerun:
        prev = json.loads(pathlib.Path(rerun).read_text(encoding='utf-8'))['B']['P']
        redo = [n for n in GRID if prev['%.2f' % n]['cls'] != 'SOLVED' and (prev['%.2f' % n].get('eps_max') or 0) >= 1.0]
        REC['records']['rerun'] = dict(source=rerun, rerun_points=redo)
        say('run 2 (declared deviation): re-running the %d P points whose run-1 path reached eps >= 1: %s'
            % (len(redo), redo))
    jobs = [(n, starts[n], 'P') for n in GRID if n in starts and (prev is None or n in redo)] + \
           [(n, starts[n], 'R') for n in (1.1, 1.45, 2.5) if n in starts]
    t = time.time()
    with mp.get_context('spawn').Pool(processes=10) as pool:
        outs = pool.map(eps_path_at_n, jobs, chunksize=1)
    say('eps paths done (%.0f s)' % (time.time() - t))
    tableP = {o['n']: o for o in outs if o['variant'] == 'P'}
    if prev is not None:
        for n in GRID:
            if n not in tableP and prev['%.2f' % n]['cls'] not in ('NO-SHEET',) and n in starts:
                tableP[n] = dict(prev['%.2f' % n], from_run1=True)
    tableR = {o['n']: o for o in outs if o['variant'] == 'R'}
    pole_end = info0['ends'].get('-1.0', {})
    for n in GRID:
        if n not in tableP:
            if pole_end.get('end') == 'POLE' and n < pole_end.get('n_end', -1):
                tableP[n] = dict(n=n, cls='NO-SHEET', reason='below the verified eps = 0 pole end of the S1 sheet')
            else:
                tableP[n] = dict(n=n, cls='UNDECIDED', reason='no eps = 0 start on the S1 sheet')
        o = tableP[n]
        say('P n = %.2f  %-9s eps_max %s  %s' % (n, o['cls'], None if 'eps_max' not in o else round(o['eps_max'], 4),
                                               '' if o['cls'] != 'SOLVED' else
                                               'M_h %.2f  M_t %.3f  lam_s %+.4f  cons %s  f(k_tr) %.3f'
                                               % (o['Mh'], o['Mt'], o['lam_s'], o['consistent'], o['f_ktr'])))
    REC['B']['P'] = {('%.2f' % n): tableP[n] for n in GRID}
    REC['B']['R_control'] = {('%.2f' % n): v for n, v in tableR.items()}
    rank_steps += sum(o.get('rank', [0, 0])[1] for o in outs)
    rank_bad += sum(o.get('rank', [0, 0])[0] for o in outs)
    save()
    gP = {r[0]: r for r in rec3['central']['P']['scan']['grid'] if r[1] is not None}
    gR = {r[0]: r for r in rec3['central']['R']['scan']['grid'] if r[1] is not None}

    def cmp(table, g, ns):
        e = []
        for n in ns:
            o = table.get(n)
            if o and o.get('cls') == 'SOLVED' and n in g:
                e.append((abs(o['Mt'] - g[n][2]), abs(o['Mh'] - (g[n][1] + MH_T))))
            else:
                e.append((float('inf'), float('inf')))
        return e
    e3, e4 = cmp(tableP, gP, (1.55, 2.0, 2.5)), cmp(tableR, gR, (1.1, 1.45, 2.5))
    ok3 = all(a < 0.01 and b < 0.1 for a, b in e3)
    ok4 = all(a < 0.1 and b < 0.1 for a, b in e4)
    REC['records']['C-P3_match'] = ok3
    ctrl('C-P3', ok3 or ok4, "run 3's P points (dM_t, dM_h) at 1.55, 2.0, 2.5: %s%s"
         % ([(round(a, 4), round(b, 4)) for a, b in e3], '' if ok3 else ' (mismatch recorded; C-P4 decides)'))
    ctrl('C-P4', ok4, "run 3's R points (dM_t, dM_h) at 1.10, 1.45, 2.50: %s" % [(round(a, 4), round(b, 4)) for a, b in e4])
    say('\n================ Method B, step 3: genuine brackets at eps = 1 ================')
    rootsP = refine_brackets('P', tableP)
    REC['B']['P_roots'] = rootsP
    say('P brackets/roots: %s' % rootsP)
    save()
    say('\n================ Method A: the fitted curve in eps (variant P from S1 and S1\'; R as record S4) ================')
    A_P = {}
    for lab, xs in (('S1', xS), ("S1'", xS2)):
        if xs is None:
            A_P[lab] = dict(start=lab, end='NUMERICAL', reason='start not found')
            continue
        t = time.time()
        RANK[0] = RANK[1] = 0
        try:
            A_P[lab] = method_A('P', xs, lab)
        except Exception as ex:
            A_P[lab] = dict(start=lab, end='NUMERICAL', reason='exception: %s' % str(ex)[:160])
        rank_steps += RANK[1]; rank_bad += RANK[0]
        say('Method A (P, from %s): end %s (%s), %s steps, folds %s, fit %s (%.0f s)'
            % (lab, A_P[lab]['end'], A_P[lab].get('reason'), A_P[lab].get('steps'), A_P[lab].get('folds'),
               A_P[lab].get('fit'), time.time() - t))
    REC['A']['P'] = A_P
    save()
    try:
        A_R = method_A('R', xS, 'S1')
    except Exception as ex:
        A_R = dict(end='EXCEPTION', reason=str(ex)[:160])
    say('Method A (R from S1, record S4): end %s (%s), folds %s, fit %s' % (A_R['end'], A_R.get('reason'),
                                                                         A_R.get('folds'), A_R.get('fit')))
    REC['A']['R_record'] = A_R
    frac = rank_bad / max(rank_steps, 1)
    ctrl('C-P5', frac <= 0.05, 'rank-deficient tangents: %d of %d (%.1f %%)' % (rank_bad, rank_steps, 100 * frac))
    save()
    # decision (protocol section 1)
    fits = []
    for lab, a in A_P.items():
        if a['end'] == 'REACHED' and 'fit' in a:
            f = a['fit']
            ok, r = validate_root('P', f['n'], f['z'], float(np.sign(f['lam_s'])))
            if ok:
                fits.append(dict(source='A-' + lab, n=f['n'], **point_info(r)))
            else:
                fits.append(dict(source='A-' + lab, n=f['n'], unvalidated=True))
    for rt in rootsP:
        if rt.get('valid'):
            fits.append(dict(source='B', **{k: rt[k] for k in rt if k not in ('bracket', 'valid')}))
    valid_fits = [f for f in fits if not f.get('unvalidated')]
    unvalidated = [f for f in fits if f.get('unvalidated')] + [rt for rt in rootsP if not rt.get('valid')]
    ndec = sum(1 for v in tableP.values() if v['cls'] in ('SOLVED', 'FOLDED', 'POLE', 'NO-SHEET'))
    ctrl_ok = all(v['ok'] for v in REC['controls'].values())
    if valid_fits:
        valid_fits.sort(key=lambda f: (tier(f), abs(f['n'] - 1.558)))
        best = valid_fits[0]
        if tier(best) > 0 and unvalidated:
            labP, why = 'INCONCLUSIVE', 'the best validated fit (n = %.5f) is not consistent and there are ' \
                                        'unvalidated brackets/fits: %s' % (best['n'], unvalidated)
        elif tier(best) == 2:
            labP, why = 'FAIL', 'the best fit (n = %.5f) is non-perturbative (a %s, b %s)' % (best['n'], best['a'], best['b'])
        elif tier(best) == 1:
            labP, why = 'INCONCLUSIVE', 'the best fit (n = %.5f) violates only (c) or (d)' % best['n']
        else:
            labP, why = 'CONSISTENT-FIT', 'a consistent fit at n = %.5f with M_t = %.4f GeV; PENDING (stage 2: ' \
                                          'the 16 variants)' % (best['n'], best['Mt'])
        REC['labels']['fits'] = valid_fits
    else:
        ends = {lab: a['end'] for lab, a in A_P.items()}
        structural = all(e in ('FOLD-BACK', 'EXIT', 'POLE') for e in ends.values())
        if unvalidated:
            labP, why = 'INCONCLUSIVE', 'genuine brackets/fits that failed refinement or validation: %s' % unvalidated
        elif ndec >= 38 and structural:
            labP, why = 'FAIL', 'no genuine bracket or fit; Method B decided %d of 76; Method A ended %s' % (ndec, ends)
        else:
            labP, why = 'INCONCLUSIVE', 'no genuine fit, but Method B decided %d of 76 and Method A ended %s' \
                        % (ndec, ends)
    if not ctrl_ok:
        verdict = 'INVALID (a control failed)'
    elif labP == 'FAIL':
        verdict = 'BROKEN'
    elif labP == 'CONSISTENT-FIT':
        verdict = 'PENDING (stage 2)'
    else:
        verdict = 'INCONCLUSIVE'
    REC['labels'].update(P=labP, reason=why, decided=ndec, verdict_LD=verdict)
    say('\nSUMMARY LD-P: controls all pass = %s; P: %s (%s); Test LD verdict with R FAIL: %s; time %.0f s'
        % (ctrl_ok, labP, why, verdict, time.time() - T0))
    save()


if __name__ == '__main__':
    main()
