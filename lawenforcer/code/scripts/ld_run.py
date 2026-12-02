"""ld_run.py -- Test LD, the frozen protocol RESULTS_2026-09-27_testLD_covariant_majorana.md: Test M with the
PS-covariant Majorana carrier Delta_R = (10,1,3) (variant R) and with its parity partner Delta_L coupling too (variant P).

Imported unchanged and hash-checked (protocol 0.2 rule 3): pt_engine (E), pl_common (C), jl_common (J), mp_common (M);
the reconciler's tensor check LD_reconcile_check.py is run as a subprocess (K-LD3). No startup() of theirs is called.
pl_common's own rebinding E.upper_start = pl_upper_start stays in force, as in Test M.

Run-time rebindings (protocol 0.2 rule 4), installed and removed by ld_mode():
  E.CONTENTS['composite'] -> the LD entry (scalars + (10,1,3) carrier data);  E.ps_rhs -> the covariant-leg wrapper;
  E.heavy_spectrum -> the 'general' branch;  E.diagnostics -> wrapper (variant P: Weinberg correction; W13: class
  perturbativity);  E.upper_start -> LD copy of pl_upper_start appending the class state (W13 only);
  mp_common.CONTENTS gains LD, LD0, LD15 so that mp_common.fit (Test M's fit rule) is called unchanged.
All coefficients are in ENGINE units (f = M_N/w = f_Delta/sqrt2, F = f^2); derivation in
notes/ld_fvs_derivations_2026-09-27/LD_reconcile.txt.
"""
import sys, os, pathlib, hashlib, math, json, time, subprocess, contextlib
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import mp_common as M                     # imports jl_common (J), pt_engine (E), pl_common (C)
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq

E, C, J = M.E, M.C, M.J
ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_testLD_covariant_majorana.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '8b782890fd394d2b08430418638b872be4e433ec366559dd800e858e07d1189c'
CHECK_SCRIPT = ROOT / "studies/ld_fvs_derivations_2026-09-27/LD_reconcile_check.py"
PINNED = {
    'pt_engine.py': (E.__file__, '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'),
    'pl_common.py': (C.__file__, 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e'),
    'jl_common.py': (J.__file__, '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69'),
    'mp_common.py': (M.__file__, '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0'),
    'LD_reconcile_check.py': (str(CHECK_SCRIPT), '8582ceea38cb89cbffa9f5cd3fe9c8e6018cee3e2943c7129d3b1547288aea38'),
}
K1 = E.K1
PI = math.pi
RT4PI = math.sqrt(4 * PI)
MH_T, MT_EXP = M.MH_T, M.MT_EXP
REC = dict(controls={}, central={}, variants={}, records={}, labels={})
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def protocol_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def startup():
    h = protocol_hash()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if EXPECTED_SHA is not None and h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check =', 'PASS' if EXPECTED_SHA is not None else 'NOT SET (draft run: K-LD0 FAILS)')
    ok = True
    for name, (path, exp) in PINNED.items():
        s = sha_file(path)
        say('%s sha256 = %s -> %s' % (name, s, 'PASS' if s == exp else 'FAIL'))
        ok = ok and s == exp
    say('source_sha256 ld_run.py =', sha_file(__file__))
    if not sys.version.startswith('3.12'):
        say('ABORT: the Codex CPython 3.12 runtime is required'); sys.exit(4)
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
    say('run_started', time.strftime('%Y-%m-%d %H:%M:%S'))
    REC['controls']['K-LD0'] = dict(ok=bool(ok and EXPECTED_SHA is not None and h == EXPECTED_SHA), prefix=h)
    if not ok:
        say('ABORT: a pinned file differs')
        sys.exit(3)
    return h


def save():
    REC['seconds'] = round(time.time() - T0, 1)
    txt = json.dumps(REC, indent=1, default=E.json_default)
    (RESULTS / 'ld_run.json').write_text(txt, encoding='utf-8')
    tag = os.environ.get('LD_RUN')
    if tag:
        (RESULTS / ('ld_run_%s.json' % tag)).write_text(txt, encoding='utf-8')


# ----------------------------------------------------------------------------------------------------------------
# 1. content, carrier and the ld_mode context manager
# ----------------------------------------------------------------------------------------------------------------
SC_LD = [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
SC_LD0 = SC_LD[:3]
SC_LD15 = SC_LD + [('15', '1', '1', 0.5)]
CARRIER = dict(s_rep=('10', '1', '3'), cW=1.0 / math.sqrt(2.0), c4s=4.5, cRs=2.0, a44=22.5, a4R=18.0, aRR=9.0,
               hRR=3.0)
INC = {'R': (3.75, 3.25, 4.5), 'P': (7.5, 7.0, 4.5)}      # 16pi^2 (dyt, dyn, df) / (yt F, yn F, f F)
YC12 = {'R': (7.5, 0.0, 15.0), 'P': (15.0, 15.0, 15.0)}   # W12: two-loop trace / F per (SU4, SU2L, SU2R)
# W13 classes: Delta_R pairs (a, b) in the order of y[9:18]; Delta_L pairs in y[18:21] (variant P)
RCLS = [('u', 'u'), ('u', 'd'), ('d', 'd'), ('u', 'n'), ('u', 'e'), ('d', 'n'), ('d', 'e'), ('n', 'e'), ('e', 'e')]
LCLS = [('q', 'q'), ('q', 'l'), ('l', 'l')]
W_R = {'n': {'nn': 1.0, 'ne': 0.5, 'un': 1.5, 'dn': 0.75}, 'e': {'ee': 1.0, 'ne': 0.5, 'de': 1.5, 'ue': 0.75},
       'u': {'uu': 2.0, 'ud': 1.0, 'un': 0.5, 'ue': 0.25}, 'd': {'dd': 2.0, 'ud': 1.0, 'de': 0.5, 'dn': 0.25}}
W_L = {'q': {'qq': 3.0, 'ql': 0.75}, 'l': {'ll': 1.5, 'ql': 2.25}}

ORIG = dict(ps_rhs=E.ps_rhs, heavy=E.heavy_spectrum, diag=E.diagnostics, upper=E.upper_start, solveQ=C.solve_Q)
ORIG_COMP = E.CONTENTS['composite']
ORIG_MPC_OBJ = M.CONTENTS
ORIG_MPC_ITEMS = dict(M.CONTENTS)
S_DEFAULT = dict(active=False, variant='R', eps=1.0, w12=False, w13=False, passthrough=False)
S = dict(S_DEFAULT)


def class_F(y, variant):
    """Squared class couplings: dict name -> F_c (nn from y[5])."""
    Fc = {'nn': y[5] * y[5]}
    for i, (a, b) in enumerate(RCLS):
        Fc[a + b] = y[9 + i] * y[9 + i]
    if variant == 'P':
        for i, (a, b) in enumerate(LCLS):
            Fc[a + b] = y[18 + i] * y[18 + i]
    return Fc


def class_Y2(Fc, variant):
    Y2R = {x: 2.0 * sum(w * Fc[c] for c, w in W_R[x].items()) for x in W_R}
    if variant == 'P':
        Y2L = {x: 2.0 * sum(w * Fc[c] for c, w in W_L[x].items()) for x in W_L}
    else:
        Y2L = {'q': 0.0, 'l': 0.0}
    return Y2R, Y2L


def n_extra(variant, w13):
    return 0 if not w13 else (9 if variant == 'R' else 12)


def ld_rhs(t, y, P):
    out = list(ORIG['ps_rhs'](t, y, P))
    variant, eps, w13 = S['variant'], S['eps'], S['w13']
    nx = n_extra(variant, w13)
    if not (P['has_s'] and P['has_N']):
        return out + [0.0] * nx
    yt, yn, f = y[3], y[4], y[5]
    F = f * f
    if not w13:
        a3, a4, a5 = INC[variant]
        out[3] += eps * K1 * yt * a3 * F
        out[4] += eps * K1 * yn * a4 * F
        out[5] += eps * K1 * f * a5 * F
        if S['w12'] and P['gl'] >= 2:
            Yc = YC12[variant]
            for a in range(3):
                out[a] -= eps * y[a] ** 3 * K1 * K1 * Yc[a] * F
        return out
    # W13: class-resolved system (protocol section 3)
    g4, gL, gR = y[0], y[1], y[2]
    GR = 45.0 / 4.0 * g4 * g4 + 4.5 * gR * gR
    GL = 45.0 / 4.0 * g4 * g4 + 4.5 * gL * gL
    Fc = class_F(y, variant)
    Y2R, Y2L = class_Y2(Fc, variant)
    DR = {'u': 2 * yt * yt, 'd': 0.0, 'n': 2 * yn * yn, 'e': 0.0}
    DL = {'q': yt * yt, 'l': yn * yn}
    out[3] += eps * K1 * yt * (0.5 * Y2R['u'] + 0.5 * Y2L['q'])
    out[4] += eps * K1 * yn * (0.5 * Y2R['n'] + 0.5 * Y2L['l'] - 0.5 * F)
    out[5] += eps * K1 * f * (Y2R['n'] - 3.0 * F)
    wf_mix = 0.5 * (Fc['ue'] + Fc['dn'])
    for i, (a, b) in enumerate(RCLS):
        c = a + b
        wf = wf_mix if c in ('ue', 'dn') else Fc[c]
        rate = 0.5 * (Y2R[a] + Y2R[b]) + wf + 0.5 * (DR[a] + DR[b]) - GR
        out.append(K1 * y[9 + i] * rate)
    if variant == 'P':
        for i, (a, b) in enumerate(LCLS):
            c = a + b
            rate = 0.5 * (Y2L[a] + Y2L[b]) + Fc[c] + 0.5 * (DL[a] + DL[b]) - GL
            out.append(K1 * y[18 + i] * rate)
    return out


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


def ld_heavy(g4, gR, lam_s, f, mR, content_name='composite'):
    return ORIG['heavy'](g4, gR, lam_s, f, mR, 'general')


def ld_diag(tr, cfg):
    d = ORIG['diag'](tr, cfg)
    info = dict(I_extra=0.0)
    if S['variant'] == 'P' and not S['passthrough']:
        tN = math.log(d['neutrino']['M_N'])
        tm = tr.tm
        if tr.v3 is None and tN > tm:
            def integrand(t):
                y = E.ps_state(tr, t)[0]
                if S['w13']:
                    Y2R, Y2L = class_Y2(class_F(y, 'P'), 'P')
                    return K1 * Y2L['l']
                return K1 * 7.5 * y[5] * y[5]
            I = quad(integrand, tm, tN, limit=200, epsabs=1e-13, epsrel=1e-11)[0]
            fac = math.exp(-I)
            for k in ('m_nu3_min_eV', 'eta_W', 'eta_W_PS_part'):
                d['neutrino'][k] *= fac
            info['I_extra'] = I
            info['tm_tN'] = (tm, tN)
    if S['w13']:
        mx = 0.0
        for (seg, hs, hn) in tr.segments:
            tt = np.linspace(seg.t[0], seg.t[-1], 600)
            Y = seg.sol(tt)
            if Y.shape[0] > 9:
                mx = max(mx, float(np.nanmax(np.abs(Y[9:]))))
        info['class_max'] = mx
        d['perturbative'] = bool(d['perturbative'] and mx < RT4PI)
    d['ld'] = info
    return d


def ld_upper(x, n, cfg):
    """LD copy of pl_common.pl_upper_start (mode 'free', Planck quartics) that appends the W13 class state, every class
    equal to f at Lambda."""
    tR, u, aU = x
    tL = tR + u
    g = math.sqrt(4 * PI / aU)
    mode = cfg.get('pl_yukawa', 'spectral')
    if mode != 'free' or cfg['quartics'] == 'spectral':
        raise ValueError('W13 upper start is defined for free Yukawas with Planck quartics only')
    yt, yn, f = cfg['pl_yuk_L']
    yL = [g, g, g, yt, yn, f, 0.0, 0.0, 0.0] + [f] * n_extra(S['variant'], True)
    tk = math.log(cfg['k_tr'])
    P = E.ps_params(cfg, True, True); P['freeze_quartics'] = True
    up = E.integrate(E.ps_rhs, tL, tk, yL, args=(P,), dense=False)
    yk = list(up.y[:, -1])
    q = cfg.get('pl_q_ktr', (0.0, 0.0, 0.0))
    yk[6], yk[7], yk[8] = float(q[0]), float(q[1]), float(q[2])
    return tk, yk, up


@contextlib.contextmanager
def ld_mode(variant='R', eps=1.0, w12=False, w13=False, passthrough=False, scalars=None):
    orig_comp = E.CONTENTS['composite']
    orig_mpc = dict(M.CONTENTS)
    new = dict(orig_comp)
    if not passthrough:
        new.update(CARRIER)
    new['scalars'] = list(scalars if scalars is not None else (M.SC_LRT if passthrough else SC_LD))
    new['b'], new['bab'] = E.ps_gauge_coeffs(E.FERMIONS_PS, new['scalars'])
    S.update(active=True, variant=variant, eps=float(eps), w12=bool(w12), w13=bool(w13), passthrough=bool(passthrough))
    E.CONTENTS['composite'] = new
    E.ps_rhs = ld_rhs
    if not passthrough:
        C.solve_Q = ld_solve_Q
        E.heavy_spectrum = ld_heavy
        if variant == 'P' or w13:
            E.diagnostics = ld_diag
        if w13:
            E.upper_start = ld_upper
    M.CONTENTS['LD'], M.CONTENTS['LD0'], M.CONTENTS['LD15'] = SC_LD, SC_LD0, SC_LD15
    try:
        yield new
    finally:
        E.CONTENTS['composite'] = orig_comp
        E.ps_rhs, E.heavy_spectrum, E.diagnostics, E.upper_start = (ORIG['ps_rhs'], ORIG['heavy'], ORIG['diag'],
                                                                    ORIG['upper'])
        C.solve_Q = ORIG['solveQ']
        M.CONTENTS.clear(); M.CONTENTS.update(orig_mpc)
        S.clear(); S.update(S_DEFAULT)


def restored_ok():
    return bool(E.ps_rhs is ORIG['ps_rhs'] and E.heavy_spectrum is ORIG['heavy'] and E.diagnostics is ORIG['diag']
                and E.upper_start is ORIG['upper'] and C.solve_Q is ORIG['solveQ'] and E.CONTENTS['composite'] is ORIG_COMP
                and M.CONTENTS is ORIG_MPC_OBJ and set(M.CONTENTS) == set(ORIG_MPC_ITEMS)
                and all(M.CONTENTS[k] is ORIG_MPC_ITEMS[k] for k in ORIG_MPC_ITEMS) and S == S_DEFAULT)


# ----------------------------------------------------------------------------------------------------------------
# 2. solving and fitting (Test M's rule with an explicit continuation state, and the (k_tr, n) map's validation)
# ----------------------------------------------------------------------------------------------------------------
def mkstate(g):
    return dict(u=np.array(g[0], float), Mt=float(g[1]), s=None)


def snap(st):
    return ([float(v) for v in st['u']], float(st['Mt']))


def solve_at(content, n, kw, guess):
    """One Q solve at fixed n (inside the caller's ld_mode). Returns the solve dict or raises."""
    with J.swap_content(M.CONTENTS[content]):
        st = mkstate(guess)
        s = M.q_at(n, kw, st, (np.array(guess[0], float), float(guess[1])))
    return s


def eps_path(content, kw, base_guess, n=1.5):
    """Guess path (protocol 1.6): Q at n = 1.5 for eps = 0, 0.25, 0.5, 0.75, 1, each solution seeding the next.
    Returns (guess, eps_max, rows). The previous eps is restored afterwards."""
    prev = S['eps']
    u, Mt = np.array(base_guess[0], float), float(base_guess[1])
    eps_max, rows = None, []
    try:
        for eps in (0.0, 0.25, 0.5, 0.75, 1.0):
            S['eps'] = eps
            try:
                s = solve_at(content, n, kw, (u, Mt))
                u, Mt = np.array(s['u'], float), float(s['point']['Mt'])
                eps_max = eps
                rows.append(dict(eps=eps, Mt=Mt, Mh=float(s['point']['Mh']), f_ktr=float(s['point']['y_ktr'][5])))
            except Exception as ex:
                rows.append(dict(eps=eps, error=str(ex)[:160]))
                break
    finally:
        S['eps'] = prev
    return (u, Mt), eps_max, rows


def rule_fit(kw, state, fb):
    """Test M's rule (mp_common.fit: bracket (1.30, 1.65) widened by 0.15 up to six times, then the grid 0.25 .. 4.0,
    brentq xtol 1e-6), re-implemented with the caller's explicit continuation state as pbm_common._fallback_fit.
    Every exception is caught: returns (n*, s, info) or (None, None, info)."""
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
        say('    rule: bracket search failed (%s); trying the grid' % str(ex)[:120])
    grid = None
    if br is None:
        grid = []
        for n in [0.25 * k for k in range(1, 17)]:
            try:
                grid.append((n, hh(n)))
            except Exception:
                grid.append((n, None))
        fin = [(n, v) for (n, v) in grid if v is not None and np.isfinite(v)]
        for (n1, v1), (n2, v2) in zip(fin[:-1], fin[1:]):
            if v1 * v2 <= 0:
                br = (n1, n2)
                break
        if br is None:
            return None, None, dict(error='rule: no bracket in [0.25, 4.0]', grid=grid)
    try:
        nstar = brentq(hh, br[0], br[1], xtol=1e-6)
        s = M.q_at(nstar, kw, state, fb)
    except Exception as ex:
        return None, None, dict(error='rule: brentq/solve failed in %s (%s)' % (list(br), str(ex)[:120]), grid=grid)
    return nstar, s, dict(bracket=list(br), grid=grid)


def valid_state(kw, n, state, fb):
    """|M_h(n) - 125.20| < 1e-3 GeV from the continuation state, and |M_h(n +- 1e-4) - 125.20| < 0.1 GeV."""
    s = M.q_at(n, kw, state, fb)
    if abs(s['point']['Mh'] - MH_T) >= 1e-3:
        return False, s
    st2 = dict(u=np.array(state['u'], float), Mt=float(state['Mt']), s=None)
    for dn in (1e-4, -1e-4):
        try:
            h = M.q_at(n + dn, kw, st2, fb)['point']['Mh'] - MH_T
        except Exception:
            return False, s
        if abs(h) >= 0.1:
            return False, s
    s = M.q_at(n, kw, state, fb)
    return True, s


def scan_roots(kw, guess, fb, n0=1.5, step=0.05, lo=0.25, hi=4.0):
    """Grid scan of M_h(n) - 125.20 with continuation, outward from n0; a genuine bracket has a sign change and the
    same sign of lambda_s at the removal scale (not straddling the Schur-complement pole)."""
    grid = [round(lo + step * i, 4) for i in range(int(round((hi - lo) / step)) + 1)]
    i0 = min(range(len(grid)), key=lambda i: abs(grid[i] - n0))
    rows, dirs = {}, []
    refine = os.environ.get('LD_SCAN_REFINE') == '1'

    def q_refined(n_prev, n, st):
        """Run 4 (declared deviation): on failure, approach n from the last solved n_prev in halved sub-steps
        (2, 4 or 8 sub-steps), each sub-step seeding the next."""
        try:
            return M.q_at(n, kw, st, fb)
        except Exception:
            if not refine or n_prev is None:
                raise
        for depth in (2, 4, 8):
            st2 = dict(u=np.array(st['u'], float), Mt=float(st['Mt']), s=None)
            try:
                for j in range(1, depth + 1):
                    sj = M.q_at(n_prev + (n - n_prev) * j / depth, kw, st2, fb)
                st.update(u=st2['u'], Mt=st2['Mt'], s=st2['s'])
                return sj
            except Exception:
                continue
        raise RuntimeError('no Q solution at n = %.6f (refined sub-steps failed)' % n)
    for seq in (grid[i0:], grid[:i0][::-1]):
        st = mkstate(guess)
        fails, reached = 0, True
        n_prev = None
        for n in seq:
            try:
                s = q_refined(n_prev, n, st)
                n_prev = n
                cons = M.consistency(s, kw)
                rows[n] = dict(h=float(s['point']['Mh'] - MH_T), Mt=float(s['point']['Mt']),
                               lam_s=float(cons['lam_s_removal']), consistent=bool(cons['consistent']), snap=snap(st))
                fails = 0
            except Exception as ex:
                rows[n] = dict(error=str(ex)[:120])
                fails += 1
                if fails >= 3:
                    reached = False
                    break
        dirs.append(dict(first=seq[0] if seq else None, last=seq[-1] if seq else None, reached_end=reached))
    ns = sorted(n for n in rows if 'error' not in rows[n])
    brackets = []
    for a, b in zip(ns[:-1], ns[1:]):
        ra, rb = rows[a], rows[b]
        if b - a > 1.01 * step:
            continue
        if ra['h'] * rb['h'] <= 0 and np.sign(ra['lam_s']) == np.sign(rb['lam_s']):
            brackets.append((a, b))
    return rows, brackets, dict(n_grid=len(grid), n_solved=len(ns), directions=dirs)


def summary_of(s, n, label, kw):
    out = M.summarize(s, n, label, kw, say)
    out['u'] = [float(v) for v in s['u']]
    pt = s['point']
    out['f_D_ktr'] = math.sqrt(2.0) * pt['y_ktr'][5]
    out['f_D_mR'] = math.sqrt(2.0) * pt['y_mR'][5]
    out['f_D_ge_rt4pi'] = bool(out['f_D_ktr'] >= RT4PI or out['f_D_mR'] >= RT4PI)
    out['yt_mR'] = pt['y_mR'][3]
    out['r'] = math.sqrt(2.0) * pt['y_mR'][5] / pt['y_mR'][2]
    out['ld_diag'] = pt['diag'].get('ld')
    out['y_ktr_full'] = [float(v) for v in pt['y_ktr']]
    return out


def fit(content, kw, label, guess, n0=1.5):
    """Protocol 1.6: Test M's rule from the guess, validated; if its root is not a genuine fit, or is not CONSISTENT,
    the grid scan looks for genuine roots, and a consistent one nearest 1.5 is preferred. Returns (record, s) with
    record['error'] on failure (s is then None)."""
    t = time.time()
    with J.swap_content(M.CONTENTS[content]):
        fb = (np.array(guess[0], float), float(guess[1]))
        state = mkstate(guess)
        cand = []
        try:
            nstar, s, info = rule_fit(kw, state, fb)
        except Exception as ex:
            nstar, s, info = None, None, dict(error='rule: exception %s' % str(ex)[:120])
        if nstar is not None:
            try:
                ok, s2 = valid_state(kw, nstar, state, fb)
            except Exception as ex:
                ok, s2 = False, None
                say('  %s: validation failed (%s)' % (label, str(ex)[:120]))
            if ok:
                cons = M.consistency(s2, kw)
                if cons['consistent']:
                    out = summary_of(s2, nstar, label, kw)
                    out.update(fit_method='rule', seconds=round(time.time() - t, 1))
                    return out, s2
                cand.append((True, abs(nstar - n0), nstar, s2, 'rule'))
                say('  %s: the rule root n = %.6f is genuine but not consistent; scanning for a consistent root'
                    % (label, nstar))
            else:
                say('  %s: the rule returned n = %.6f, not a genuine fit; scanning' % (label, nstar))
        else:
            say('  %s: the rule found no root (%s); scanning' % (label, info.get('error')))
        rows, brackets, sinfo = scan_roots(kw, guess, fb, n0=n0)
        for (a, b) in brackets:
            st = mkstate(rows[a]['snap'])

            def hh(n):
                return M.q_at(n, kw, st, fb)['point']['Mh'] - MH_T
            try:
                r = brentq(hh, a, b, xtol=1e-7)
                ok, s3 = valid_state(kw, r, st, fb)
            except Exception as ex:
                say('  bracket (%.2f, %.2f): brentq failed (%s)' % (a, b, str(ex)[:120]))
                continue
            if ok:
                cons = M.consistency(s3, kw)
                cand.append((not cons['consistent'], abs(r - n0), r, s3, 'scan'))
        sinfo.update(brackets=brackets, rule=dict(n=nstar, error=info.get('error')),
                     grid=[(n, v.get('h'), v.get('Mt'), v.get('lam_s'), v.get('consistent'), v.get('error'))
                           for n, v in sorted(rows.items())])
        if cand:
            cand.sort(key=lambda z: (z[0], z[1]))
            _, _, r, s4, how = cand[0]
            out = summary_of(s4, r, label, kw)
            out.update(fit_method=how + ' (after scan)', scan=sinfo, other_roots=[float(z[2]) for z in cand[1:]],
                       seconds=round(time.time() - t, 1))
            return out, s4
        say('  %s: no genuine root (%d of %d grid points solved; directions %s)'
            % (label, sinfo['n_solved'], sinfo['n_grid'], sinfo['directions']))
        return dict(label=label, kw=kw, error='no genuine n* in [0.25, 4.0]', scan=sinfo,
                    seconds=round(time.time() - t, 1)), None


def pole_diagnosis(content, kw, guess, n=1.5):
    """Re-run the Lambda -> k_tr up-run alone (full legs, eps = 1) at the last iterate and record where f, or in W13
    any class coupling, exceeds sqrt(4 pi)."""
    u = np.array(guess[0], float)
    c = C.cfg_pl(n_target=n, **kw)
    tR, uu, aU = u[0], u[1], u[2]
    tL = tR + uu
    g = math.sqrt(4 * PI / aU)
    y0 = [g, g, g, u[3], u[4], u[5], 0.0, 0.0, 0.0] + [u[5]] * n_extra(S['variant'], S['w13'])
    tk = math.log(c['k_tr'])

    def ev(t, y, P):
        return RT4PI - max(abs(y[5]), max((abs(v) for v in y[9:]), default=0.0))
    ev.terminal = True
    prev = S['eps']
    S['eps'] = 1.0
    try:
        with J.swap_content(M.CONTENTS[content]):
            P = E.ps_params(c, True, True); P['freeze_quartics'] = True
            try:
                sol = E.integrate(E.ps_rhs, tL, tk, y0, args=(P,), dense=False, events=ev)
            except Exception as ex:
                return dict(error=str(ex)[:160], Lambda=math.exp(tL), k_tr=math.exp(tk))
    finally:
        S['eps'] = prev
    hit = sol.t_events[0]
    return dict(f_Lambda=float(u[5]), Lambda=math.exp(tL), k_tr=math.exp(tk),
                f_exceeds_rt4pi_at_GeV=(float(math.exp(hit[0])) if len(hit) else None),
                f_end=float(sol.y[5, -1]), t_end=float(sol.t[-1]))


# ----------------------------------------------------------------------------------------------------------------
# 3. controls
# ----------------------------------------------------------------------------------------------------------------
def ctrl(name, ok, detail=''):
    REC['controls'][name] = dict(ok=bool(ok), detail=detail)
    say('%-8s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail))
    return ok


def load_reconcile_module():
    """Import the hash-pinned reconciler check as a module (its checks run and print on import; stdout captured).
    It rebinds nothing in pt_engine; restored_ok() is checked afterwards."""
    import importlib.util, io, contextlib as cl
    spec = importlib.util.spec_from_file_location('LD_reconcile_check', str(CHECK_SCRIPT))
    mod = importlib.util.module_from_spec(spec)
    buf = io.StringIO()
    with cl.redirect_stdout(buf):
        spec.loader.exec_module(mod)
    return mod, buf.getvalue()


def controls():
    say('\n================ controls ================')
    # K-LD4 content
    bLD, babLD = E.ps_gauge_coeffs(E.FERMIONS_PS, SC_LD)
    bLD0, _ = E.ps_gauge_coeffs(E.FERMIONS_PS, SC_LD0)
    ok4 = (np.max(np.abs(bLD - [-14 / 3, 4, 4])) < 1e-12 and np.max(np.abs(bLD0 - [-14 / 3, 11 / 3, 11 / 3])) < 1e-12
           and babLD[1, 1] == babLD[2, 2] and babLD[1, 0] == babLD[2, 0] and babLD[0, 1] == babLD[0, 2]
           and babLD[1, 2] == babLD[2, 1])
    gen = E.CONTENTS['general']
    ok4 = ok4 and all(gen[k] == v for k, v in CARRIER.items() if k != 'cW') and abs(gen['cW'] - CARRIER['cW']) < 1e-15
    with ld_mode('R') as new:
        ok4 = ok4 and all(new[k] == gen[k] for k in CARRIER)
        with J.swap_content(SC_LD0) as n2:
            ok4 = ok4 and all(n2[k] == gen[k] for k in CARRIER)
    with J.swap_content(SC_LD) as n3:
        defect = n3['cW']
    ctrl('K-LD4', ok4 and defect == 0.5 and restored_ok(),
         'b(LD) = %s, b(LD0) = %s; carrier data inside ld_mode = CONTENTS[general]; swap_content alone keeps cW = %s'
         % (np.round(bLD, 12).tolist(), np.round(bLD0, 12).tolist(), defect))
    # K-LD2 rhs
    rng = np.random.default_rng(20260927)
    cfg = E.default_cfg()
    maxd0, inc_err, rows_ok = 0.0, 0.0, True
    for variant in ('R', 'P'):
        for gat in ((True, True), (True, False), (False, True), (False, False)):
            Pp = E.ps_params(cfg, *gat)
            for _ in range(200):
                y = list(rng.uniform(0.1, 1.2, 9)); y[6:9] = list(rng.uniform(-0.3, 0.5, 3))
                o = ORIG['ps_rhs'](0.0, y, Pp)
                with ld_mode(variant, eps=0.0):
                    o0 = E.ps_rhs(0.0, y, Pp)
                maxd0 = max(maxd0, max(abs(a - b) for a, b in zip(o, o0)))
                with ld_mode(variant, eps=1.0):
                    o1 = E.ps_rhs(0.0, y, Pp)
                if gat == (True, True):
                    F = y[5] ** 2
                    got = ((o1[3] - o[3]) / (K1 * y[3] * F), (o1[4] - o[4]) / (K1 * y[4] * F),
                           (o1[5] - o[5]) / (K1 * y[5] * F))
                    inc_err = max(inc_err, max(abs(a - b) for a, b in zip(got, INC[variant])))
                    rows_ok = rows_ok and all(o1[i] == o[i] for i in (0, 1, 2, 6, 7, 8))
                else:
                    rows_ok = rows_ok and all(a == b for a, b in zip(o1, o))
    ctrl('K-LD2', maxd0 == 0.0 and inc_err < 1e-10 and rows_ok and restored_ok(),
         'eps=0 max|diff| = %.1e; increment error %.1e; gauge/quartic rows unchanged %s' % (maxd0, inc_err, rows_ok))
    # K-LD7 W13 rhs: (i) covariant state = primary; (ii) Schur at yt = yn = 0; (iii) explicit LWX at random
    # non-covariant class states; (iv) the drift rates at the covariant point
    Pp = E.ps_params(cfg, True, True)
    e_cov, e_schur = 0.0, 0.0
    for variant in ('R', 'P'):
        for _ in range(50):
            y = list(rng.uniform(0.2, 1.0, 9)); y[6:9] = list(rng.uniform(-0.2, 0.4, 3))
            yc = y + [y[5]] * n_extra(variant, True)
            with ld_mode(variant):
                prim = E.ps_rhs(0.0, y, Pp)
            with ld_mode(variant, w13=True):
                w = E.ps_rhs(0.0, yc, Pp)
                e_cov = max(e_cov, max(abs(a - b) / max(abs(b), 1e-30) for a, b in zip(w[:9], prim)))
                y0 = list(y); y0[3] = 0.0; y0[4] = 0.0
                yc0 = y0 + [y0[5]] * n_extra(variant, True)
                w0 = E.ps_rhs(0.0, yc0, Pp)
                rates = [w0[5] / y0[5]] + [w0[9 + i] / yc0[9 + i] for i in range(9)]
                if variant == 'P':
                    ratesL = [w0[18 + i] / yc0[18 + i] for i in range(3)]
                    GLdiff = K1 * 4.5 * (y0[1] ** 2 - y0[2] ** 2)
                    e_schur = max(e_schur, max(abs(r - rates[0] + GLdiff) / abs(rates[0]) for r in ratesL))
                e_schur = max(e_schur, max(abs(r - rates[0]) / abs(rates[0]) for r in rates))
    RC, _ = load_reconcile_module()
    e_lwx = 0.0
    for trial in range(6):
        variant = 'P' if trial % 2 else 'R'
        g4, gL, gR = rng.uniform(0.4, 0.7, 3)
        yt, yn = rng.uniform(0.3, 0.9, 2)
        fR = {c: float(rng.uniform(0.4, 1.2)) for c in RC.CR}
        fL = {c: float(rng.uniform(0.4, 1.2)) for c in RC.CLc} if variant == 'P' else None
        y = [g4, gL, gR, yt, yn, fR['nn'], 0.1, 0.05, 0.2] + [fR[a + b] for (a, b) in RCLS]
        if variant == 'P':
            y += [fL[a + b] for (a, b) in LCLS]
        with ld_mode(variant, w13=True):
            o = E.ps_rhs(0.0, y, Pp)
        GR = 45.0 / 4.0 * g4 * g4 + 4.5 * gR * gR
        GL = 45.0 / 4.0 * g4 * g4 + 4.5 * gL * gL
        gq = 45.0 / 4.0 * g4 * g4 + 9.0 / 4.0 * gL * gL + 9.0 / 4.0 * gR * gR
        Ys, lab = RC.build(yt, yn, fR, fL)
        btot, _ = RC.beta_all(Ys)
        explicit = {}
        for side, fields in (('R', RC.FR), ('L', RC.FL)):
            if side == 'L' and fL is None:
                continue
            for kf, Cm in enumerate(fields):
                kx = lab.index((side, kf, 'x'))
                for i, j in zip(*np.nonzero(np.abs(Ys[kx]) > 0)):
                    explicit.setdefault(RC.cls(i, j), []).append(RC.proj(btot[kx], Ys[kx], i, j))
        kh = lab.index(('H', 1, 'x'))
        byt = RC.proj(btot[kh], Ys[kh], RC.iF(0, 0), RC.iFc(0, 0))
        byn = RC.proj(btot[kh], Ys[kh], RC.iF(3, 0), RC.iFc(3, 0))
        mine = {'nn': o[5] / (K1 * y[5]) + GR}
        for i, (a, b) in enumerate(RCLS):
            mine[a + b] = o[9 + i] / (K1 * y[9 + i]) + GR
        if variant == 'P':
            for i, (a, b) in enumerate(LCLS):
                mine[a + b] = o[18 + i] / (K1 * y[18 + i]) + GL
        for c, vals in explicit.items():
            e_lwx = max(e_lwx, max(abs(v - mine[c]) for v in vals))
        e_lwx = max(e_lwx, abs(o[3] / (K1 * yt) + gq - byt), abs(o[4] / (K1 * yn) + gq - byn))
    # drift rates at a covariant state (all classes = f), from ld_rhs
    yt, yn, f = 0.6, 0.4, 0.9
    y = [0.55, 0.52, 0.52, yt, yn, f, 0.1, 0.05, 0.2] + [f] * 12
    with ld_mode('P', w13=True):
        o = E.ps_rhs(0.0, y, Pp)
    r = {'nn': o[5] / f}
    for i, (a, b) in enumerate(RCLS):
        r[a + b] = o[9 + i] / f
    for i, (a, b) in enumerate(LCLS):
        r[a + b] = o[18 + i] / f

    def dln(Wt):
        tot = sum(Wt.values())
        return sum(wt * 2 * r[c] for c, wt in Wt.items()) / tot
    dr = dict(u_over_n=dln(W_R['u']) - dln(W_R['n']), u_over_F=dln(W_R['u']) - 2 * r['nn'],
              n_over_F=dln(W_R['n']) - 2 * r['nn'], q_over_l=dln(W_L['q']) - dln(W_L['l']))
    ex = dict(u_over_n=K1 * 34 / 15 * (yt * yt - yn * yn), u_over_F=K1 * (46 * yt * yt - 56 * yn * yn) / 15,
              n_over_F=K1 * (12 * yt * yt - 22 * yn * yn) / 15, q_over_l=K1 * 1.2 * (yt * yt - yn * yn))
    e_drift = max(abs(dr[k] - ex[k]) / abs(ex[k]) for k in ex)
    ctrl('K-LD7', e_cov < 1e-14 and e_schur < 1e-14 and e_lwx < 1e-11 and e_drift < 1e-12 and restored_ok(),
         'covariant rows 0-8 vs primary %.1e rel; Schur at yt = yn = 0 %.1e; explicit LWX at 6 non-covariant states '
         '%.1e; drift rates %.1e rel' % (e_cov, e_schur, e_lwx, e_drift))
    # K-LD3 tensor derivation (subprocess)
    t = time.time()
    env = dict(os.environ); env['PYTHONIOENCODING'] = 'utf-8'
    pr = subprocess.run([sys.executable, str(CHECK_SCRIPT)], capture_output=True, text=True, encoding='utf-8',
                        env=env, cwd=str(CHECK_SCRIPT.parent))
    tail = [ln for ln in pr.stdout.splitlines() if ln.startswith('SUMMARY')]
    ctrl('K-LD3', pr.returncode == 0 and bool(tail) and tail[-1].strip() == 'SUMMARY: 33/33 checks PASS',
         '%s (%.0f s)' % (tail[-1] if tail else 'no summary; rc %s' % pr.returncode, time.time() - t))
    # K-LD1 Test M reproduction (ld_mode not installed; Test M's own mp_common.fit)
    t = time.time()
    g0 = M.content_guess('LRT', log=say)
    k1 = M.fit('LRT', {}, 'K-LD1', log=say, guess=g0)
    ok1 = ('error' not in k1 and abs(k1['n'] - 1.55834) < 1e-4 and abs(k1['Mt'] - 173.528) < 0.01)
    ctrl('K-LD1', ok1, 'n* = %s, M_t = %s GeV (%.0f s)' % (k1.get('n'), k1.get('Mt'), time.time() - t))
    REC['records']['K-LD1'] = k1
    # K-LD1b transparency: a fresh solve at K-LD1's n* from the same guess, without and with ld_mode (pass-through)
    if ok1:
        s0 = solve_at('LRT', k1['n'], {}, g0)
        with ld_mode('P', eps=0.0, passthrough=True):
            s1 = solve_at('LRT', k1['n'], {}, g0)
        d1b = abs(s0['point']['Mt'] - s1['point']['Mt'])
        ctrl('K-LD1b', d1b < 1e-8 and restored_ok(), '|dM_t| = %.1e GeV; originals restored %s' % (d1b, restored_ok()))
    else:
        ctrl('K-LD1b', False, 'not run (K-LD1 failed)')
    return g0, k1


def point_controls(label, variant, rec, s):
    """K-LD5 and K-LD6 at a solved central point (called inside ld_mode(variant))."""
    pt = s['point']; d = pt['diag']; tr = pt['tr']
    yR = C.couplings_at_mR(tr)
    mR, gRR = pt['mR'], float(yR[2])
    w = math.sqrt(2.0) * mR / gRR
    sp_ = d['spectrum']
    e_wr = abs(sp_['M_WR'] / mR - 1.0)
    e_mn = abs(d['neutrino']['M_N'] / (float(tr.yps_m[5]) * w) - 1.0)
    info = d.get('ld') or {}
    ok5 = e_wr < 1e-12 and e_mn < 1e-12
    det = 'M_WR/m_R - 1 = %.1e, M_N/(f w) - 1 = %.1e' % (e_wr, e_mn)
    if variant == 'P':
        ok5 = ok5 and E.diagnostics is ld_diag
        tm, tN = info.get('tm_tN', (None, None))
        if tm is not None:
            tt = np.linspace(tm, tN, 2001)
            vals = np.array([K1 * 7.5 * E.ps_state(tr, x)[0][5] ** 2 for x in tt])
            trap = float(np.trapezoid(vals, tt)) if hasattr(np, 'trapezoid') else float(np.trapz(vals, tt))
            e_i = abs(trap / info['I_extra'] - 1.0)
            ok5 = ok5 and info['I_extra'] > 0 and e_i < 1e-6
            det += '; I_extra = %.6e (trapezoid rel. diff %.1e)' % (info['I_extra'], e_i)
        else:
            det += '; M_N <= mu_m: I_extra = 0 (flag: no PS Weinberg segment)'
            REC['records']['K-LD5-flag-' + label] = 'M_N <= mu_m'
    else:
        ok5 = ok5 and E.diagnostics is ORIG['diag'] and 'ld' not in d
        det += '; diagnostics unwrapped (I_extra = 0)'
    ctrl('K-LD5-' + label, ok5, det)
    yk = pt['y_ktr']
    bh = C.box_h(yk[1], yk[2])
    e6 = abs((6 * yk[3] ** 4 + 2 * yk[4] ** 4 - bh) / bh)
    gl_k = abs(yk[1] - yk[2]); gl_m = abs(tr.yps_m[1] - tr.yps_m[2])
    ctrl('K-LD6-' + label, e6 < 1e-8 and gl_k < 1e-12 and gl_m < 1e-12,
         'MPP identity rel. %.1e; |gL-gR| k_tr %.1e, matching %.1e' % (e6, gl_k, gl_m))


# ----------------------------------------------------------------------------------------------------------------
# 4. the central fits, variants and labels
# ----------------------------------------------------------------------------------------------------------------
VARS = [('W1a', 'LD', dict(k_tr=E.MPL_RED / 10), {}), ('W1b', 'LD', dict(k_tr=E.MPL_RED * 10), {}),
        ('W2', 'LD', dict(ps_gl=1), {}), ('W3a', 'LD', dict(match_c=1.0 / 3.0), {}),
        ('W3b', 'LD', dict(match_c=3.0), {}), ('W4', 'LD', dict(v3=True), {}), ('W5', 'LD', dict(sm_loops=3), {}),
        ('W6a', 'LD', dict(alphas=0.1171), {}), ('W6b', 'LD', dict(alphas=0.1189), {}),
        ('W7a', 'LD', dict(dlam=+0.00030, dyt=+0.00050), {}), ('W7b', 'LD', dict(dlam=-0.00030, dyt=-0.00050), {}),
        ('W8', 'LD', dict(mnu_target=C.MNU_TARGET_W8), {}), ('W10', 'LD0', {}, {}), ('W11', 'LD15', {}, {}),
        ('W12', 'LD', {}, dict(w12=True)), ('W13', 'LD', {}, dict(w13=True))]
CAP = 4                    # protocol section 3: at most 4 of the 16 variants inconsistent or without a genuine fit
SCAN_MIN_SOLVED = 38       # protocol section 4: a 'no genuine n*' FAIL needs >= 38 of the 76 scan points solved


TM_POINT = {}


def homotopy_path(variant, content, kw, mode_kw, eps_target=1.0):
    """Run 2 guess path (declared deviation), inside ld_mode(variant, **mode_kw):
    H1 Test M's solved point (LRT content, composite carrier, eps = 0, n = n*_M), re-solved at this kw;
    H2 content homotopy tau = 0 -> 1 in steps of 0.05 (b, bab and the carrier data interpolated linearly from
       LRT/composite to the target content/(10,1,3)), eps = 0, n = n*_M;
    H3 eps = 0 -> 1 in steps of 0.05, halved down to 0.0125 on failure;
    H4 if eps = 1 is not reached, n is lowered in steps of 0.05 (at the last eps reached) and eps is raised again at
       each n, down to n = 0.25;
    H5 the returned guess is the first solved point at eps = 1 (with its n), else the last solved point.
    Returns (guess, n_end, eps_end, log)."""
    log = []
    target = dict(E.CONTENTS['composite'])
    bT, babT = E.ps_gauge_coeffs(E.FERMIONS_PS, M.CONTENTS[content])
    comp = ORIG_COMP
    bL, babL = E.ps_gauge_coeffs(E.FERMIONS_PS, M.SC_LRT)
    keys = ['cW', 'c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR']
    u, Mt, n = np.array(TM_POINT['u'], float), float(TM_POINT['Mt']), float(TM_POINT['n'])
    prev_eps = S['eps']

    def install(tau):
        new = dict(target)
        for k in keys:
            new[k] = (1 - tau) * comp[k] + tau * CARRIER[k]
        new['b'] = (1 - tau) * bL + tau * bT
        new['bab'] = (1 - tau) * babL + tau * babT
        E.CONTENTS['composite'] = new

    def solve(nn, uu, MM):
        c = C.cfg_pl(n_target=float(nn), **kw)
        c['Mt_in'] = MM
        s_ = C.solve_Q(c, uu)
        if not s_['ok']:
            raise RuntimeError(str(s_.get('message'))[:120])
        return np.array(s_['u'], float), float(s_['point']['Mt'])
    try:
        S['eps'] = 0.0
        tau_done, tau, step = None, 0.0, 0.05
        while True:
            install(tau)
            try:
                u, Mt = solve(n, u, Mt)
                tau_done = tau
            except Exception as ex:
                if tau_done is not None and step > 0.0125 + 1e-12:
                    step /= 2.0
                    tau = tau_done + step
                    continue
                log.append(dict(stage='H2', tau=tau, error=str(ex)))
                break
            if tau >= 1.0 - 1e-12:
                break
            tau = min(1.0, tau_done + step)
        log.append(dict(stage='H2', tau_reached=tau_done, n=n, f_Lambda=float(u[5])))
        if tau_done is None or tau_done < 1.0 - 1e-12:
            return (u, Mt), n, None, log
        install(1.0)
        if eps_target == 0.0:
            return (u, Mt), n, 0.0, log

        def raise_eps(e0, uu, MM, nn):
            e, step = e0, 0.05
            while e < 1.0 - 1e-12:
                e1 = min(1.0, e + step)
                S['eps'] = e1
                try:
                    uu, MM = solve(nn, uu, MM)
                    e = e1
                except Exception:
                    if step > 0.0125 + 1e-12:
                        step /= 2.0
                        continue
                    break
            S['eps'] = e
            return e, uu, MM
        eps_reached, u, Mt = raise_eps(0.0, u, Mt, n)
        log.append(dict(stage='H3', n=n, eps_reached=eps_reached, f_Lambda=float(u[5])))
        last = ((u, Mt), n, eps_reached)
        while eps_reached < 1.0 - 1e-12 and n > 0.25 + 1e-9:
            n2 = max(0.25, round(n - 0.05, 4))
            S['eps'] = eps_reached
            try:
                u, Mt = solve(n2, u, Mt)
            except Exception as ex:
                log.append(dict(stage='H4', n=n2, eps=eps_reached, error=str(ex)))
                break
            n = n2
            eps_reached, u, Mt = raise_eps(eps_reached, u, Mt, n)
            last = ((u, Mt), n, eps_reached)
            log.append(dict(stage='H4', n=n, eps_reached=eps_reached, f_Lambda=float(u[5])))
        return last[0], last[1], last[2], log
    finally:
        E.CONTENTS['composite'] = target
        S['eps'] = prev_eps


def run_fit(variant, content, kw, label, guess, mode_kw=None, central=False):
    """Central fits start from the eps path (protocol 1.6). Variants start from the central solution; if that fails,
    the eps path from it supplies a second guess. Never raises: an exception is recorded as an error."""
    mode_kw = mode_kw or {}
    t = time.time()
    say('  [%s] %s start (%.0f s into the run)' % (time.strftime('%H:%M:%S'), label, time.time() - T0))
    rec, s, epsinfo, path_guess = None, None, None, None
    with ld_mode(variant, **mode_kw):
        try:
            if central:
                path_guess, n_end, eps_end, hlog = homotopy_path(variant, content, kw, mode_kw)
                epsinfo = dict(path='homotopy', n_end=n_end, eps_end=eps_end, log=hlog)
                say('  %s: homotopy path ended at n = %s, eps = %s; log %s' % (label, n_end, eps_end, hlog))
                rec, s = fit(content, kw, label, path_guess, n0=n_end)
            else:
                rec, s = fit(content, kw, label, guess[:2], n0=guess[2])
                if 'error' in rec:
                    path_guess, n_end, eps_end, hlog = homotopy_path(variant, content, kw, mode_kw)
                    epsinfo = dict(path='homotopy', n_end=n_end, eps_end=eps_end, log=hlog)
                    say('  %s: retry from the homotopy path (n = %s, eps = %s)' % (label, n_end, eps_end))
                    rec2, s2 = fit(content, kw, label, path_guess, n0=n_end)
                    rec2['first_attempt'] = dict(error=rec.get('error'), scan=rec.get('scan'))
                    rec, s = rec2, s2
        except Exception as ex:
            rec, s = dict(label=label, kw=kw, error='exception: %s' % str(ex)[:200]), None
        if s is None:
            try:
                rec['pole'] = pole_diagnosis(content, kw, path_guess if path_guess is not None else guess[:2])
            except Exception as ex:
                rec['pole'] = dict(error='pole diagnosis failed: %s' % str(ex)[:160])
            say('  %s: pole diagnosis %s' % (label, rec['pole']))
        rec['eps_path'] = epsinfo
        rec['seconds'] = round(time.time() - t, 1)
    return rec, s


def classify_central(rec):
    """Protocol section 4 for the central fit: FAIL, INCONCLUSIVE, or None (consistent; go on to the variants)."""
    if 'error' in rec:
        p = rec.get('pole') or {}
        nsolved = (rec.get('scan') or {}).get('n_solved', 0)
        if p.get('f_exceeds_rt4pi_at_GeV') is not None:
            return 'FAIL', 'no genuine n*; f pole below k_tr (f > sqrt(4pi) at %.3e GeV on the last iterate)' \
                   % p['f_exceeds_rt4pi_at_GeV']
        if nsolved >= SCAN_MIN_SOLVED:
            return 'FAIL', 'no genuine n* in [0.25, 4.0] (scan solved %d of 76 points, no genuine bracket)' % nsolved
        return 'INCONCLUSIVE', 'no fit, but only %d of 76 scan points solved and no pole found (solver failure)' \
               % nsolved
    cons = rec['consistency']
    if cons['f_ktr'] >= RT4PI:
        return 'FAIL', 'f pole below k_tr (f(k_tr) = %.3f)' % cons['f_ktr']
    if not (cons['a'] and cons['b']):
        return 'FAIL', 'central fit non-perturbative (a %s, b %s)' % (cons['a'], cons['b'])
    if not (cons['c'] and cons['d']):
        return 'INCONCLUSIVE', 'central fit violates (c) or (d) only (c %s, d %s)' % (cons['c'], cons['d'])
    return None, 'consistent'


def w13_classes_at_mR(tr, variant):
    yR = C.couplings_at_mR(tr)
    cl = {'nn': float(yR[5])}
    for i, (a, b) in enumerate(RCLS):
        cl[a + b] = float(yR[9 + i])
    if variant == 'P':
        for i, (a, b) in enumerate(LCLS):
            cl[a + b] = float(yR[18 + i])
    vals = list(cl.values())
    return dict(classes=cl, max=max(vals), min=min(vals), spread=max(vals) / min(vals) - 1.0)


def main():
    startup()
    g0, k1 = controls()
    s_tm = solve_at('LRT', k1['n'], {}, g0)
    TM_POINT.update(u=[float(v) for v in s_tm['u']], Mt=float(s_tm['point']['Mt']), n=float(k1['n']))
    save()
    base = M.sibling_guess()               # the composite n = 1.5 point of results/pl_Q_run.json
    u = np.array(base[0], float); u[5] *= math.sqrt(2.0)
    with ld_mode('R', eps=0.0):
        x, _ = E.gauge_fit(1.5, E.default_cfg())
    u[:3] = x
    base_guess = (u, base[1])
    say('\nguess: gauge part from E.gauge_fit(1.5, E.default_cfg()) inside ld_mode (m_R = %.4e, Lambda = %.4e); '
        'f(Lambda) x sqrt2 = %.4f' % (math.exp(x[0]), math.exp(x[0] + x[1]), u[5]))
    labels = {}
    only = os.environ.get('LD_ONLY')
    for variant in (('R', 'P') if not only else (only,)):
        say('\n================ central, variant %s ================' % variant)
        rec, s = run_fit(variant, 'LD', {}, 'central-' + variant, base_guess, central=True)
        lab, why = classify_central(rec)
        say('central-%s: %s' % (variant, why if lab is None else '%s (%s)' % (lab, why)))
        REC['central'][variant] = rec
        if s is not None:
            with ld_mode(variant):
                point_controls('central-' + variant, variant, rec, s)
        save()
        if lab is not None:
            labels[variant] = dict(label=lab, reason=why)
            continue
        cg = (rec['u'], rec['Mt'], rec['n'])
        var = {}
        for (name, content, kw, mkw) in VARS:
            say('\n---- %s-%s ----' % (name, variant))
            r, sv = run_fit(variant, content, kw, '%s-%s' % (name, variant), cg, mkw)
            if sv is None:
                var[name] = dict(error=r['error'], pole=r.get('pole'), scan_n_solved=(r.get('scan') or {}).get(
                    'n_solved'))
                say('%s-%s: no fit (%s)' % (name, variant, r['error']))
            else:
                var[name] = dict(n=r['n'], Mt=r['Mt'], Mh=r['Mh'], consistent=r['consistency']['consistent'],
                                 consistency=r['consistency'], f_D_ktr=r['f_D_ktr'], ld_diag=r.get('ld_diag'),
                                 y_ktr=r['y_ktr'], fit_method=r.get('fit_method'), spectrum=r.get('spectrum'))
                trv = sv['point']['tr']
                if name == 'W12' and variant == 'R':
                    var[name]['gL_minus_gR_matching'] = float(trv.yps_m[1] - trv.yps_m[2])
                if name == 'W13':
                    var[name]['classes_at_mR'] = w13_classes_at_mR(trv, variant)
                say('%s-%s: M_t = %.4f GeV at n* = %.5f, consistent %s' % (name, variant, r['Mt'], r['n'],
                                                                          r['consistency']['consistent']))
            REC['variants'][variant] = var
            save()
        good = [v for v in var.values() if 'error' not in v and v['consistent']]
        nbad = len(var) - len(good)
        dth = max((abs(v['Mt'] - rec['Mt']) for v in good), default=float('nan'))
        dev = abs(rec['Mt'] - MT_EXP)
        if nbad > CAP:
            lab, why = 'INCONCLUSIVE', 'robustness cap exceeded (%d of 16 inconsistent or without fit)' % nbad
        elif not np.isfinite(dth) or dth > 5.0:
            lab, why = 'INCONCLUSIVE', 'Delta_th = %.3f GeV > 5 GeV' % dth
        elif dev > 0.58 + dth:
            lab, why = 'FAIL', 'M_t = %.3f GeV, dev %.3f > 0.58 + Delta_th = %.3f GeV' % (rec['Mt'], dev, 0.58 + dth)
        elif dth <= 1.0:
            lab, why = 'PASS', 'M_t = %.3f GeV, dev %.3f <= 0.58 + Delta_th = %.3f GeV, Delta_th <= 1' \
                       % (rec['Mt'], dev, 0.58 + dth)
        else:
            lab, why = 'INCONCLUSIVE', 'inside the band but Delta_th = %.3f GeV > 1 GeV' % dth
        labels[variant] = dict(label=lab, reason=why, Delta_th=dth, n_bad=nbad, dev=dev)
        say('variant %s: %s (%s)' % (variant, lab, why))
        win = {}
        for lk in (16.12, 16.5, 17.0, 17.5, 17.77):
            r, sw = run_fit(variant, 'LD', dict(k_tr=10.0 ** lk), 'S4-%s-%.2f' % (variant, lk), cg)
            win[lk] = (dict(n=r['n'], Mt=r['Mt'], consistent=r['consistency']['consistent'])
                       if sw is not None else dict(error=r['error']))
        REC['records']['S4-' + variant] = win
        save()
    if only:
        REC['labels'] = labels
        REC['verdict_partial'] = 'run restricted to variant %s (LD_ONLY); see the protocol results' % only
        say('\nSUMMARY LD (variant %s only): controls all pass = %s; %s: %s; time %.0f s'
            % (only, all(v['ok'] for v in REC['controls'].values()), only, labels.get(only), time.time() - T0))
        save()
        return
    # S1: the content shift alone -- LD content, variant R's ps_rhs with eps = 0 fixed, n* refitted
    say('\n================ S1: LD content with the legs off (variant R wrapper, eps = 0 fixed; refit) ================')
    t = time.time()
    with ld_mode('R', eps=0.0):
        try:
            S['eps'] = 0.0
            g1, n1, e1, h1 = homotopy_path('R', 'LD', {}, {}, eps_target=0.0)
            S['eps'] = 0.0
            r0, _ = fit('LD', {}, 'S1-legs-off', g1, n0=n1)
        except Exception as ex:
            r0 = dict(error='exception: %s' % str(ex)[:200])
    REC['records']['S1-legs-off'] = r0
    say('S1 legs off: %s (%.0f s)' % ('M_t = %.4f GeV at n* = %.5f' % (r0['Mt'], r0['n']) if 'error' not in r0
                                      else r0['error'], time.time() - t))
    ctrl_ok = all(v['ok'] for k, v in REC['controls'].items())
    REC['labels'] = labels
    if not ctrl_ok:
        verdict = 'INCONCLUSIVE (a control failed)'
    elif any(v['label'] == 'PASS' for v in labels.values()):
        verdict = 'SURVIVES'
    elif all(v['label'] == 'FAIL' for v in labels.values()):
        verdict = 'BROKEN'
    else:
        verdict = 'INCONCLUSIVE'
    REC['verdict'] = verdict
    say('\nSUMMARY LD: controls all pass = %s; R: %s; P: %s; verdict %s; time %.0f s'
        % (ctrl_ok, labels.get('R'), labels.get('P'), verdict, time.time() - T0))
    save()


if __name__ == '__main__':
    main()
