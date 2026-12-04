"""srb_lib.py -- shared helpers for Test SRB (breaking the spectral sum rule with states already in the record).

Protocol: ../PROTOCOL_SRB.txt (not edited).  Everything this test writes lives in this working folder.

IMPORTED CODE (read-only, unchanged)
- spectral_route_2026-09/scripts/pt_engine.py (expected sha256 726a5fa3...7777), imported by path.  Its startup() is
  called by the drivers for provenance only (it reads the frozen prefix of RESULTS_2026-09-24_predictive_tests.md and
  prints hashes; it writes nothing).  pt_engine.save_json is NEVER called (it writes to results/).
- numpy/scipy are imported from the python 3.11 installation BEFORE pt_engine, so that the engine's
  sys.path.insert(scripts/_deps) cannot load the cp312 wheels kept there; the _deps entry is removed from sys.path
  right after the import (checked: E.np is the system numpy).

WHAT THIS MODULE ADDS (nothing in the engine is modified)
- swap(name, scalars): run-time replacement of E.CONTENTS[name]['scalars'] (and b, b_ab recomputed with the engine's
  own ps_gauge_coeffs), restored afterwards; the jl_common.swap_content technique, for either carrier name, so that the
  engine's name-based branches (heavy_spectrum, v7_shifts, cW) stay those of the carrier.
- evaluate_sc / fit_n_sc: the engine's evaluate/fit_n with the pole relation read at mu = M_t (30 Oct audit, P-1),
  with a wider self-consistency bracket [100, 320] GeV (the engine uses [150, 200]).
- neutrino(tr, cfg, MN): the engine's m_nu3^min formula for a given M_N (used for the Ua-1 normalisation
  M_N = sqrt8 M_WR of the composite carrier; the engine's own output uses M_N = f w = 4 M_WR there).
- variants(): Test A's V1-V6 (and V7 where the engine implements it) around a fitted n*.
"""
import sys, pathlib, json, math, time, hashlib, contextlib
import numpy as np
import scipy, scipy.integrate, scipy.optimize, scipy.linalg
from scipy.optimize import brentq
from scipy.integrate import quad

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
SCRIPTS = SR / 'scripts'
ENGINE_SHA = '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'
sys.path.insert(0, str(SCRIPTS))
import pt_engine as E                                     # noqa: E402
sys.path[:] = [p for p in sys.path if ('_deps' not in p) and (p != str(SCRIPTS))]
assert E.np is np and E.np.__version__ == np.__version__
PI = math.pi
I = E.INPUTS
MH_T = I['Mh']
MT_EXP = I['Mt']


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def provenance(script_file, call_engine_startup=True):
    print('script', pathlib.Path(script_file).name, 'sha256', sha(script_file), flush=True)
    print('srb_lib.py sha256', sha(__file__), flush=True)
    s = sha(E.__file__)
    print('pt_engine.py sha256', s, '->', 'PASS' if s == ENGINE_SHA else 'FAIL', flush=True)
    if s != ENGINE_SHA:
        sys.exit(3)
    print('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__, flush=True)
    if call_engine_startup:
        E.startup(script_file)               # frozen-prefix check of the Test A protocol (read-only)
    print('run_started', time.strftime('%Y-%m-%d %H:%M:%S'), flush=True)


def save(name, obj):
    (HERE / name).write_text(json.dumps(obj, indent=1, default=E.json_default), encoding='utf-8')


def say(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------------------------------------------
# content swap (either carrier)
# ----------------------------------------------------------------------------------------------------------------
@contextlib.contextmanager
def swap(name, scalars):
    orig = E.CONTENTS[name]
    new = dict(orig)
    new['scalars'] = list(scalars)
    new['b'], new['bab'] = E.ps_gauge_coeffs(E.FERMIONS_PS, new['scalars'])
    E.CONTENTS[name] = new
    try:
        yield new
    finally:
        E.CONTENTS[name] = orig


# ----------------------------------------------------------------------------------------------------------------
# evaluation with the pole relation read at mu = M_t
# ----------------------------------------------------------------------------------------------------------------
def selfconsistent(tr, cfg, lo=100.0, hi=320.0):
    def sc(M):
        yy = tr.sm.sol(math.log(M))
        return E.invert_pole(yy[4], yy[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])[1] - M
    Msc = brentq(sc, lo, hi, xtol=1e-11)
    yy = tr.sm.sol(math.log(Msc))
    Mh, Mt = E.invert_pole(yy[4], yy[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])
    return Mh, Mt, yy


def evaluate_sc(n, cfg, guess=None, full=False):
    x, gres = E.gauge_fit(n, cfg, guess)
    out = dict(n=n, x=x, gauge_residual=gres, mR=math.exp(x[0]), Lambda=math.exp(x[0] + x[1]),
               g=math.sqrt(4 * PI / x[2]))
    tr = E.down_run(x, n, cfg, t_end=math.log(I['MZ']), dense=True)
    yf = tr.sm.sol(math.log(cfg['Mt_in']))
    out['Mh_fixed'], out['Mt_fixed'] = E.invert_pole(yf[4], yf[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])
    out['Mh'], out['Mt'], yy = selfconsistent(tr, cfg)
    out['yt_atMt'], out['lam_atMt'] = float(yy[3]), float(yy[4])
    out['lam_match'] = tr.lam_match
    out['yps_m'] = [float(v) for v in tr.yps_m]
    if full:
        out.update(E.diagnostics(tr, cfg))
        out['traj'] = tr
    return out


def fit_n_sc(cfg, ngrid=None, bracket=None, target=MH_T, log=say, nlo=0.0, nhi=3.0):
    """All n in [nlo, nhi] with M_h(n) = target (pole relation at mu = M_t)."""
    rows = []
    if bracket is None:
        if ngrid is None:
            ngrid = np.linspace(nlo, nhi, 31)
        guess = None
        for n in ngrid:
            try:
                r = evaluate_sc(float(n), cfg, guess)
            except Exception as ex:              # record and continue
                log('  scan n=%.4f FAILED: %s' % (n, ex))
                continue
            guess = r['x']
            rows.append(r)
            log('  scan n=%.4f  m_R=%.4e  Lambda=%.4e  g=%.5f  lam(m_R)=%+.5f  M_h=%.3f  M_t=%.3f (fixed-mu %.3f)'
                % (n, r['mR'], r['Lambda'], r['g'], r['lam_match'], r['Mh'], r['Mt'], r['Mt_fixed']))
        brs = []
        for i in range(len(rows) - 1):
            a, b = rows[i]['Mh'] - target, rows[i + 1]['Mh'] - target
            if np.isfinite(a) and np.isfinite(b) and a * b < 0:
                brs.append((rows[i]['n'], rows[i + 1]['n'], rows[i]['x']))
    else:
        brs = [bracket]
    roots = []
    for (a, b, gx) in brs:
        cache = {'x': gx}

        def fun(n):
            r = evaluate_sc(n, cfg, cache['x'])
            cache['x'] = r['x']
            return r['Mh'] - target
        nstar = brentq(fun, a, b, xtol=1e-9)
        roots.append(evaluate_sc(nstar, cfg, cache['x'], full=True))
    return roots, rows


# ----------------------------------------------------------------------------------------------------------------
# neutrino mass for a given M_N (engine formula; used for the sqrt8 normalisation of the composite carrier)
# ----------------------------------------------------------------------------------------------------------------
def neutrino(tr, cfg, MN):
    tZ = math.log(I['MZ'])
    tm = tr.tm
    g_sm = lambda t: E.sm_weinberg_gamma(tr.sm.sol(t)[1], tr.sm.sol(t)[3], tr.sm.sol(t)[4])

    def g_ps(t):
        s, hs, hn = E.ps_state(tr, t)
        return E.ps_weinberg_gamma(s[1], s[3], s[6])
    I_sm = quad(g_sm, tZ, tm, limit=200, epsabs=1e-13, epsrel=1e-11)[0]
    tN = math.log(MN)
    if tN >= tm:
        ynuN = float(E.ps_state(tr, tN)[0][4])
        I_ps = quad(g_ps, tm, tN, limit=200, epsabs=1e-13, epsrel=1e-11)[0]
    else:
        ynuN = float(tr.yps_m[4])
        I_ps = 0.0
    eta = math.exp(-(I_sm + I_ps))
    return dict(M_N=MN, y_nu_MN=ynuN, eta_W=eta, m_nu3_min_eV=ynuN ** 2 * E.V_EW ** 2 / (2.0 * MN) * eta * 1e9)


def mnu_both(r, cfg):
    """Engine value (M_N = f w) and the Ua-1 value (composite carrier: M_N = sqrt8 M_WR x f/(2g), i.e. f w/sqrt2)."""
    eng = r['neutrino']
    if cfg['content'] == 'composite':
        corr = neutrino(r['traj'], cfg, eng['M_N'] / math.sqrt(2.0))
    else:
        corr = dict(eng)                      # (10,1,3) carrier: the engine already gives M_N = sqrt8 M_WR
    return eng, corr


# ----------------------------------------------------------------------------------------------------------------
# Test A's variation set around a fitted n*
# ----------------------------------------------------------------------------------------------------------------
VARS = [('V1', dict(ps_gl=1)), ('V2a', dict(match_c=1.0 / 3.0)), ('V2b', dict(match_c=3.0)), ('V3', dict(v3=True)),
        ('V4', dict(sm_loops=3)), ('V5a', dict(alphas=0.1171)), ('V5b', dict(alphas=0.1189)),
        ('V6a', dict(dlam=+0.00030, dyt=+0.00050)), ('V6b', dict(dlam=-0.00030, dyt=-0.00050))]


def variants(base_kw, n0, Mt0, log=say, width=0.35, extra=()):
    out = {}
    for (lab, kw) in list(VARS) + list(extra):
        kk = dict(base_kw); kk.update(kw)
        cfg = E.default_cfg(**kk)
        a, b = max(0.0, n0 - width), min(3.0, n0 + width)
        try:
            ra = evaluate_sc(a, cfg); rb = evaluate_sc(b, cfg, ra['x'])
            if (ra['Mh'] - MH_T) * (rb['Mh'] - MH_T) < 0:
                rts, _ = fit_n_sc(cfg, bracket=(a, b, ra['x']))
            else:
                rts, _ = fit_n_sc(cfg, ngrid=np.linspace(0.0, 3.0, 31), log=lambda *z: None)
        except Exception as ex:
            log('  %-4s FAILED: %s' % (lab, ex)); out[lab] = dict(error=str(ex)); continue
        if not rts:
            log('  %-4s no root' % lab); out[lab] = dict(root=None); continue
        r = rts[0]
        out[lab] = dict(n=r['n'], Mt=r['Mt'], dMt=r['Mt'] - Mt0, mR=r['mR'], Lambda=r['Lambda'],
                        mnu=r['neutrino']['m_nu3_min_eV'])
        log('  %-4s n* = %.5f  M_t = %.3f  dM_t = %+.3f  m_R = %.3e  Lambda = %.3e' %
            (lab, r['n'], r['Mt'], r['Mt'] - Mt0, r['mR'], r['Lambda']))
    dts = [abs(v['dMt']) for v in out.values() if 'dMt' in v]
    return out, (max(dts) if dts else float('nan'))
