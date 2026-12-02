"""Scoping FUB, case A, POST HOC sensitivity run (written after the first points of fub_mp.py were seen):
the added families' threshold at MU_TH instead of M_Z (Scoping FNS's referee found that this convention moves the
N != 3 numbers by about a third of the family effect; REPORT s.5 M1, S5).

Usage: py -3.11 fub_mp_thr.py N MU_TH > out/fub_mp_thr_N<N>_run1_output.txt   (appends to out/fub_mp_thr_N<N>.jsonl)

Below MU_TH the Standard Model runs with three families; above it with N. Everything else is fub_mp.py, whose source
is executed here with fns_sm.point replaced, one case (0.5681, D) and one fit (F:0.7), both starts.
EXPECTATION (19 Nov 2026, before the first run of this script, after seeing fub_mp's N = 2..5 first points:
k = 0.50, 0.71-0.75, 1.27-1.37, 2.6-2.8): with MU_TH = 1 TeV the N = 4 value falls to about 1.15-1.25 (IN) and the
N = 5 value to about 1.8-2.2 (still OUT, but within 30 % of the edge 1.7).
"""
import sys, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'family_number_scan_2026-11-11' / 'working'))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import fns_sm as FS

N_ARG = int(sys.argv[1]); MU_TH = float(sys.argv[2])
k1 = FS.k1


def matching_thr(N, mu_th):
    y0 = np.array(FS.sm_init_N(0.126, 3)[:4])
    a = solve_ivp(lambda t, y: FS.rhs_p04(t, y, 3, 2), (math.log(FS.MT), math.log(mu_th)), y0, method='DOP853',
                  rtol=1e-12, atol=1e-14)
    sol = solve_ivp(lambda t, y: FS.rhs_p04(t, y, N, 2), (math.log(mu_th), math.log(1e19)), a.y[:, -1],
                    method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True, events=FS.blow)

    def fn(t):
        g = sol.sol(t)[:3]
        return 1 / g[0] ** 2 - (0.6 / g[1] ** 2 + 0.4 / g[2] ** 2)
    ts = np.linspace(math.log(1e9), min(sol.t[-1], math.log(1e18)), 400)
    fv = [fn(t) for t in ts]
    for x, y, fa, fb in zip(ts[:-1], ts[1:], fv[:-1], fv[1:]):
        if fa * fb < 0:
            tR = brentq(fn, x, y, xtol=1e-13)
            g = sol.sol(tR)
            return dict(mR=math.exp(tR), g0={'4': float(g[2]), 'L': float(g[1]), 'R': float(g[1])})
    raise ValueError('no matching scale')


def yuk_thr(N, mu, mu_th):
    y0 = FS.sm_init_N(0.12604 - 0.00004 * (FS.MT - 173.34), 3) + [0.0, 0.0]

    def rhs(n):
        def f(t, y):
            d = FS.beta_sm_N(t, y[:5], n)
            g1, g2, g3, yt = y[0], y[1], y[2], y[3]
            return d + [k1 * (1.5 * yt * yt - 8 * g3 * g3 - 2.25 * g2 * g2 - 0.25 * g1 * g1),
                        k1 * (3 * yt * yt - 2.25 * g2 * g2 - 2.25 * g1 * g1)]
        return f
    a = solve_ivp(rhs(3), (math.log(FS.MT), math.log(mu_th)), y0, method='DOP853', rtol=1e-11, atol=1e-14)
    s = solve_ivp(rhs(N), (math.log(mu_th), math.log(mu)), a.y[:, -1], method='DOP853', rtol=1e-11, atol=1e-14)
    return dict(yt=float(s.y[3, -1]), ln_yb=float(s.y[5, -1]), ln_ytau=float(s.y[6, -1]))


def point_thr(N):
    m3 = FS.matching(3); y3 = FS.yukawas_at(3, m3['mR'])
    m = matching_thr(N, MU_TH); yk = yuk_thr(N, m['mR'], MU_TH)
    return dict(ok=True, N=N, mR=FS.MR3 * m['mR'] / m3['mR'], g0={k: FS.G0_3[k] * m['g0'][k] / m3['g0'][k]
                                                                 for k in FS.G0_3},
                yt=FS.YT3 * yk['yt'] / y3['yt'], yb=FS.YB3 * math.exp(yk['ln_yb'] - y3['ln_yb']),
                ytau=FS.YTAU3 * math.exp(yk['ln_ytau'] - y3['ln_ytau']))


# control of the piecewise routine: at N = 3 it must return the record's numbers
c = point_thr(3)
print('control point_thr(3): m_R %.6e (4.518000e13), g4 %.6f (0.568090), y_t %.6f (0.458480)'
      % (c['mR'], c['g0']['4'], c['yt']), flush=True)
assert abs(c['mR'] / 4.518e13 - 1) < 1e-6 and abs(c['yt'] - 0.45848) < 1e-6
FS.point = lambda N, mend='own': point_thr(N)
print('threshold of the added families: %.1f GeV' % MU_TH, flush=True)
src = (HERE / 'fub_mp.py').read_text(encoding='utf-8')
src = src.replace("CASES = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]", "CASES = [(0.5681, 'D')]")
src = src.replace("FITS = ['F:0.7', \"F':0.5\"]", "FITS = ['F:0.7']")
src = src.replace("('fub_mp_N%d.jsonl' % N)", "('fub_mp_thr_N%d.jsonl' % N)")
assert "CASES = [(0.5681, 'D')]" in src and "FITS = ['F:0.7']" in src and 'fub_mp_thr_N%d' in src
sys.argv = [str(HERE / 'fub_mp.py'), str(N_ARG)]
exec(compile(src, str(HERE / 'fub_mp.py'), 'exec'), {'__name__': '__main__', '__file__': str(HERE / 'fub_mp.py')})
