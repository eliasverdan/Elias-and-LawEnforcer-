"""Referee PIX, check 6 (clean version): k = 0 light-Higgs mode after a plateau inflation, h'' + 3H h' + xi R h = 0 in cosmic
time, with (a) the exact R = 4V - phidot^2 and (b) R = 3H^2 (PIX's averaged reading), on the same exact background.
Prints ln|h| sampled at turning-point-free times (every 0.1 e-fold) and the local decay rate d ln|h|/dN; also the
Floquet-type comparison: ratio of the envelopes and the fraction of time with xi R < 0."""
import math, pathlib, json
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
OUT = []
def log(m):
    print(m, flush=True); OUT.append(m)
def model(kind, alpha):
    if kind == 'E':
        c = math.sqrt(2 / (3 * alpha)); V = lambda p: (1 - math.exp(-c * p)) ** 2; dV = lambda p: 2 * c * math.exp(-c * p) * (1 - math.exp(-c * p)); m2 = 4 / (3 * alpha)
    else:
        b = 1 / math.sqrt(6 * alpha); V = lambda p: math.tanh(b * p) ** 2; dV = lambda p: 2 * b * math.tanh(b * p) / math.cosh(b * p) ** 2; m2 = 1 / (3 * alpha)
    return V, dV, math.sqrt(m2)
def run(kind, alpha, xi, Nmax=5.0):
    V, dV, mphi = model(kind, alpha)
    p0 = 3.0 * math.sqrt(alpha) + 6.0
    def rhs0(t, y):
        p, pd, lna = y; H = math.sqrt((0.5 * pd * pd + V(p)) / 3); return [pd, -3 * H * pd - dV(p), H]
    H0 = math.sqrt(V(p0) / 3)
    def ev(t, y):
        p, pd, _ = y; return 0.5 * pd * pd / ((0.5 * pd * pd + V(p)) / 3) - 1.0
    ev.terminal = True; ev.direction = 1
    s1 = solve_ivp(rhs0, (0, 1e6), [p0, -dV(p0) / (3 * H0), 0.0], method='DOP853', rtol=1e-11, atol=1e-13, events=ev)
    ye = s1.y_events[0][0].copy(); ye[2] = 0.0; te = s1.t_events[0][0]
    He = math.sqrt((0.5 * ye[1] ** 2 + V(ye[0])) / 3)
    res = {}
    for mode in ('exact', 'mat'):
        def f(t, y):
            p, pd, lna, h, hd = y; H = math.sqrt((0.5 * pd * pd + V(p)) / 3)
            R = 4 * V(p) - pd * pd if mode == 'exact' else 3 * H * H
            return [pd, -3 * H * pd - dV(p), H, hd, -3 * H * hd - xi * R * h]
        def evN(t, y): return y[2] - Nmax
        evN.terminal = True
        s = solve_ivp(f, (te, te + 1e7), list(ye) + [1.0, -He], method='DOP853', rtol=1e-11, atol=1e-16, events=evN, max_step=0.1 / mphi)
        N = s.y[2]; h = s.y[3]
        Ng = np.arange(0.5, Nmax + 1e-9, 0.5)
        lh = np.interp(Ng, N, np.log(np.abs(h)))
        pd = s.y[1]; p = s.y[0]
        Rr = np.array([4 * V(pp) - q * q for pp, q in zip(p, pd)])
        Hh = np.sqrt((0.5 * pd ** 2 + np.array([V(pp) for pp in p])) / 3)
        negfrac = float(np.mean((Rr < 0)[N > 1]))
        res[mode] = dict(Ng=Ng.tolist(), lnh=lh.tolist(), sign_changes=int(np.sum(np.diff(np.sign(h)) != 0)), negfrac=negfrac,
                         Rmin=float(np.min(Rr / Hh ** 2)), Rmax=float(np.max(Rr / Hh ** 2)))
    rate = lambda r: np.diff(r['lnh']) / 0.5
    log(f'{kind} alpha {alpha} xi {xi}: m_phi/H_end {mphi / He:.3f}; R/H^2 in [{res["exact"]["Rmin"]:+.2f}, {res["exact"]["Rmax"]:+.2f}], '
        f'fraction of time R < 0 (N > 1) {res["exact"]["negfrac"]:.3f}; sign changes of h: exact {res["exact"]["sign_changes"]}, R=3H^2 {res["mat"]["sign_changes"]}')
    log('   ln|h| exact  ' + ' '.join(f'{v:+.3f}' for v in res['exact']['lnh']))
    log('   ln|h| 3H^2   ' + ' '.join(f'{v:+.3f}' for v in res['mat']['lnh']))
    log('   rate exact ' + ' '.join(f'{v:+.3f}' for v in rate(res['exact'])) + ' | rate 3H^2 ' + ' '.join(f'{v:+.3f}' for v in rate(res['mat'])))
    return res
import sys
kind, al, xi = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
run(kind, al, xi)
# PIX's averaged model: H = H_end e^{-1.5N}, eps = 1.5, R = 3H^2 -> h'' + 1.5 h' + 3 xi h = 0, h(0) = 1, h'(0) = -1
r1 = (-1.5 + math.sqrt(2.25 - 12 * xi)) / 2; r2 = (-1.5 - math.sqrt(2.25 - 12 * xi)) / 2
c1 = (-1 - r2) / (r1 - r2); c2 = 1 - c1
Ng = np.arange(0.5, 5.0 + 1e-9, 0.5)
log('   ln|h| PIX avg ' + ' '.join(f'{math.log(abs(c1 * math.exp(r1 * n) + c2 * math.exp(r2 * n))):+.3f}' for n in Ng))
(HERE / f'ref_osc2_{kind}_{al}_{xi}_output.txt').write_text(chr(10).join(OUT) + chr(10), encoding='utf-8')
