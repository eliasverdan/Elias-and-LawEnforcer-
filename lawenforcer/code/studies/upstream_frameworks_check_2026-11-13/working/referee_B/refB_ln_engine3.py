"""Referee B, engine check 3: the ACTUAL time spent above lam1 in the slowed runs of refB_ln_engine2.py (nominal E is
T1 (1/s - 1) with the pure-norm T1), at the solutions found there. Run: python -E refB_ln_engine3.py"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
GLW = HERE.parent.parent.parent / 'gl_mechanisms_2026-11-06' / 'glw'
sys.path.append(str(GLW))
import glw_lib as L
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
K16 = 16 * math.pi ** 2; B1 = 2 * 256 / K16
W = L.GLW('sigma'); cN = np.asarray(W.S.cN, float); nn = float(cN @ cN)
lamP = lambda c: float(c @ cN) / nn
d = json.load(open(GLW / 'glw_windows.json'))
st = {(tuple(r['case']), r['fit']): r['window'] for r in d['rows']}
case, fit, key = (1e-5, 'H'), 'F:0.5', 'pt_Lc'
Lb0 = st[(case, fit)][key]['Lb']
su, info = W.up(case[0], case[1], L.fit_by_label(fit), 3e16)
for lam1, dL, E in ((1.0, 0.0, 0.0), (1.0, 1.0, 1.560), (1.0, 2.478, 2.914), (8.8887, 1.0, 1.167), (8.8887, 2.478, 2.408)):
    Lb = Lb0 * math.exp(dL); T1 = 1 / (B1 * lam1); s = T1 / (T1 + E)
    def rhs(t, c):
        b = W.FB.beta(c, su.sol(t)); x = lamP(c)
        if x > lam1: b = b + (s - 1.0) * B1 * x * x * cN
        return b
    t0, t1 = math.log(Lb), math.log(L.MR)
    sd = solve_ivp(rhs, (t0, t1), 1e4 * cN, method='RK45', rtol=1e-8, atol=1e-12, dense_output=True)
    r = W.method1(sd, su)
    f = lambda t: lamP(sd.sol(t)) - lam1
    ts = np.linspace(t0, t1, 20001); tc = None
    for a, b in zip(ts[:-1], ts[1:]):
        if f(a) > 0 and f(b) <= 0: tc = brentq(f, b, a); break
    g = su.sol(math.log(Lb))[:3]
    print(f'lam1 {lam1}, Lambda_b x e^{dL}: nominal E {E:.3f}; actual time above lam1 {t0 - tc:.4f} (pure one-loop {T1:.4f}; actual extra {t0 - tc - T1:.3f}); '
          f'Lambda_b/M_WR {Lb / r["MWR"]:.2f}; ln(Lambda_b/mu*) {math.log(Lb / r["mustar"]):.3f}; g4,gL,gR at Lambda_b {g[0]:.3f},{g[1]:.3f},{g[2]:.3f}')
