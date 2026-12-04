"""Referee B, Check LN, engine check 2: how many extra e-folds at strong coupling does the ENGINE need to hold M_WR
fixed while Lambda_b is raised by a factor exp(dL)?  (refB_ln_engine.py showed that at fixed Lambda_b a gain pushes the
D5 zero below m_R, where the record's convention has no point; the readmission question is at fixed M_WR anyway.)
Norm rate multiplied by s < 1 while lam_eff(P) > lam1; E = (1/(b1 lam1)) (1/s - 1). Bisection on E.
Run: python -E refB_ln_engine2.py > refB_ln_engine2_output.txt
"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
GLW = HERE.parent.parent.parent / 'gl_mechanisms_2026-11-06' / 'glw'
sys.path.append(str(GLW))
import glw_lib as L
from scipy.integrate import solve_ivp

K16 = 16 * math.pi ** 2
B1 = 2 * 256 / K16
W = L.GLW('sigma')
cN = np.asarray(W.S.cN, float); nn = float(cN @ cN)
lamP = lambda c: float(c @ cN) / nn
d = json.load(open(GLW / 'glw_windows.json'))
st = {(tuple(r['case']), r['fit']): r['window'] for r in d['rows']}


def mwr(su, Lb, E, lam1):
    T1 = 1 / (B1 * lam1); s = T1 / (T1 + E)

    def rhs(t, c):
        b = W.FB.beta(c, su.sol(t)); x = lamP(c)
        if x > lam1:
            b = b + (s - 1.0) * B1 * x * x * cN
        return b
    t0, t1 = math.log(Lb), math.log(L.MR)
    sd = solve_ivp(rhs, (t0, t1), 1e4 * cN, method='RK45', rtol=1e-8, atol=1e-12, t_eval=np.linspace(t0, t1, 400), dense_output=True)
    r = W.method1(sd, su)
    if r is None or not (r['B'] > 0) or 'MWR' not in r:
        return None
    return r['MWR']


case, fit, key = (1e-5, 'H'), 'F:0.5', 'pt_Lc'
Lb0 = st[(case, fit)][key]['Lb']
su, info = W.up(case[0], case[1], L.fit_by_label(fit), 3e16)
M0 = mwr(su, Lb0, 0.0, 1.0)
print(f'{case} {fit} {key}: Lambda_b {Lb0:.4e}, M_WR {M0:.4e}, ratio {Lb0 / M0:.3f}, L0 {math.log(Lb0 / M0):.4f}; one loop spends {1 / B1:.4f} e-fold above lam = 1')
for lam1 in (1.0, 8.8887):
    for dL in (0.25, 0.5, 1.0, 1.5, 2.0, math.log(350 / (Lb0 / M0))):
        Lb = Lb0 * math.exp(dL)
        if Lb > 2.9e16:
            print(f'  lam1 = {lam1}, dL = {dL:.3f}: Lambda_b {Lb:.3e} above the 3e16 range of the up-run; skipped'); continue
        # with E = 0, M_WR is too high (ratio stays ~ 30); increase E until M_WR falls to M0
        lo, hi = 0.0, None
        E = dL
        for _ in range(12):
            m = mwr(su, Lb, E, lam1)
            if m is None or m < M0:
                hi = E; break
            lo = E; E *= 1.6
        if hi is None:
            print(f'  lam1 = {lam1}, dL = {dL:.3f}: no bracket up to E = {E:.2f}'); continue
        for _ in range(14):
            mid = 0.5 * (lo + hi); m = mwr(su, Lb, mid, lam1)
            if m is None or m < M0: hi = mid
            else: lo = mid
        E = 0.5 * (lo + hi)
        print(f'  lam1 = {lam1}, dL = +{dL:.3f} ({100 * dL / math.log(Lb0 / M0):.0f} % of L0; Lambda_b {Lb:.3e}): needs E = {E:.3f} extra e-folds above lam1 '
              f'(bracket {lo:.3f}-{hi:.3f}); response dL/E = {dL / E:.3f}; E / (one-loop time above lam = 1) = {E * B1:.1f}')
