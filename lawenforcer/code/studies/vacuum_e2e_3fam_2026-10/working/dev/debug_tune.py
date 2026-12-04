"""Debug tune_D5 (development; not cited)."""
import sys, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np
import e3f_common as C
import e2e_common as EC
from scipy.optimize import brentq
kap = 1.07
d = C.tdir('P-H'); cp = C.cfg('R'); t = cp['t']
LH = (np.load(d / 'spec_H.npy') + kap*np.load(d / 'X_H.npy') + t*(np.load(d / 'P_H.npy') + kap*np.load(d / 'Q_H.npy') + kap*kap*np.load(d / 'R_H.npy'))/C.P16)
ENG = json.loads((HERE.parent / 'e3f_engine_n1_run1.json').read_text(encoding='utf-8'))['textures']['P-H']
u = (np.eye(3) + t*(np.array(ENG['B0']) + kap*np.array(ENG['dB']))/C.P16) @ np.array([1.0, 1.0, 0.0])
pot = C.NLLPot(LH, u, np.load(d / 'portal.npy'), C.G_COUP, C.G_COUP, [C.YM1, 0, 0], [C.YM1, 0, 0], cp['w']**2, cp['mu2'])
r_w = cp['w']/C.YM1
ray = C.Ray(pot, EC.named_points()['D5'])
f = lambda m: ray.derivs(m, r_w, need=1)[1]
m_LL = -2*ray.Q*r_w*r_w/ray.A2
D = max(abs(m_LL), 1e-3); lo, hi = m_LL - D, m_LL + D
print('m_LL', m_LL, 'A2', ray.A2, 'u', u, 'bracket', lo, hi, f(lo), f(hi))
k = 0
while f(lo)*f(hi) > 0 and k < 40:
    D *= 2; lo, hi = m_LL - D, m_LL + D; k += 1
print('bracket after', k, 'doublings', lo, hi, f(lo), f(hi))
for xt in (1e-16, 1e-20):
    m0, rr = brentq(f, lo, hi, xtol=xt, rtol=1e-14, maxiter=500, full_output=True)
    print('xtol', xt, 'root', m0, 'f(root)', f(m0), rr.iterations, rr.converged)
ms = np.linspace(lo, hi, 41)
print([f'{m:+.3e}:{f(m):+.2e}' for m in ms])
tu = C.tune_D5(pot, r_w)
print('tune_D5', tu['m0sq'], f(tu['m0sq']))
