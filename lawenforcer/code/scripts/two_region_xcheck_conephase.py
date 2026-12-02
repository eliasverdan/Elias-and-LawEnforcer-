"""xcheck: P_a on the full composite cone including the phases of X, at M = infinity (heat kernel).
Cone point X = x e^{ia} E_30 + y e^{ib} E_01 (x^2 + y^2 = 1): H = x^2 e^{2ia} e6 e6^T + y^2 e^{2ib} e1 e1^T + xy e^{i(a+b)}(e0 e7^T + e7 e0^T).
By the O(8) symmetry of P_a the modes decouple: (x^2, 2a), (y^2, 2b), (xy, a+b), (xy, a+b+pi), and the exact per-mode
M = inf trace (derived in the report, checked against the 32x32 engine in two_region_xcheck_smoothscan.py S6) is
    g(mu, phi) = e^{-t mu^2 sin^2 phi} erfc(sqrt(t) mu cos phi) - e^{-t mu^2}.
Continuous minimisation over (a, b) for each delta; the optimum is re-evaluated with the 32x32 engine.
Run:  python two_region_xcheck_conephase.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import erfc, exp, sqrt
from scipy.optimize import minimize
from two_region_xcheck_fast import T_inf_batch, heat_batch
from two_region_xcheck_engine import *

def g(mu, phi, t):
    return exp(-t*mu*mu*np.sin(phi)**2)*erfc(sqrt(t)*mu*np.cos(phi)) - exp(-t*mu*mu)

def Icone(delta, a, b, t):
    s = sqrt(max(0.0, 1 - 4*delta)); x2 = (1 + s)/2; y2 = (1 - s)/2; xy = sqrt(x2*y2)
    return g(x2, 2*a, t) + g(y2, 2*b, t) + g(xy, a + b, t) + g(xy, a + b + np.pi, t)

if __name__ == "__main__":
    for t in (0.3, 1.0, 3.0):
        print(f"t = {t}:  rank one (aligned) I = {g(1.0, 0.0, t): .8f}")
        best_all = None
        for d in (0.01, 0.05, 0.1, 0.15, 0.2, 0.25):
            best = None
            for a0 in np.linspace(0, np.pi, 7):
                for b0 in np.linspace(0, np.pi, 7):
                    r = minimize(lambda v: Icone(d, v[0], v[1], t), [a0, b0], method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-13})
                    if best is None or r.fun < best[0]:
                        best = (r.fun, r.x)
            s = sqrt(max(0.0, 1 - 4*d)); x = sqrt((1 + s)/2); y = sqrt((1 - s)/2)
            X = np.zeros((4, 2), complex); X[3, 0] = x*np.exp(1j*best[1][0]); X[0, 1] = y*np.exp(1j*best[1][1])
            Din = DE(np.zeros((2, 2)), composite(X))
            eng = heat_batch(lambda z: T_inf_batch(Din, P_A, z), t)
            print(f"   delta={d:4.2f}: min over phases I = {best[0]: .8f} at (a, b) = ({best[1][0] % np.pi:.4f}, {best[1][1] % np.pi:.4f});"
                  f"  32x32 engine at that point {eng: .8f};  beats rank one: {best[0] < g(1.0, 0.0, t)}")
