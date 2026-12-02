"""B4: separability lock. On the composite cone the Majorana spectrum of D_F(H(X)) is fixed by the singular values
(s1, s2) of X: nonzero D_F eigenvalue magnitudes {s1^2, s1 s2, s1 s2, s2^2} (x multiplicity). Hence for ANY separable
functional V = sum_j v(lambda_j^2) (bulk, boundary, flipped, graded by uniform Majorana-sector weights, any cutoff):
min over the maximally spread ray (s1 = s2) = 4 x min over the rank-one ray (s2 = 0) whenever min_m v(m) < v(0).
So no single trace (of either sign structure, bulk or boundary) has a symmetry-breaking rank-one GLOBAL minimum.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from b_common import *
rng = np.random.default_rng(23)
for k in range(3):
    X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))
    s = np.linalg.svd(X, compute_uv=False)
    ev = np.sort(np.abs(np.linalg.eigvalsh(DE(np.zeros((2, 2)), composite(X)))))
    ev = ev[ev > 1e-9]
    pred = np.sort(np.array([s[0]**2, s[0]*s[1], s[0]*s[1], s[1]**2]))
    vals, counts = np.unique(np.round(ev, 8), return_counts=True)
    print(f"X#{k}: singular values {np.round(s,4)}; nonzero |eig D_F| = {vals} x {counts}; prediction {np.round(pred,4)} (each x mult)")
# example separable functionals: v(m) = c_V G(m) + c_A B(m) for the heat kernel in the bulk-dominated regime, and a
# 'Li-sign' polynomial v = -a m + b m^2 - c m^2(...)  (any v with a negative dip)
def depth(v, mu, Ms):
    return min(np.sum(v(M*mu)) - np.sum(v(0*mu)) for M in Ms)
def spec_unit(X):
    ev = np.linalg.eigvalsh(DE(np.zeros((2, 2)), composite(X))); m = ev**2; return m/np.sum(m)
Xr = np.zeros((4, 2), complex); Xr[3, 0] = 1
Xs = np.zeros((4, 2), complex); Xs[0, 0] = Xs[1, 1] = 1
Ms = np.linspace(0, 400, 40001)
for name, v in (('heat, bulk-dominated  e^-m', lambda m: np.exp(-m)),
                ('generic dip  -m + 0.6 m^1.5', lambda m: -m + 0.6*m**1.5),
                ('Mexican hat  -m + m^2/2', lambda m: -m + 0.5*m*m)):
    dr, ds = depth(v, spec_unit(Xr), Ms), depth(v, spec_unit(Xs), Ms)
    print(f"{name:60s}: rank-one depth {dr:+.4f}, spread depth {ds:+.4f}, ratio {ds/dr if dr else float('nan'):.3f}")
