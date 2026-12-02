"""O lens: local (Morse) form of the lock at the rank-one orbit, for the flat constant-field spectral potential
V = sum_i G(m_i), G(m) = int_m^oo (v - m) F(v) dv (referee R1-12), m_i = eigenvalues of D_F^2/Lambda^2 on the Majorana block.
Claim: along the 6 d_R-type slice directions y at fixed Tr D_F^2 = M,
   V(y) - V(0) = [G'(0) - G'(M)] * (weight moved off the large eigenvalue) + O(y^4) = -[int_0^M F] * w(y),
so the SM point is a local fixed-norm MINIMUM along the slice iff int_0^M F(v) dv < 0  (M = (m_R/Lambda)^2).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.integrate import quad
def composite(X): return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)
e = np.eye(4); f = np.eye(2)
def G(F, m):
    return quad(lambda v: (v - m)*F(v), m, np.inf, limit=400, points=None)[0] if m < 50 else 0.0
def Gp(F, m): return -quad(F, m, np.inf, limit=400)[0]
cutoffs = {'e^-u': lambda v: np.exp(-v),
           'h(sqrt u) (CCvS entropy)': lambda v: np.log1p(np.exp(-np.sqrt(v))) + np.sqrt(v)/(1 + np.exp(np.sqrt(v))),
           '(1-u/1e-4) e^{-u/3e-4} (referee lock-escaping)': lambda v: (1 - v/1e-4)*np.exp(-v/3e-4)}
M = 3e-4
yv = np.array([0.3, -0.5j, 0.2 + 0.1j])      # a d_R-type slice direction (quark rows, R-down column)
for name, F in cutoffs.items():
    pred_coef = -quad(F, 0, M, limit=400)[0]          # = G'(0) - G'(M)
    vals = []
    for eps in (1e-2, 5e-3, 2.5e-3):
        X = np.outer(e[3], f[0]) + 0j
        X[:3, 1] = eps*yv
        H = composite(X); H = H/np.linalg.norm(H)*np.sqrt(M)      # fixed Tr D_F^2 of the block: sum of s^2 = M (per copy)
        s2 = np.linalg.svd(H, compute_uv=False)**2
        K = lambda m: quad(lambda v: (m - v)*F(v), 0, m, limit=400)[0] if m > 0 else 0.0   # exact: V diff = sum K(m_i) - K(M)
        V = sum(K(m) for m in s2) - K(M)
        moved = M - s2.max()
        vals.append((eps, V, moved, V/moved))
    print("%-48s -int_0^M F = %+.4e ; measured [V(y)-V(0)]/(weight moved) at eps = %s : %s"
          % (name, pred_coef, [v[0] for v in vals], ["%+.4e" % v[3] for v in vals]))
print("Reading: the ratio converges to -int_0^M F. Positive F => slice curvature < 0 (the SM point is a local maximum along the six")
print("d_R-type directions). The local lock: m^2(slice) ~ -Lambda^2 * <F>_[0,M] * (m_R/Lambda)^2-weight, i.e. Majorana-scale")
print("tachyons of size f0 m_R^2 for any cutoff with F ~ f0 > 0 near the origin.")
print("DONE")
