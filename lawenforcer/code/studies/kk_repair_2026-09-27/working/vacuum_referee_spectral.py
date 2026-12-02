# vacuum_referee_spectral.py -- referee side-check (exploratory): the FULL (non-truncated) spectral action on
# M4 x S^5(a) x S^3(b) as a radius potential. The proposer used the a4 truncation, which is not valid at Lambda a ~ 1.
# 4D Einstein-frame potential from Tr f(D^2/Lambda^2): V_E ~ N / Dn^2 with
#   N  = sum_lam F0(lam^2/Lambda^2),  F0(x) = int_0^inf f(x+u) u du   (4D momentum integral of the vacuum term)
#   Dn = sum_lam F1(lam^2/Lambda^2),  F1(x) = int_0^inf f(x+u) du     (coefficient of R4: the 4D Planck mass)
# Dirac on S^n(r): +-(k+n/2)/r, multiplicity 2^[n/2] C(k+n-1,k) per sign. Product: D^2 = D5^2 + D3^2.
# For f >= 0, F0 >= 0 so V_E >= 0: no Minkowski vacuum without a sign-indefinite moment (analytic).
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.special import erfc, comb
from scipy.optimize import minimize

K = 200
k = np.arange(K)
ev5 = (k + 2.5) ** 2; m5 = 8 * comb(k + 4, 4)
ev3 = (k + 1.5) ** 2; m3 = 4 * comb(k + 2, 2)
E = ev5[:, None], ev3[None, :]
MM = m5[:, None] * m3[None, :]

def F_gauss(x):
    F1 = 0.5 * math.sqrt(math.pi) * erfc(x)
    F0 = 0.5 * np.exp(-x ** 2) - x * F1
    return F0, F1

def F_exp(x):
    return np.exp(-x), np.exp(-x)

def VE(la, lb, F):
    x = ev5[:, None] / la ** 2 + ev3[None, :] / lb ** 2
    F0, F1 = F(x)
    N = np.sum(MM * F0); Dn = np.sum(MM * F1)
    return N / Dn ** 2

for name, F in (("f = exp(-x) (heat kernel)", F_exp), ("f = exp(-x^2)", F_gauss)):
    print("=" * 90); print(name)
    grid = np.exp(np.linspace(np.log(0.5), np.log(12), 40))
    V = np.array([[VE(la, lb, F) for lb in grid] for la in grid])
    # interior local minima on the grid
    mins = []
    for i in range(1, len(grid) - 1):
        for j in range(1, len(grid) - 1):
            if V[i, j] < V[i - 1:i + 2, j - 1:j + 2].ravel()[np.arange(9) != 4].min():
                mins.append((grid[i], grid[j], V[i, j]))
    print("  V_E at (La,Lb) = (0.5,0.5): %.3e ; (12,12): %.3e ; min sign of V: %s" % (V[0, 0], V[-1, -1], np.sign(V.min())))
    print("  interior grid local minima (Lambda a, Lambda b, V):", [(round(a, 3), round(b, 3), '%.3e' % v) for a, b, v in mins] or "none")
    # monotonicity along the diagonal and along fixed-volume
    d = [VE(s, s, F) for s in (1, 2, 4, 8)]
    print("  along a=b: V_E(1,2,4,8) =", ['%.3e' % x for x in d])
    for a, b, v in mins[:3]:
        r = minimize(lambda p: VE(math.exp(p[0]), math.exp(p[1]), F), [math.log(a), math.log(b)], method='Nelder-Mead',
                     options=dict(xatol=1e-10, fatol=1e-16))
        la, lb = np.exp(r.x)
        print("   refined minimum: Lambda a = %.4f, Lambda b = %.4f, a/b = %.4f, V_E = %.3e (>0: de Sitter)" % (la, lb, la / lb, r.fun))
print("done")
