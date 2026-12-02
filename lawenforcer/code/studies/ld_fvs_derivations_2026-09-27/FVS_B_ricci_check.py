"""FVS_B_ricci_check.py -- Method B, step 0: validate the multiply-warped-product Ricci formula used by FVS_B_core.

Metric  g = g_B(y) + sum_i f_i(y)^2 ghat_i,  base B of dimension n_B with coordinates y, fibres F_i of dimension d_i,
        Ric(ghat_i) = kappa_i (d_i - 1) ghat_i.
Formula (Dobarro-Unal; O'Neill for one fibre), with phi_i = ln f_i:
  Ric(X,Y)            = Ric_B(X,Y) - sum_i d_i [ Hess_B phi_i(X,Y) + dphi_i(X) dphi_i(Y) ]
  Ric(X,V)            = 0
  Ric(V,W)/g(V,W)     = kappa_i (d_i-1) e^{-2 phi_i} - Lap_B phi_i - < dphi_i , sum_j d_j dphi_j >_B     (V,W in F_i)
Checked against a brute-force sympy Ricci tensor of the full metric, at random points, for
  test 1: base 3D (t,x,y) with a generic non-diagonal Lorentzian metric, fibres S^2 (d=2,kappa=1) and R^1 (d=1,kappa=0);
  test 2: base 3D, fibre S^3 (d=3, kappa=1).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import sympy as sp
import random

random.seed(7)
t, x, y = sp.symbols('t x y', real=True)
Y = [t, x, y]


def ricci(g, X):
    n = len(X)
    gi = g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                 for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
    R = sp.zeros(n, n)
    for b in range(n):
        for c in range(b, n):
            v = 0
            for a in range(n):
                v += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                for d in range(n):
                    v += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
            R[b, c] = v
            R[c, b] = v
    return R


def base_metric():
    # generic non-diagonal metric with small polynomial deformations of diag(-1,1,1) (exact rationals)
    def poly():
        c = [sp.Rational(random.randint(-9, 9), 40) for _ in range(4)]
        return c[0] * t + c[1] * x ** 2 + c[2] * x * y + c[3] * t * y
    gB = sp.Matrix(3, 3, lambda i, j: 0)
    base = [-1, 1, 1]
    for i in range(3):
        for j in range(i, 3):
            v = (base[i] if i == j else 0) + poly()
            gB[i, j] = v
            gB[j, i] = v
    return gB


def formula(gB, fibres):
    """fibres: list of (f, d, kappa). Returns base Ricci matrix and list of fibre Ricci/g."""
    gi = gB.inv()
    RB = ricci(gB, Y)
    n = 3
    Gam = [[[sum(gi[a, d] * (sp.diff(gB[d, b], Y[c]) + sp.diff(gB[d, c], Y[b]) - sp.diff(gB[b, c], Y[d]))
                 for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
    phis = [sp.log(f) for f, d, k in fibres]
    dphi = [[sp.diff(p, Y[a]) for a in range(n)] for p in phis]
    hess = [sp.Matrix(n, n, lambda a, b: sp.diff(p, Y[a], Y[b]) - sum(Gam[c][a][b] * sp.diff(p, Y[c]) for c in range(n)))
            for p in phis]
    Rb = RB.copy()
    for i, (f, d, k) in enumerate(fibres):
        for a in range(n):
            for b in range(n):
                Rb[a, b] -= d * (hess[i][a, b] + dphi[i][a] * dphi[i][b])
    S = [sum(fibres[j][1] * dphi[j][a] for j in range(len(fibres))) for a in range(n)]
    Rf = []
    for i, (f, d, k) in enumerate(fibres):
        lap = sum(gi[a, b] * hess[i][a, b] for a in range(n) for b in range(n))
        inner = sum(gi[a, b] * dphi[i][a] * S[b] for a in range(n) for b in range(n))
        Rf.append(k * (d - 1) * sp.exp(-2 * phis[i]) - lap - inner)
    return Rb, Rf


def run(test):
    gB = base_metric()
    if test == 1:
        f1 = 1 + t / 5 + x * y / 7 + sp.Rational(1, 3) * sp.sin(y) / 3
        f2 = sp.Rational(3, 2) + x / 4 - t * y / 6
        th, ph, z = sp.symbols('th ph z', real=True)
        X = Y + [th, ph, z]
        g = sp.zeros(6, 6)
        g[:3, :3] = gB
        g[3, 3] = f1 ** 2
        g[4, 4] = f1 ** 2 * sp.sin(th) ** 2
        g[5, 5] = f2 ** 2
        fibres = [(f1, 2, 1), (f2, 1, 0)]
        fib_idx = [(3, g[3, 3]), (5, g[5, 5])]
    else:
        f1 = 2 + t / 3 + x ** 2 / 5 - y / 7
        c1, c2, c3 = sp.symbols('c1 c2 c3', real=True)
        X = Y + [c1, c2, c3]
        g = sp.zeros(6, 6)
        g[:3, :3] = gB
        g[3, 3] = f1 ** 2
        g[4, 4] = f1 ** 2 * sp.sin(c1) ** 2
        g[5, 5] = f1 ** 2 * sp.sin(c1) ** 2 * sp.sin(c2) ** 2
        fibres = [(f1, 3, 1)]
        fib_idx = [(3, g[3, 3])]
    R = ricci(g, X)
    Rb, Rf = formula(gB, fibres)
    worst = 0.0
    for trial in range(3):
        pt = {s: sp.Rational(random.randint(-30, 30), 97) for s in Y}
        pt.update({s: sp.Rational(random.randint(20, 120), 97) for s in X[3:]})
        for a in range(3):
            for b in range(3):
                d = sp.N((R[a, b] - Rb[a, b]).subs(pt), 30)
                worst = max(worst, abs(float(d)))
        for (idx, gval), rf in zip(fib_idx, Rf):
            d = sp.N((R[idx, idx] / gval - rf).subs(pt), 30)
            worst = max(worst, abs(float(d)))
        # mixed base-fibre and fibre-fibre off-diagonal components vanish
        for a in range(6):
            for b in range(a + 1, 6):
                if a < 3 and b < 3:
                    continue
                d = sp.N(R[a, b].subs(pt), 30)
                worst = max(worst, abs(float(d)))
    print('test %d: max |brute force - formula| over 3 random points = %.2e' % (test, worst))
    return worst


if __name__ == '__main__':
    w1 = run(1)
    w2 = run(2)
    ok = max(w1, w2) < 1e-20
    print('RICCI FORMULA CHECK:', 'PASS' if ok else 'FAIL')
