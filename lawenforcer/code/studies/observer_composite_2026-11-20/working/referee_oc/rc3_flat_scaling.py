# rc3_flat_scaling.py  (referee OC, 20 Nov 2026).  Run: py -3.11 rc3_flat_scaling.py > rc3_output.txt
# Flat spacetime, g = eta, u = U/|U|, U = (1, eps phi(x)).  Full nonlinear curvature of the closed-form connection
# (verified equal to the definition in rc2) by complex step, against the h = 0 linear formula verified exactly in rc1:
#   F_lin(0i) = rho(X_i) + 2t (d_0 beta_ij - d_i beta_0j) W_j,  F_lin(ik) = 2t (d_i beta_kj - d_k beta_ij) W_j,
#   (X_i)^k_j = -d_i(d_k v^j - d_j v^k),  beta_0j = -d_0 v^j,  beta_ij = d_j v^i,  W_j = (w0 (.) e^j) ^ eta.
# PREDICTIONS (written before the first run):
#  L1 the four rf4 sample fields: |F(eps)/eps - F_lin|/|F_lin| = O(eps) (halves with eps); the symmetric quotient
#     (F(eps) - F(-eps))/(2 eps) matches F_lin to O(eps^2) (quarters with eps).
#  L2 static gradient field: F_lin = 0 and |F(eps)| = O(eps^2) (ratio 4 per halving).
#  L3 (beyond the report) the kernel of F_lin at h = 0 is larger than "static curl-free": a uniformly translating
#     aether v = a(t) and a rigidly rotating one v = Omega(t) x x with time-dependent Omega also give F_lin = 0 and
#     |F(eps)| = O(eps^2).
import itertools
import numpy as np
import sympy as sp
from rc_common import *

Xs = sp.symbols('x0:4', real=True)
t_, x_, y_, z_ = Xs


class FlatField(Fields):
    def __init__(self, Uexpr):
        self.Uf = sp.lambdify(Xs, list(Uexpr), 'numpy')
        jac = [[sp.diff(Ui, Xm) for Xm in Xs] for Ui in Uexpr]      # jac[i][m] = d_m U^i
        self.dUf = sp.lambdify(Xs, jac, 'numpy')

    def g(self, x):
        return ETA * (1 + 0 * x[0])

    def dg(self, x):
        return np.zeros((4, 4, 4)) * (1 + 0 * x[0])

    def U(self, x):
        return np.array([complex(q) for q in self.Uf(*x)]) if np.iscomplexobj(x) else np.array(self.Uf(*x), dtype=float)

    def dU(self, x):
        J = self.dUf(*x)
        return np.array(J, dtype=complex if np.iscomplexobj(x) else float).T


def phi_fields():
    return {
        "generic": [0.3 * x_ + 0.2 * t_ * y_ - 0.1 * z_ ** 2 + 0.25 * t_,
                    -0.2 * t_ + 0.15 * x_ * z_ + 0.3 * y_,
                    0.1 * y_ ** 2 - 0.25 * t_ * x_ + 0.2 * z_ - 0.15 * x_],
        "static rotational": [0.3 * y_ ** 2 - 0.2 * z_, 0.25 * x_ * z_, -0.1 * x_ ** 2 + 0.2 * y_],
        "time-dependent gradient": [(1 + 0.5 * t_ + 0.3 * t_ ** 2) * q for q in
                                    [0.4 * x_ * y_ + 0.15 * z_, 0.2 * x_ ** 2 - 0.1 * z_ ** 2, -0.2 * y_ * z_ + 0.15 * x_ + 0.15 * z_ ** 2]],
        "static gradient": [0.4 * x_ * y_ + 0.15 * z_, 0.2 * x_ ** 2 - 0.1 * z_ ** 2, -0.2 * y_ * z_ + 0.15 * x_ + 0.15 * z_ ** 2],
        "uniform a(t)": [0.3 * t_ ** 2 + 0.1 * t_ ** 3, -0.2 * t_ ** 2, 0.15 * t_ ** 3],
        "rigid rotation Omega(t)": None,
    }


Om = sp.Matrix([0.2 + 0.3 * t_, -0.1 * t_ ** 2, 0.25 + 0.05 * t_ ** 3])
rr = sp.Matrix([x_, y_, z_])
rigid = list(Om.cross(rr))

lam, s = -0.5, 0.5
t = s / (2 * (1 + 4 * lam))
W = [wedge(EB[[p for p in range(10) if PAIRS[p] == (0, j)][0]], ETA, ETA, lam) for j in (1, 2, 3)]
xp0 = np.array([0.3, -0.2, 0.5, 0.1])


def F_lin_formula(phi):
    v = [None] + list(phi)
    d2 = lambda f, a, b: float(sp.diff(f, Xs[a], Xs[b]).subs(dict(zip(Xs, xp0))))
    beta = lambda mu, j, a: (-d2(v[j], 0, a) if mu == 0 else d2(v[mu], j, a))    # d_a beta_{mu j}
    out = {}
    for m, n in itertools.combinations(range(4), 2):
        Fm = np.zeros((10, 10))
        if m == 0:
            Xr = np.zeros((4, 4))
            for k, j in itertools.product((1, 2, 3), repeat=2):
                Xr[k, j] = -(d2(v[j], k, n) - d2(v[k], j, n))
            Fm += rho(Xr)
        for j in (1, 2, 3):
            Fm += 2 * t * (beta(n, j, m) - beta(m, j, n)) * W[j - 1]
        out[(m, n)] = Fm
    return out


def F_nonlin(phi, eps):
    U = [sp.Integer(1)] + [eps * q for q in phi]
    F = FlatField(U)
    return curvature(lambda y: N_closed(F, y, lam, s, 2.0), xp0)


for name, phi in phi_fields().items():
    if phi is None:
        phi = rigid
    Fl = F_lin_formula(phi)
    nl = max(np.abs(M).max() for M in Fl.values())
    rows = []
    for eps in [0.05, 0.025, 0.0125]:
        Fp = F_nonlin(phi, eps)
        Fm_ = F_nonlin(phi, -eps)
        nF = max(np.abs(M).max() for M in Fp.values())
        one = max(np.abs(Fp[k] / eps - Fl[k]).max() for k in Fl)
        sym2 = max(np.abs((Fp[k] - Fm_[k]) / (2 * eps) - Fl[k]).max() for k in Fl)
        rows.append((eps, nF, one, sym2))
    print(f"{name:26s}: |F_lin| = {nl:.4f}")
    for (eps, nF, one, sym2) in rows:
        if nl > 1e-12:
            print(f"   eps={eps:.4f}: |F|={nF:.3e}  |F/eps - F_lin|/|F_lin| = {one / nl:.2e}   |sym. quotient - F_lin|/|F_lin| = {sym2 / nl:.2e}")
        else:
            print(f"   eps={eps:.4f}: |F|={nF:.3e}  |sym. quotient| = {sym2:.1e}")
    if nl <= 1e-12:
        print(f"   ratio |F| per halving: {rows[0][1] / rows[1][1]:.3f}, {rows[1][1] / rows[2][1]:.3f}  (4 = quadratic)")
