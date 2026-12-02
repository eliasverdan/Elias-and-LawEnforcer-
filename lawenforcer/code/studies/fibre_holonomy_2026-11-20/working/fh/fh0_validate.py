# fh0_validate.py : validation of the curvature code on known cases.  Output: out_fh0.txt
# EXPECTED (written before the first run):
#  V1 cone over the round 2-sphere, dr^2 + r^2 dOmega^2, chart code: Riemann = 0 (to ~1e-6).
#  V2 n = 2 Riemannian, s = 0: positive 2x2 matrices with tr((g^-1 dg)^2) = R x H^2; the unimodular part has
#     sectional curvature -1/2 (it is 2 (dx^2+dy^2)/y^2); chart code and algebraic formula agree; trace direction
#     in the nullity.
#  V3 n = 2: the general-n formula kappa = -n s^2 / (4 (1 + n lam)) predicts that |det g|^s G_lam on 2x2 positive
#     matrices is FLAT exactly when kappa = 1/2, i.e. s^2 = -(1 + 2 lam) (timelike cone over H^2 = Milne/Minkowski);
#     e.g. lam = -1, s = 1 flat; lam = -1, s = 0.7 not flat.  Chart code (no formula used) must show this.
#  V4 chart Riemann = algebraic formula Rsym + kappa (A^ ^ B^) at random points for n = 2 and n = 3 (Lorentzian
#     n = 3 included), several (s, lam), to ~1e-7.
import numpy as np
from fhcommon import *

out = open('out_fh0.txt', 'w')


def P(*a):
    print(*a)
    print(*a, file=out)


rng = np.random.default_rng(11)

# V1
def cone_metric(x):
    r, th, ph = x
    return np.diag([1.0, r * r, r * r * np.sin(th) ** 2])


x0 = np.array([1.3, 0.9, 0.4])
R = riemann_from_gamma(lambda x: gamma_generic(cone_metric, x), x0, eps=1e-3)
P('V1 cone over S^2: max |Riemann| =', '%.2e' % np.abs(R).max())


def sphere_metric(x):
    th, ph = x
    return np.diag([1.0, np.sin(th) ** 2])


R = riemann_from_gamma(lambda x: gamma_generic(sphere_metric, x), np.array([0.9, 0.4]), eps=1e-3)
Gs = sphere_metric([0.9, 0.4])
K = Gs[0, 0] * R[0, 1, 0, 1] / (Gs[0, 0] * Gs[1, 1])
P('V1b round S^2 (control, must be +1 in the convention G(R(X,Y)Y,X)>0): K =', '%.6f' % K)


def chart_R(x, n, lam, s):
    return riemann_from_gamma(lambda y: christoffel(*chart_metric_and_d(y, n, lam, s)), x)


def formula_R(g, lam, s):
    F = Fibre(g, lam)
    N = F.N
    R = np.zeros((N, N, N, N))
    E = np.eye(N)
    for i in range(N):
        for j in range(N):
            R[:, :, i, j] = F.Rformula(E[i], E[j], s)
    return R, F


def nomizu_R(g, lam, s):
    F = Fibre(g, lam)
    N = F.N
    R = np.zeros((N, N, N, N))
    E = np.eye(N)
    for i in range(N):
        for j in range(N):
            R[:, :, i, j] = F.R(E[i], E[j], s)
    return R


# V2
g = np.array([[1.3, 0.4], [0.4, 0.9]])
F = Fibre(g, 0.0)
Rc = chart_R(F.vec(g), 2, 0.0, 0.0)
Rf, _ = formula_R(g, 0.0, 0.0)
P('V2 n=2 Riemannian s=0: |chart - formula| =', '%.2e' % np.abs(Rc - Rf).max(), ' |chart| =', '%.3f' % np.abs(Rc).max())
a = F.traceless(rng.normal(size=3))
b = F.traceless(rng.normal(size=3))
Rab = np.einsum('lkij,i,j->lk', Rc, a, b)
sec = (a @ F.GM @ Rab @ b) / ((a @ F.GM @ a) * (b @ F.GM @ b) - (a @ F.GM @ b) ** 2)
P('V2 sectional curvature of the unimodular part (expected -0.5):', '%.6f' % sec)
P('V2 trace direction in the nullity: max |R(g,.)| =', '%.2e' % np.abs(np.einsum('lkij,i->lkj', Rc, F.unit)).max())

# V3
for lam, s in [(-1.0, 1.0), (-1.0, -1.0), (-0.75, np.sqrt(0.5)), (-1.0, 0.7), (0.0, 1.0)]:
    Rc = chart_R(F.vec(g), 2, lam, s)
    P('V3 n=2 lam=%.2f s=%.4f : kappa = %.4f ; max|Riemann(chart)| = %.2e' % (lam, s, -2 * s * s / (4 * (1 + 2 * lam)), np.abs(Rc).max()))

# V4
cases = [(np.array([[1.3, 0.4], [0.4, 0.9]]), -1.0, 0.6), (np.array([[1.0, 0.2], [0.2, -0.8]]), -0.3, 0.5)]
g3 = np.diag([1.0, -1.0, -1.0]) + 0.15 * np.array([[0.3, 1.0, -0.5], [1.0, 0.2, 0.7], [-0.5, 0.7, -0.4]])
cases += [(g3, -0.5, 0.5), (g3, -0.2, -0.8), (g3, -0.5, 0.0)]
for g, lam, s in cases:
    F = Fibre(g, lam)
    Rc = chart_R(F.vec(g), g.shape[0], lam, s)
    Rf, _ = formula_R(g, lam, s)
    Rn = nomizu_R(g, lam, s)
    sig = np.sign(np.linalg.eigvalsh(g)).astype(int).tolist()
    P('V4 n=%d sig(g)=%s lam=%.2f s=%.2f : |chart-formula| = %.2e ; |Nomizu-formula| = %.2e ; |chart| = %.3f'
      % (g.shape[0], sig, lam, s, np.abs(Rc - Rf).max(), np.abs(Rn - Rf).max(), np.abs(Rc).max()))
out.close()
