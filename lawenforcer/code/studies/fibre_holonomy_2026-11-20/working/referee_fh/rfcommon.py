# rfcommon.py  (referee FH; own code, nothing imported from the authors' scripts)
# Chart on F: coordinates x_a = independent entries of the symmetric matrix g (lower indices).
# Metric on F:  M_ab(g) = |det g|^s [ tr(g^-1 E_a g^-1 E_b) + lam tr(g^-1 E_a) tr(g^-1 E_b) ].
# Christoffel symbols from ANALYTIC first derivatives of M; Riemann from 4th-order central differences of Gamma;
# nabla Riemann from 4th-order central differences of Riemann.  No closed formula for the curvature is used here.
import numpy as np

IDX = [(i, i) for i in range(4)] + [(i, j) for i in range(4) for j in range(i + 1, 4)]
E = np.zeros((10, 4, 4))
for a, (i, j) in enumerate(IDX):
    E[a, i, j] = 1.0
    E[a, j, i] = 1.0
ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def mat(x):
    return np.einsum('a,aij->ij', x, E)


def vec(H):
    return np.array([H[i, j] for (i, j) in IDX])


def metric_and_d(x, s, lam):
    g = mat(x)
    gi = np.linalg.inv(g)
    P = np.einsum('ij,ajk->aik', gi, E)
    t = np.einsum('aii->a', P)
    PP = np.einsum('aij,bji->ab', P, P)
    M0 = PP + lam * np.outer(t, t)
    T3 = np.einsum('cij,ajk,bki->abc', P, P, P)          # tr(P_c P_a P_b)
    dM0 = -(T3 + np.einsum('abc->bac', T3)) - lam * (np.einsum('ca,b->abc', PP, t) + np.einsum('a,cb->abc', t, PP))
    D = abs(np.linalg.det(g)) ** s
    M = D * M0
    dM = D * dM0 + s * D * np.einsum('ab,c->abc', M0, t)   # dM[a,b,c] = d_c M_ab
    return M, dM


def gamma(x, s, lam):
    M, dM = metric_and_d(x, s, lam)
    Mi = np.linalg.inv(M)
    # Gamma^a_bc = 1/2 M^ad (d_b M_dc + d_c M_db - d_d M_bc)
    S = np.einsum('dcb->dbc', dM) + dM - np.einsum('bcd->dbc', dM)
    return 0.5 * np.einsum('ad,dbc->abc', Mi, S)


def _fd(f, x, h):
    out = []
    for c in range(10):
        e = np.zeros(10)
        e[c] = h
        out.append((-f(x + 2 * e) + 8 * f(x + e) - 8 * f(x - e) + f(x - 2 * e)) / (12 * h))
    return np.array(out)        # index 0 = derivative direction


def riemann(x, s, lam, h=2e-3):
    """R[a,b,c,d]: R(e_c,e_d) e_b = R^a_bcd e_a."""
    G = gamma(x, s, lam)
    dG = _fd(lambda y: gamma(y, s, lam), x, h)          # dG[c,a,d,b] = d_c Gamma^a_db
    R = (np.einsum('cadb->abcd', dG) - np.einsum('dacb->abcd', dG)
         + np.einsum('ace,edb->abcd', G, G) - np.einsum('ade,ecb->abcd', G, G))
    return R


def nabla_riemann(x, s, lam, h=2e-3):
    """DR[e,a,b,c,d] = (nabla_e R)^a_bcd."""
    G = gamma(x, s, lam)
    R = riemann(x, s, lam, h)
    dR = _fd(lambda y: riemann(y, s, lam, h), x, h)
    DR = (dR + np.einsum('aef,fbcd->eabcd', G, R) - np.einsum('feb,afcd->eabcd', G, R)
          - np.einsum('fec,abfd->eabcd', G, R) - np.einsum('fed,abcf->eabcd', G, R))
    return DR


def Gform(g, h1, h2, lam):
    gi = np.linalg.inv(g)
    A1, A2 = gi @ h1, gi @ h2
    return np.trace(A1 @ A2) + lam * np.trace(A1) * np.trace(A2)


def formula_R(g, h1, h2, h3, s, lam):
    """The authors' closed formula, coded independently, used ONLY for comparison."""
    gi = np.linalg.inv(g)
    A1, A2, A3 = gi @ h1, gi @ h2, gi @ h3
    c12 = A1 @ A2 - A2 @ A1
    first = -0.25 * g @ (c12 @ A3 - A3 @ c12)
    hat = lambda h: h - np.trace(gi @ h) / 4 * g
    k1, k2, k3 = hat(h1), hat(h2), hat(h3)
    kap = -s * s / (1 + 4 * lam)
    return first + kap * (Gform(g, k2, k3, lam) * k1 - Gform(g, k1, k3, lam) * k2)


def random_lorentzian(rng):
    while True:
        L = np.eye(4) + 0.35 * rng.standard_normal((4, 4))
        if abs(np.linalg.det(L)) > 0.3:
            return L.T @ ETA @ L


def rank(Mx, tol=1e-6):
    sv = np.linalg.svd(Mx, compute_uv=False)
    return int((sv > tol * sv[0]).sum()), sv
