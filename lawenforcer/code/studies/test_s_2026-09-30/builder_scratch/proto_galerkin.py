"""Prototype: in-sector Galerkin global check. One family, pure Majorana cone, Hessian units (V = 2c4 tr(HH^+)^2 -
2c2 |H|^2, K = 1/2 G, G = 2|dH|^2). Sector W_B = diag(w,w,w,1) on L(3,1) (Hopf Z3 on S^3 in C^2): lepton row of X = zero
mode (constant); colour rows = lowest twisted multiplet X_ja(z) = x_ja1 z1 + x_ja2 z2 (character w, eigenvalue 3/R^2).
E = <V(H(y))> + (lambda/3) <|grad_S H|^2>, lambda = 3/R^2 in Hessian units (shape crossing at lambda = 2 c2)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, time
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.optimize import minimize

C2, C4 = 1.0, 0.5
# composite index maps: H[i, j] = X[j//2, i%2] * X[i//2, j%2]
II = np.arange(8)
JJ = np.arange(8)
A_I = (II // 2)[:, None] * np.ones(8, int)[None, :]     # i//2 over (i,j)
a_I = (II % 2)[:, None] * np.ones(8, int)[None, :]
B_J = np.ones(8, int)[:, None] * (JJ // 2)[None, :]
b_J = np.ones(8, int)[:, None] * (JJ % 2)[None, :]


def comp(X):                 # X: (P,4,2) -> H: (P,8,8), H[p,i,j] = X[p, j//2, i%2] X[p, i//2, j%2]
    return X[:, B_J, a_I] * X[:, A_I, b_J]


def bil(X, Y):               # D(X, Y) = comp(X+Y) - comp(X) - comp(Y)
    return X[:, B_J, a_I] * Y[:, A_I, b_J] + Y[:, B_J, a_I] * X[:, A_I, b_J]


def Phi(Gm, Yb):
    """Phi(G, Ybar)_{Kc} = sum_{I,b} G_{(Ic),(Kb)} Ybar_{Ib} + sum_{J,a} G_{(Ka),(Jc)} Ybar_{Ja}; G: (P,8,8), Yb: (P,4,2)."""
    P = Gm.shape[0]
    G4 = Gm.reshape(P, 4, 2, 4, 2)              # G[(I,c),(K,b)] -> G4[p, I, c, K, b]
    t1 = np.einsum('picKb,pib->pKc', G4, Yb)    # sum over I (=i) and b
    t2 = np.einsum('pKaJc,pJa->pKc', G4, Yb)
    return t1 + t2


def quadrature(nu=6, na=12):
    xg, wg = np.polynomial.legendre.leggauss(nu)
    u = (xg + 1) / 2; wu = wg / 2
    al = 2 * np.pi * np.arange(na) / na
    U, A, Bb = np.meshgrid(u, al, al, indexing='ij')
    W = np.meshgrid(wu, np.ones(na) / na, np.ones(na) / na, indexing='ij')
    Wt = (W[0] * W[1] * W[2]).ravel()
    z1 = (np.sqrt(U) * np.exp(1j * A)).ravel()
    z2 = (np.sqrt(1 - U) * np.exp(1j * Bb)).ravel()
    return z1, z2, Wt


Z1, Z2, WQ = quadrature()
P = len(WQ)


def unpack_params(p):
    c = p[0::2] + 1j * p[1::2]                    # 14 complex: x0 (2), then x_{j a i} j=0..2, a=0,1, i=0,1
    x0 = c[:2]
    xc = c[2:].reshape(3, 2, 2)
    return x0, xc


def fields(p):
    x0, xc = unpack_params(p)
    X = np.zeros((P, 4, 2), complex)
    X[:, 3, :] = x0[None, :]
    X[:, :3, :] = xc[None, :, :, 0] * Z1[:, None, None] + xc[None, :, :, 1] * Z2[:, None, None]
    X1 = np.zeros((P, 4, 2), complex); X2 = np.zeros((P, 4, 2), complex)
    X1[:, :3, :] = xc[None, :, :, 0]
    X2[:, :3, :] = xc[None, :, :, 1]
    return X, X1, X2


def energy(p, lam, grad=True):
    X, X1, X2 = fields(p)
    H = comp(X)
    HH = H @ np.conj(np.transpose(H, (0, 2, 1)))
    v = 2 * C4 * np.einsum('pij,pji->p', HH, HH).real - 2 * C2 * np.einsum('pij,pij->p', H, np.conj(H)).real
    H1 = bil(X, X1); H2 = bil(X, X2)
    R = Z1[:, None, None] * H1 + Z2[:, None, None] * H2
    e = 2 * (np.sum(np.abs(H1) ** 2, axis=(1, 2)) + np.sum(np.abs(H2) ** 2, axis=(1, 2))) - np.sum(np.abs(R) ** 2, axis=(1, 2))
    E = np.sum(WQ * (v + lam / 3 * e))
    if not grad:
        return E
    GV = 4 * C4 * HH @ H - 2 * C2 * H
    G1 = 2 * H1 - np.conj(Z1)[:, None, None] * R
    G2 = 2 * H2 - np.conj(Z2)[:, None, None] * R
    Xb, X1b, X2b = np.conj(X), np.conj(X1), np.conj(X2)
    dX = Phi(GV, Xb) + lam / 3 * (Phi(G1, X1b) + Phi(G2, X2b))      # d density / d Xbar  (P,4,2)
    dX1 = lam / 3 * Phi(G1, Xb)
    dX2 = lam / 3 * Phi(G2, Xb)
    g0 = np.einsum('p,pc->c', WQ, dX[:, 3, :])                          # d E / d x0bar
    gc = np.zeros((3, 2, 2), complex)
    gc[:, :, 0] = np.einsum('p,pjc->jc', WQ * np.conj(Z1), dX[:, :3, :]) + np.einsum('p,pjc->jc', WQ, dX1[:, :3, :])
    gc[:, :, 1] = np.einsum('p,pjc->jc', WQ * np.conj(Z2), dX[:, :3, :]) + np.einsum('p,pjc->jc', WQ, dX2[:, :3, :])
    gcx = np.concatenate([g0, gc.ravel()])
    gr = np.zeros(28)
    gr[0::2] = 2 * gcx.real
    gr[1::2] = 2 * gcx.imag
    return E, gr


if __name__ == '__main__':
    rng = np.random.default_rng(1)
    lam = 2.0408163265306123 * 2 * C2
    p = rng.normal(size=28) * 0.7
    E, g = energy(p, lam)
    h = 1e-6
    gn = np.array([(energy(p + h * np.eye(28)[k], lam, False) - energy(p - h * np.eye(28)[k], lam, False)) / (2 * h) for k in range(28)])
    print('grad check max rel', np.max(np.abs(g - gn)) / np.max(np.abs(gn)))
    r = (C2 / (2 * C4)) ** 0.25
    pSM = np.zeros(28); pSM[0] = r
    print('E_SM', energy(pSM, lam, False), 'expected', -C2 ** 2 / (2 * C4))
    # KK quadratic check: shape fluctuation along e_j (x) e_1 with z1: E - E_SM ~ (1/2) eps^2 (lambda - 2c2) G(v,v)<|z1|^2>
    for sig in (0.5, 0.9, 1.0, 1.1, 2.0408163265306123):
        lam_s = sig * 2 * C2
        best = (np.inf, None)
        t0 = time.time()
        nstart = 40
        for s in range(nstart):
            if s == 0:
                p0 = pSM + 1e-3 * rng.normal(size=28)
            elif s < 10:
                p0 = pSM + 0.3 * rng.normal(size=28)
            else:
                p0 = rng.normal(size=28) * rng.uniform(0.3, 1.5)
            res = minimize(energy, p0, args=(lam_s,), jac=True, method='L-BFGS-B',
                           options=dict(maxiter=5000, ftol=1e-15, gtol=1e-11))
            if res.fun < best[0]:
                best = (res.fun, res.x)
        x0, xc = unpack_params(best[1])
        print('sigma %.4f lambda %.4f: min E found %.10f (E_SM %.10f) ; |twisted| %.3e |x0| %.4f ; %.1f s' % (
            sig, lam_s, best[0], -C2 ** 2 / (2 * C4), np.linalg.norm(xc), np.linalg.norm(x0), time.time() - t0))
