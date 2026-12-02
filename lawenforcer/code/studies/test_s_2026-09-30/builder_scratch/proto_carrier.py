"""Prototype: S0.1 (chat4) in physical and canonical units; S0.2 (W_R mass vs Majorana masses) in the 3-family cone."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

PI = math.pi
II = np.arange(8)


def composite(X):
    H = np.empty((8, 8), complex)
    for i in range(8):
        for j in range(8):
            H[i, j] = X[j // 2, i % 2] * X[i // 2, j % 2]
    return H


def xvec_to_X(x):
    return np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])


NODES = np.cos(np.pi * (np.arange(11) + 0.5) / 11)


def hess(f, q, tau=0.05):
    n = len(q); E_ = np.eye(n)

    def d2(d):
        vals = np.array([f(q + tau * t * d) for t in NODES])
        c = np.polynomial.polynomial.polyfit(NODES, vals, 8)
        return 2 * c[2] / tau ** 2, c[1] / tau
    Q = np.zeros(n); g = np.zeros(n)
    for i in range(n):
        Q[i], g[i] = d2(E_[i])
    Hm = np.diag(Q)
    for i in range(n):
        for j in range(i + 1, n):
            Hm[i, j] = Hm[j, i] = 0.5 * (d2(E_[i] + E_[j])[0] - Q[i] - Q[j])
    return g, Hm


def gen_eig(Hm, G):
    w_, U = np.linalg.eigh(G)
    keep = w_ > 1e-10 * w_.max()
    P = U[:, keep] / np.sqrt(w_[keep])
    return np.sort(np.linalg.eigvalsh(P.T @ Hm @ P))


rng = np.random.default_rng(7)
for trial in range(3):
    f0 = rng.uniform(0.5, 3.0)
    f2L2 = rng.uniform(0.5, 3.0)                     # f2 Lambda^2 in units
    c4 = f0 / (8 * PI ** 2)                          # coefficient of Tr D^4 and of Tr (dD)^2 (a4)
    c2 = f2L2 / (4 * PI ** 2)
    A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    Gf = (A + A.T) / 2 * np.array([1.0, 0.2, 0.03])[:, None] * np.array([1.0, 0.2, 0.03])[None, :]
    a = np.sum(np.abs(Gf) ** 2)
    GG = Gf @ Gf.conj().T
    b = np.trace(GG @ GG).real
    r4 = c2 * a / (2 * c4 * b)
    r = r4 ** 0.25
    Mi = r ** 2 * np.linalg.svd(Gf, compute_uv=False)
    Meff2 = np.sum(Mi ** 4) / np.sum(Mi ** 2)

    # ---- physical Lagrangian: L = c4 G(dq,dq) + c4 TrD^4 - c2 TrD^2 ; M^2 = eig(Hess V, 2 c4 G)
    def Vphys(x):
        H = np.kron(composite(xvec_to_X(x)), Gf)
        HH = H @ H.conj().T
        return c4 * 2 * np.trace(HH @ HH).real - c2 * 2 * np.sum(np.abs(H) ** 2)

    def Gphys(x):
        X = xvec_to_X(x)
        L = []
        for k in range(16):
            e = np.zeros(16); e[k] = 1
            dX = xvec_to_X(e)
            L.append(np.kron(composite(X + dX) - composite(X) - composite(dX), Gf))
        return np.array([[2 * np.real(np.vdot(L[i], L[j])) for j in range(16)] for i in range(16)])
    x0 = np.zeros(16); x0[2 * (2 * 3 + 0)] = r
    g, Hm = hess(Vphys, x0, tau=0.05 * r)
    G = Gphys(x0)
    lam = gen_eig(Hm, 2 * c4 * G)
    neg = lam[lam < -1e-9 * abs(lam).max()]
    print('trial %d: f0 %.3f |grad| %.1e ; physical shape m^2 / M_eff^2 = %s ; radial m^2/M_eff^2 = %.6f' % (
        trial, f0, np.max(np.abs(g)), np.round(neg / Meff2, 8), lam[-1] / Meff2))
    # ---- canonical route: kappa_c^2 = 4 pi^2/(f0 a), lambda = 8 g^2 rho, y = kappa_c sigma(Gf), g^2 = pi^2/(2 f0)
    g2s = PI ** 2 / (2 * f0)
    kc2 = 4 * PI ** 2 / (f0 * a)
    rho = b / a ** 2
    lam_c = 8 * g2s * rho
    y = math.sqrt(kc2) * np.linalg.svd(Gf, compute_uv=False)
    print('    sum y^2 = %.10f vs 8 g^2 = %.10f ; lambda = %.10f vs rho sum y^2 = %.10f' % (np.sum(y ** 2), 8 * g2s, lam_c, rho * np.sum(y ** 2)))
    h = r ** 2 / math.sqrt(kc2)                       # canonical vev of H_c (entry)
    mu2 = 2 * lam_c * h ** 2
    print('    canonical: M_i = y h ? %s ; M_eff^2 = lambda h^2 ? %.3e ; shape = -mu^2 = -2 M_eff^2 ? %.3e' % (
        np.allclose(y * h, np.sort(Mi)[::-1], rtol=1e-12), Meff2 / (lam_c * h * h) - 1, -mu2 / (-2 * Meff2) - 1))
    # ---- S0.2: W_R mass from M^2_ab = 2 c4 g^2 G(delta_a q, delta_b q), SU(2)_R generators T^a = sigma^a/2 on isospin
    X0 = xvec_to_X(x0)
    H0 = composite(X0)
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0, -1.0]).astype(complex)]
    dH = []
    for s_ in sig:
        Tt = np.kron(np.eye(4), s_ / 2)
        dH.append(np.kron(1j * (Tt @ H0 + H0 @ Tt.T), Gf))
    Gab = np.array([[2 * np.real(np.vdot(dH[i], dH[j])) for j in range(3)] for i in range(3)])
    for gR2 in (g2s, 0.29):
        M2 = 2 * c4 * gR2 * Gab
        MWR2 = np.linalg.eigvalsh(M2[:2, :2])[0]
        print('    g_R^2 = %.4f: M_WR^2 (both W+-) %s ; sum M^2/M_WR^2 = %.10f ; 1/(2 c4 g^2) = %.10f' % (
            gR2, np.round(np.linalg.eigvalsh(M2[:2, :2]) / MWR2, 12), np.sum(Mi ** 2) / MWR2, 1 / (2 * c4 * gR2)))
    # leptoquark vev mass vs W_R: generator (E_03 + E_30)/2 on the colour index
    T4 = np.zeros((4, 4), complex); T4[0, 3] = T4[3, 0] = 0.5
    dHq = np.kron(1j * (np.kron(T4, np.eye(2)) @ H0 + H0 @ np.kron(T4, np.eye(2)).T), Gf)
    print('    |delta_LQ H|^2 / |delta_WR H|^2 = %.10f (-> M_LQ,vev = (g4/gR) M_WR)' % (np.sum(np.abs(dHq) ** 2) / np.sum(np.abs(dH[0]) ** 2)))
