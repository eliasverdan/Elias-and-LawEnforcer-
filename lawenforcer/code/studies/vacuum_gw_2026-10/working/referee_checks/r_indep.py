"""Referee's own one-loop pieces for the GW test (no e2e_common / gw_common loop code is used here).

- Basis: re-derived natural basis of Sym^2(C^8) (i <= j; E_ii/sqrt2 or (E_ij + E_ji)/2, times 1 and i), so that the
  code's coordinates q can be fed in; checked against the record's basis in r3a.
- Vectors: own su(4) and su(2) generators (Gram-Schmidt of seeded random traceless Hermitian matrices, tr T_a T_b = d/2),
  acting on H as X_a = T_a H + H T_a^T with T = t4 x 1_2 (SU(4)) or 1_4 x t2 (SU(2)_R);
  M^2_ab = 2 g_a g_b Re tr(X_a^dag X_b).
- Fermions: 8 Majorana masses^2 = eig(yM^2 H H^dag).
- Bidoublet: tree portal eig(Tr_colour G)/(2b), x4 real d.o.f. (T1); or the 8x8 matrix (1/2) LP.(q x q) (T2).
- H loop: eig of (1/2) L.(q x q) (L is the input tensor; only the spectrum and the CW sums are own code).
- CW (MS-bar, Landau): n x^2 (ln(|x|/mu^2) - C)/64pi^2 with (n, C) = (1, 3/2) real scalar, (3, 5/6) vector, (-2, 3/2) Weyl.
"""
import numpy as np

G_C = 0.53513
B = 1/(8*G_C**2)
YM0 = np.sqrt(8)*G_C
P64 = 64*np.pi**2


def natural_basis():
    out = []
    for i in range(8):
        for j in range(i, 8):
            M = np.zeros((8, 8), complex)
            if i == j:
                M[i, i] = 1/np.sqrt(2)
            else:
                M[i, j] = M[j, i] = 0.5
            out.append(M)
            out.append(1j*M)
    return np.array(out)


BAS = natural_basis()


def H_of(q):
    return np.tensordot(q, BAS, axes=(0, 0))


def herm_basis(n, seed):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n*n - 1:
        X = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        X = (X + X.conj().T)/2
        X -= np.trace(X)/n*np.eye(n)
        for Yb in out:
            X -= 2*np.real(np.trace(Yb @ X))*Yb
        nr = np.sqrt(2*np.real(np.trace(X @ X)))
        if nr > 1e-8:
            out.append(X/nr)
    return out


GEN4 = [np.kron(t, np.eye(2)) for t in herm_basis(4, 1101)]
GEN2 = [np.kron(np.eye(4), t) for t in herm_basis(2, 1102)]


def vec_m2(H, g4, gR):
    X = np.array([T @ H + H @ T.T for T in GEN4 + GEN2]).reshape(18, 64)
    gg = np.array([g4]*15 + [gR]*3)
    M2 = 2*np.outer(gg, gg)*np.real(np.conj(X) @ X.T)
    ev = np.linalg.eigvalsh(M2)
    ev[np.abs(ev) < 1e-13*max(1e-300, np.max(np.abs(ev)))] = 0.0
    return ev


def ferm_m2(H, yM):
    ev = np.linalg.eigvalsh(yM**2*(H @ H.conj().T))
    ev[np.abs(ev) < 1e-13*max(1e-300, np.max(np.abs(ev)))] = 0.0
    return ev


def phi_tree_m2(H):
    G = H @ H.conj().T
    Bc = sum(G[2*c:2*c + 2, 2*c:2*c + 2] for c in range(4))
    return np.repeat(np.linalg.eigvalsh(Bc).real/(2*B), 4)


def phi_run_m2(q, LP):
    return np.linalg.eigvalsh((LP @ np.kron(q, q)).reshape(8, 8)/2)


def h_m2(q, L):
    return np.linalg.eigvalsh((L @ np.kron(q, q)).reshape(72, 72)/2)


def cw(x, mu2, n, C, clip):
    x = np.asarray(x, float)
    if clip:
        x = np.clip(x, 0, None)
    ax = np.abs(x)
    m = ax > 1e-300
    out = np.zeros_like(x)
    out[m] = x[m]**2*(np.log(ax[m]/mu2) - C)
    return n*float(np.sum(out))/P64


def V4(q, L):
    qq = np.kron(q, q)
    return float(qq @ (L @ qq))/24


def veff(q, L, mu2, g4, gR, yM, LP=None, parts=False):
    """V4 + V1 (no wall). LP None: tree portal (T1); else the run portal (T2)."""
    H = H_of(q)
    p = dict(tree=V4(q, L), hloop=cw(h_m2(q, L), mu2, 1.0, 1.5, False), vec=cw(vec_m2(H, g4, gR), mu2, 3.0, 5/6, True),
             ferm=cw(ferm_m2(H, yM), mu2, -2.0, 1.5, True),
             phi=cw(phi_tree_m2(H) if LP is None else phi_run_m2(q, LP), mu2, 1.0, 1.5, False))
    return (sum(p.values()), p) if parts else sum(p.values())


def ray_coeffs(qhat, L, g4, gR, yM, LP=None):
    """Along q = rho qhat every mass^2 is k rho^2: V = rho^4 [Q + Bc ln(rho^2/mu^2) + Dc]. Returns Q, Bc, Dc, parts."""
    H = H_of(qhat)
    sets = [('hloop', h_m2(qhat, L), 1.0, 1.5), ('vec', vec_m2(H, g4, gR), 3.0, 5/6), ('ferm', ferm_m2(H, yM), -2.0, 1.5),
            ('phi', phi_tree_m2(H) if LP is None else phi_run_m2(qhat, LP), 1.0, 1.5)]
    Bc, Dc, parts = 0.0, 0.0, {}
    for name, k, n, C in sets:
        k = np.asarray(k, float)
        km = np.max(np.abs(k)) if k.size else 0.0
        sel = np.abs(k) > 1e-12*max(km, 1e-300)
        b_ = n*float(np.sum(k[sel]**2))/P64
        d_ = n*float(np.sum(k[sel]**2*(np.log(np.abs(k[sel])) - C)))/P64
        parts[name] = dict(B=b_, D=d_, n_massive=int(np.sum(sel)), n_neg=int(np.sum(k[sel] < 0)))
        Bc += b_
        Dc += d_
    return V4(qhat, L), Bc, Dc, parts


def gw_radius(Q, Bc, Dc, mu):
    lr2 = -(Q + Dc)/Bc - 0.5
    return float(mu*np.exp(lr2/2)), lr2
