"""Test LSB, stage 0. See ../BRIEF_LSB.txt (frozen before this was run)."""
import numpy as np

rng = np.random.default_rng(2026111604)
s1 = np.array([[0, 1], [1, 0]], complex) / 2
s2 = np.array([[0, -1j], [1j, 0]], complex) / 2
s3 = np.array([[1, 0], [0, -1]], complex) / 2
T = [np.kron(np.eye(4), s) for s in (s1, s2, s3)]            # on C^8 = C^4 x C^2

# basis of Sym^2(C^8) (36 complex dimensions), orthonormal for <H,K> = tr(H^dagger K)
BAS = []
for i in range(8):
    for j in range(i, 8):
        m = np.zeros((8, 8), complex)
        if i == j:
            m[i, i] = 1
        else:
            m[i, j] = m[j, i] = 1 / np.sqrt(2)
        BAS.append(m)


def t(i, H):
    return T[i] @ H + H @ T[i].T


def M2(ginv):
    """Matrix of sum_ij g^{ij} t_i^dagger t_j on Sym^2(C^8) (t_i Hermitian for the trace inner product)."""
    n = len(BAS)
    M = np.zeros((n, n), complex)
    imgs = [[t(i, B) for B in BAS] for i in range(3)]
    for i in range(3):
        for j in range(3):
            if ginv[i, j] == 0:
                continue
            M += ginv[i, j] * np.array([[np.vdot(imgs[i][a], imgs[j][b]) for b in range(n)] for a in range(n)])
    return M


def coords(H):
    return np.array([np.vdot(B, H) for B in BAS])


def E(H, M):
    v = coords(H)
    return float(np.real(np.vdot(v, M @ v) / np.vdot(v, v)))


c = np.zeros(4, complex); c[3] = 1
c2 = np.zeros(4, complex); c2[0] = 1
up, dn = np.array([1, 0], complex), np.array([0, 1], complex)
xp = (up + dn) / np.sqrt(2)                                   # up along axis 1
z = np.kron(c, up)
CONF = {
    "D5 along n": np.outer(z, z),
    "D5 along a transverse axis": np.outer(np.kron(c, xp), np.kron(c, xp)),
    "S-invertible decuplet (T_n = 0)": np.kron(np.outer(c, c), np.outer(up, dn) + np.outer(dn, up)),
    "E (entangled rank one)": (lambda w: np.outer(w, w))((np.kron(c, up) + np.kron(c2, dn)) / np.sqrt(2)),
    "sextet": np.kron(np.outer(c, c2) - np.outer(c2, c), np.outer(up, dn) - np.outer(dn, up)),
    "identity 1_8": np.eye(8, dtype=complex),
}
# projector onto the sextet (antisymmetric in colour, antisymmetric in isospin)
def sextet_fraction(H):
    Ht = H.reshape(4, 2, 4, 2)
    P = (Ht - Ht.transpose(2, 1, 0, 3) - Ht.transpose(0, 3, 2, 1) + Ht.transpose(2, 3, 0, 1)) / 4
    return float(np.linalg.norm(P) ** 2 / np.linalg.norm(H) ** 2)


print("Sextet fraction of the named configurations:",
      {k: round(sextet_fraction(v), 3) for k, v in CONF.items()})
print()
for label, ginv in [("b/a = 1/100", np.diag([1, 1, .01])), ("b/a = 1/4", np.diag([1, 1, .25])),
                    ("b/a = 1 (isotropic)", np.diag([1, 1, 1.])), ("b/a = 4", np.diag([1, 1, 4.])),
                    ("b/a = 100", np.diag([1, 1, 100.])), ("generic diag(1, 0.6, 0.1)", np.diag([1, .6, .1]))]:
    M = M2(ginv)
    assert np.allclose(M, M.conj().T)
    w, V = np.linalg.eigh(M)
    vals, counts = np.unique(np.round(w, 8), return_counts=True)
    print(f"{label}: spectrum (value x multiplicity): " + ", ".join(f"{v:.4g} x {n}" for v, n in zip(vals, counts)))
    print("    " + "; ".join(f"{k}: {E(H, M):.4g}" for k, H in CONF.items()))
    # global minimiser
    low = V[:, np.isclose(w, w[0])]
    Hs = [sum(low[k, m] * BAS[k] for k in range(len(BAS))) for m in range(low.shape[1])]
    print(f"    lowest eigenspace: dimension {low.shape[1]}, sextet fraction of its members "
          f"{min(sextet_fraction(H) for H in Hs):.3f} to {max(sextet_fraction(H) for H in Hs):.3f}")
    # decuplet alone: restrict to sextet-free subspace
    sf = np.array([sextet_fraction(B) for B in BAS])
    Pm = np.zeros((36, 36), complex)
    for a, B in enumerate(BAS):
        Bt = B.reshape(4, 2, 4, 2)
        P6 = (Bt - Bt.transpose(2, 1, 0, 3) - Bt.transpose(0, 3, 2, 1) + Bt.transpose(2, 3, 0, 1)) / 4
        Pm[:, a] = coords(B - P6.reshape(8, 8))
    wd, Vd = np.linalg.eigh(Pm.conj().T @ M @ Pm + 1e6 * (np.eye(36) - Pm.conj().T @ Pm))
    lowd = Vd[:, np.isclose(wd, wd[0])]
    ranks = []
    for _ in range(200):
        co = rng.normal(size=lowd.shape[1]) + 1j * rng.normal(size=lowd.shape[1])
        H = sum((lowd @ co)[k] * BAS[k] for k in range(36))
        Hs_ = H.reshape(4, 2, 4, 2)
        ranks.append(np.linalg.matrix_rank(H, tol=1e-8 * np.linalg.norm(H)))
    print(f"    decuplet alone: lowest value {wd[0]:.4g}, eigenspace dimension {lowd.shape[1]}, "
          f"rank of random members {min(ranks)} to {max(ranks)}; D5 along n in it: "
          f"{bool(np.isclose(E(CONF['D5 along n'], M), wd[0]))}")
