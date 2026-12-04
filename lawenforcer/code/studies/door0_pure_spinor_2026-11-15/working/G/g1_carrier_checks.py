"""Scoping D0P, Agent G: quick carrier checks (record-blind, minutes, 2 threads).

C1  Cartan/Kostant quadrics on the carrier = sextet of z z^T = 2x2 minors; sextet fraction x^2y^2/(x^2+y^2)^2.
C2  Stabiliser dimensions of z (vector and line) in su(4)+su(2)_R (su(2)_L acts trivially: add 3).
C3  Real SU(2)_R moment map vanishes exactly at E; holomorphic O(4) moment map Z eps Z^T vanishes exactly at D5.
C4  Euclidean Cl(6)xCl(4) model of S: annihilator dim of z along the Schmidt family; ground state of a random
    quadratic Clifford Hamiltonian A in so(6)+so(4) is pure; Fierz test J^2=-1 for the 2-form bilinear.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np

rng = np.random.default_rng(15112026)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)


def schmidt(Z):
    return np.linalg.svd(Z, compute_uv=False)


def sextet_norm2(Z):
    # P6(zz^T)_{(ia),(jb)} = (z_ia z_jb - z_ja z_ib)/2 ; norm^2 = sum over all index values
    M = Z @ eps @ Z.T            # 4x4 antisymmetric, M_ij = z_i1 z_j2 - z_i2 z_j1
    return 0.5 * np.sum(np.abs(M) ** 2)   # each minor appears in 4 entries with weight 1/4 -> sum_{i<j}|M_ij|^2


def family(t):
    """Schmidt family z = cos t e1 f1 + sin t e2 f2 (t=0: D5, t=pi/4: E)."""
    Z = np.zeros((4, 2), dtype=complex)
    Z[0, 0] = np.cos(t); Z[1, 1] = np.sin(t)
    return Z


print("C1: sextet fraction |P6 H|^2/|H|^2 along the Schmidt family (H = zz^T)")
for t in [0, np.pi / 16, np.pi / 8, 3 * np.pi / 16, np.pi / 4]:
    Z = family(t); x, y = schmidt(Z)
    H2 = np.sum(np.abs(np.einsum('ia,jb->iajb', Z, Z)) ** 2)
    print(f"  t={t:.3f} x={x:.3f} y={y:.3f} f6={sextet_norm2(Z)/H2:.4f} analytic={x*x*y*y/(x*x+y*y)**2:.4f}")
bad = 0
for _ in range(2000):
    Z = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    if rng.random() < 0.5:
        Z = np.outer(rng.normal(size=4) + 1j * rng.normal(size=4), rng.normal(size=2) + 1j * rng.normal(size=2))
    s = schmidt(Z); r1 = s[1] / s[0] < 1e-10
    z6 = sextet_norm2(Z) / np.sum(np.abs(Z) ** 2) ** 2 < 1e-20
    bad += (r1 != z6)
print(f"  random test: sextet=0 <=> Schmidt rank one, mismatches = {bad} / 2000")

# ---- C2: stabilisers -------------------------------------------------------------------------------------------
def su_basis(n):
    B = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = 1; E[j, i] = -1; B.append(E)
            E = np.zeros((n, n), complex); E[i, j] = 1j; E[j, i] = 1j; B.append(E)
    for k in range(n - 1):
        E = np.zeros((n, n), complex); E[k, k] = 1j; E[k + 1, k + 1] = -1j; B.append(E)
    return B


gens = [np.kron(X, np.eye(2)) for X in su_basis(4)] + [np.kron(np.eye(4), X) for X in su_basis(2)]


def stab_dims(Z):
    z = Z.reshape(8)
    cols = np.array([g @ z for g in gens]).T                  # 8 x 18 complex
    R = np.vstack([cols.real, cols.imag])                      # real-linear map R^18 -> R^16
    dim_vec = 18 - np.linalg.matrix_rank(R, tol=1e-9)
    Rl = np.vstack([R, ])
    # line: X z in C z  <=> component orthogonal to z vanishes (real-linear)
    P = np.eye(8) - np.outer(z, z.conj()) / np.vdot(z, z)
    colsl = P @ cols
    Rl = np.vstack([colsl.real, colsl.imag])
    dim_line = 18 - np.linalg.matrix_rank(Rl, tol=1e-9)
    return dim_vec, dim_line


print("C2: stabiliser dims in su(4)+su(2)_R of z (vector, line); add 3 for su(2)_L")
for name, t in [("D5", 0.0), ("generic", np.pi / 7), ("E", np.pi / 4)]:
    print(f"  {name:8s}", stab_dims(family(t)))

# ---- C3: moment maps -----------------------------------------------------------------------------------------
print("C3: |traceless rho_weak| (real SU(2)_R moment map) and |Z eps Z^T| (holomorphic O(4) map)")
for name, t in [("D5", 0.0), ("generic", np.pi / 7), ("E", np.pi / 4)]:
    Z = family(t); rw = Z.T @ Z.conj(); rw = rw - np.trace(rw) / 2 * np.eye(2)
    print(f"  {name:8s} mu_R={np.linalg.norm(rw):.4f}  mu_O4={np.linalg.norm(Z @ eps @ Z.T):.4f}")

# ---- C4: Clifford model ------------------------------------------------------------------------------------------
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
I2 = np.eye(2)


def kronlist(ms):
    out = np.array([[1]], complex)
    for m in ms:
        out = np.kron(out, m)
    return out


def cliff(n):  # 2n Euclidean gammas on (C^2)^{(x) n}
    G = []
    for k in range(n):
        G.append(kronlist([s3] * k + [s1] + [I2] * (n - k - 1)))
        G.append(kronlist([s3] * k + [s2] + [I2] * (n - k - 1)))
    chi = kronlist([s3] * n) * (1j) ** 0
    return G, chi


g6, chi6 = cliff(3)   # 8x8, chi6 = +-1 blocks of dim 4
g4, chi4 = cliff(2)   # 4x4, chi4 = +-1 blocks of dim 2
Gam = [np.kron(g, np.eye(4)) for g in g6] + [np.kron(chi6, g) for g in g4]
assert all(np.allclose(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], 2 * (a == b) * np.eye(32)) for a in range(10) for b in range(10))
u = np.linalg.eigh(chi6)[1][:, chi6.diagonal().real > 0] if False else np.eye(8)[:, np.where(chi6.diagonal().real > 0)[0]]
w = np.eye(4)[:, np.where(chi4.diagonal().real < 0)[0]]


def embed(Z):
    return sum(Z[i, a] * np.kron(u[:, i], w[:, a]) for i in range(4) for a in range(2))


def ann_dim(psi):
    M = np.array([G @ psi for G in Gam]).T
    return 10 - np.linalg.matrix_rank(M, tol=1e-9)


print("C4a: dim L_z along the Schmidt family (expect 5 at D5, 1 otherwise)")
print("  ", [ann_dim(embed(family(t))) for t in [0, 0.1, 0.4, np.pi / 4]])


def fierz_J(psi):
    psi = psi / np.linalg.norm(psi)
    W = np.zeros((10, 10))
    for a in range(10):
        for b in range(10):
            if a != b:
                W[a, b] = (1j * np.vdot(psi, Gam[a] @ Gam[b] @ psi)).real
    return W


print("C4b: Fierz test |J^2 + 1| for J_ab = i<psi|G_a G_b|psi> (0 iff J is a complex structure)")
for name, t in [("D5", 0.0), ("generic", np.pi / 7), ("E", np.pi / 4)]:
    J = fierz_J(embed(family(t)))
    print(f"  {name:8s} |J^2+1|={np.linalg.norm(J @ J + np.eye(10)):.4f}  rank J={np.linalg.matrix_rank(J, tol=1e-9)}")

print("C4c: ground states of random quadratic Clifford Hamiltonians H_A=(i/4)A_ab G_a G_b, A in so(6)+so(4)")
for trial in range(5):
    A = np.zeros((10, 10))
    B6 = rng.normal(size=(6, 6)); A[:6, :6] = B6 - B6.T
    B4 = rng.normal(size=(4, 4)); A[6:, 6:] = B4 - B4.T
    HA = sum(0.25j * A[a, b] * Gam[a] @ Gam[b] for a in range(10) for b in range(10))
    ev, V = np.linalg.eigh((HA + HA.conj().T) / 2)
    psi = V[:, 0]
    # restrict to carrier and test Schmidt rank of the carrier-projected lowest state
    P = np.kron(u @ u.conj().T, w @ w.conj().T)
    evc, Vc = np.linalg.eigh(P @ ((HA + HA.conj().T) / 2) @ P + 100 * (np.eye(32) - P))
    zc = Vc[:, 0]
    Zc = np.array([[np.vdot(np.kron(u[:, i], w[:, a]), zc) for a in range(2)] for i in range(4)])
    s = schmidt(Zc)
    print(f"  trial {trial}: gap={ev[1]-ev[0]:.3f} dim L(ground)={ann_dim(psi)}  carrier-ground Schmidt ratio={s[1]/s[0]:.2e}")
