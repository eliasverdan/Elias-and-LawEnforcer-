"""Referee C: the Krein determinant identity, own construction (complex determinants, not moduli; random rotated
signature-(8,8) metrics; different sigma convention).  Analytic: det A = det(S x eps) det((Sbar + k^2 h S^-1 h) x eps)
= det(S)^2 det(Sbar + k^2 h S^-1 h)^2 = det(k^2 + S h Sbar h)^2 when h^2 = 1 (det(M x eps) = det(M)^2)."""
import numpy as np
rng = np.random.default_rng(3)
n = 16
eps = np.array([[0, 1], [-1, 0]], complex)
pauli = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
def kappa(k):  # Euclidean k.sigma with kappa kappa^dag = k^2 1, det kappa = k^2
    return k[0] * np.eye(2) + 1j * sum(k[i + 1] * pauli[i] for i in range(3))
for case in ('h = diag(1_8,-1_8)', 'h = O diag O^T (real orthogonal O)', 'h = 1'):
    print(case)
    for trial in range(4):
        if case.startswith('h = diag'): h = np.diag([1.0] * 8 + [-1.0] * 8)
        elif case.startswith('h = O'):
            O = np.linalg.qr(rng.normal(size=(n, n)))[0]; h = O @ np.diag([1.0] * 8 + [-1.0] * 8) @ O.T
        else: h = np.eye(n)
        S = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / 3; S = S + S.T
        Sb = S.conj()
        k = rng.normal(size=4); k2 = k @ k
        Kf = 1j * np.kron(h, kappa(k))
        A = np.block([[np.kron(S, eps), -Kf.T], [Kf, np.kron(Sb, eps)]])
        assert A.shape == (64, 64) and np.allclose(A, -A.T)
        dA = np.linalg.det(A)
        X = S @ h @ Sb @ h
        dX = np.linalg.det(k2 * np.eye(n) + X) ** 2
        dY = np.linalg.det(k2 * np.eye(n) + S @ Sb) ** 2
        print(f"   trial {trial}: |det A / det(k^2+ShSbar h)^2 - 1| = {abs(dA/dX - 1):.1e}   "
              f"(vs S Sbar: |ratio-1| = {abs(dA/dY - 1):.1e})   Grassmann matrix size {A.shape[0]}")
# eigenvalue form: log det(k^2+X) = sum log(k^2 + x_i) -> a single trace Tr F(X); Tr X^2 sign on compact S
h = np.diag([1.0] * 8 + [-1.0] * 8)
neg = 0
for _ in range(1000):
    S = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); S = S + S.T
    X = S @ h @ S.conj() @ h
    neg += np.trace(X @ X).real < 0
print(f"Tr X^2 < 0 in {neg/10:.1f} % of random S (X = S h S^dag h)")
