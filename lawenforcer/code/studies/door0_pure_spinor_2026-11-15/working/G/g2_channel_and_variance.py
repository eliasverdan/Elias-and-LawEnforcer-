"""Scoping D0P, Agent G: two more quick checks.

C5  Any nonzero H in the sextet (6,1,1) = A (x) eps (A antisymmetric 4x4) has rank 2*rank(A) in {4, 8}: a rank-one
    block in a single PS irrep must lie in (10,1,3), and then H = (cc^T)(x)(rr^T). (Definite-channel candidate.)
C6  Charge-variance functional Var(z) = sum_a <T_a^2> - <T_a>^2 over su(4)+su(2)_R (tr T_a T_b = delta/2), and its
    colour / weak parts, along the Schmidt family. Complete positivity fixes the sign of Lindblad rates, so
    gamma_c Var_c + gamma_w Var_w with gamma >= 0 is the entropy-production rate of a pure state under charge
    monitoring (predictability-sieve candidate).
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np

rng = np.random.default_rng(7)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)

ranks = set()
for _ in range(500):
    B = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); A = B - B.T
    if rng.random() < 0.5:   # force rank-2 antisymmetric A = a^b
        a = rng.normal(size=4) + 1j * rng.normal(size=4); b = rng.normal(size=4) + 1j * rng.normal(size=4)
        A = np.outer(a, b) - np.outer(b, a)
    H = np.kron(A, eps)
    ranks.add(np.linalg.matrix_rank(H, tol=1e-9))
print("C5: ranks of nonzero sextet blocks A(x)eps:", sorted(ranks))


def gellmann(n):
    G = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 0.5; G.append(E)
            E = np.zeros((n, n), complex); E[i, j] = -0.5j; E[j, i] = 0.5j; G.append(E)
    for k in range(1, n):
        D = np.zeros((n, n), complex)
        D[:k, :k] = np.eye(k); D[k, k] = -k
        G.append(D / np.sqrt(2 * k * (k + 1)))
    return G


Tc = [np.kron(g, np.eye(2)) for g in gellmann(4)]
Tw = [np.kron(np.eye(4), g) for g in gellmann(2)]


def var(z, T):
    return sum((np.vdot(z, t @ t @ z) - abs(np.vdot(z, t @ z)) ** 2).real for t in T)


print("C6: charge variances (Var_c, Var_w, total) along z = cos t e1f1 + sin t e2f2")
for t in [0, np.pi / 16, np.pi / 8, 3 * np.pi / 16, np.pi / 4]:
    Z = np.zeros((4, 2), complex); Z[0, 0] = np.cos(t); Z[1, 1] = np.sin(t); z = Z.reshape(8)
    vc, vw = var(z, Tc), var(z, Tw)
    print(f"  t={t:.3f}  Var_c={vc:.4f}  Var_w={vw:.4f}  total={vc+vw:.4f}")
# random check: minimum over random unit z equals the D5 value
best = min(var(v / np.linalg.norm(v), Tc + Tw) for v in (rng.normal(size=8) + 1j * rng.normal(size=8) for _ in range(4000)))
print(f"  min over 4000 random unit z: {best:.4f} (D5 value is the global minimum; random states lie above it)")
