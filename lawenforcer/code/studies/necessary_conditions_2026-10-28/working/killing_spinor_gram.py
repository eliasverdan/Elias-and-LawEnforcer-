"""Killing spinors on S^5 x S^3 are pointwise orthonormal (28 Oct 2026).

Uses the record's stereographic formula (RESULTS_2026-09-27_hybrid_kk_finite.md l.38-42):
    psi_s(u; psi0) = (1 + |u|^2)^(-1/2) (1 + s i u.gamma) psi0,
with Hermitian gammas squaring to +1 (C^4 for n = 5, C^2 for n = 3).

Checks:
  G1  Gram matrix psi_s(u; e_a)^dag psi_s(u; e_b) = delta_ab at random points, both signs.
  G2  For Psi = sum_ij c_ij psi5(u; e_i) x psi3(w; f_j), |Psi|^2 is the same constant for a product c (the D5-type,
      Schmidt rank 1) and an entangled c (Schmidt rank 2): a bulk interaction that depends only on |Psi|^2 is blind
      to the orbit (U(8)-invariant on the lowest modes).
  G3  The vector bilinears psi^dag gamma_a psi are NOT constant: Clifford-structured (current-type) bulk terms do see
      the orbit, with a sign set by the bulk coupling.
"""
import numpy as np

rng = np.random.default_rng(20261028)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)
g5 = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sy, I2), np.kron(sz, I2)]  # Cl(5) on C^4
g3 = [sx, sy, sz]                                                                               # Cl(3) on C^2


def check_clifford(gs):
    n = len(gs)
    return max(np.abs(gs[a] @ gs[b] + gs[b] @ gs[a] - 2 * (a == b) * np.eye(gs[0].shape[0])).max()
               for a in range(n) for b in range(n))


def killing(u, gs, s):
    ug = sum(ui * g for ui, g in zip(u, gs))
    return (np.eye(gs[0].shape[0]) + s * 1j * ug) / np.sqrt(1 + u @ u)  # columns = psi_s(u; e_a)


print(f"Clifford residuals: Cl(5) {check_clifford(g5):.1e}, Cl(3) {check_clifford(g3):.1e}")

# G1
worst = 0.0
for s in (+1, -1):
    for _ in range(200):
        for gs, n in ((g5, 5), (g3, 3)):
            u = rng.normal(size=n) * rng.uniform(0.1, 5)
            K = killing(u, gs, s)
            worst = max(worst, np.abs(K.conj().T @ K - np.eye(K.shape[0])).max())
print(f"G1  max |Gram - 1| over 800 points, both spheres, both signs: {worst:.1e}")

# G2
c_prod = np.outer(rng.normal(size=4) + 1j * rng.normal(size=4), rng.normal(size=2) + 1j * rng.normal(size=2))
c_ent = (np.outer([1, 0, 0, 0], [1, 0]) + np.outer([0, 1, 0, 0], [0, 1])).astype(complex)
c_prod /= np.linalg.norm(c_prod)
c_ent /= np.linalg.norm(c_ent)
for name, c in (("product (rank 1)", c_prod), ("entangled (rank 2)", c_ent)):
    vals = []
    for _ in range(400):
        u = rng.normal(size=5) * rng.uniform(0.1, 5)
        w = rng.normal(size=3) * rng.uniform(0.1, 5)
        K5, K3 = killing(u, g5, +1), killing(w, g3, +1)
        Psi = (K5 @ c @ K3.T).reshape(-1)  # sum_ij c_ij psi5_i (x) psi3_j
        vals.append(np.vdot(Psi, Psi).real)
    vals = np.array(vals)
    print(f"G2  {name:20s} |Psi|^2: mean {vals.mean():.12f}, spread {vals.max() - vals.min():.1e}")

# G3
spreads = []
for a in range(5):
    vals = []
    for _ in range(200):
        u = rng.normal(size=5) * rng.uniform(0.1, 5)
        psi = killing(u, g5, +1)[:, 0]
        vals.append(np.vdot(psi, g5[a] @ psi).real)
    spreads.append(max(vals) - min(vals))
print("G3  spread of psi^dag gamma_a psi over S^5 for one Killing spinor, a = 1..5: "
      + ", ".join(f"{x:.2f}" for x in spreads))
