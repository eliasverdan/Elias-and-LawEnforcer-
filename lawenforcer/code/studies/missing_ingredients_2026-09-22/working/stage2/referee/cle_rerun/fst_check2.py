"""Part 2: the (6,4) fibre as graded tensor product S(V+) x S(V-).
Finite algebra A_F = Cl^0(V+) (+) Cl^0(V-), CC representation, order-zero,
gauge Lie algebra, Casimir decomposition of the 16.
"""
import itertools
import numpy as np
from fst_check import kr, I2, s1, s2, s3, close, TOL, real_structures

np.set_printoptions(precision=4, suppress=True, linewidth=140)

# ---- Cl(6,0) on C^8 (positive block V+) ----
g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
assert close(chi6, chi6.conj().T) and close(chi6 @ chi6, np.eye(8))
# ---- Cl(0,4) on C^4 (negative block V-) ----
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
assert close(chi4, chi4.conj().T) and close(chi4 @ chi4, np.eye(4))
I8, I4 = np.eye(8), np.eye(4)

# ---- graded tensor product: Cl(6,4) on C^32 ----
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
eta = [1] * 6 + [-1] * 4
for a in range(10):
    for b in range(10):
        ac = Gam[a] @ Gam[b] + Gam[b] @ Gam[a]
        assert close(ac, (2 * eta[a] * np.eye(32)) if a == b else 0 * ac)
chi_p = np.kron(chi6, I4)        # colour-block chirality: +1 on "4", -1 on "4bar"
chi_m = np.kron(I8, chi4)        # weak-block chirality:   +1 on "2_L", -1 on "2_R"
chi = chi_p @ chi_m              # total fibre chirality gamma_F
prod10 = np.eye(32, dtype=complex)
for g in Gam:
    prod10 = prod10 @ g
assert close(chi, 1j * prod10) or close(chi, -1j * prod10)
P4, P4b = (np.eye(32) + chi_p) / 2, (np.eye(32) - chi_p) / 2
PL, PR = (np.eye(32) + chi_m) / 2, (np.eye(32) - chi_m) / 2
P16, P16b = (np.eye(32) + chi) / 2, (np.eye(32) - chi) / 2

# ---- real structure ----
rs = real_structures(Gam)
T, C = rs[+1]
Cinv = np.linalg.inv(C)
def Jconj(X):            # J X J^-1 for an operator X (J antilinear)
    return C @ np.conj(X) @ Cinv
def Jvec(v):
    return C @ np.conj(v)
assert close(C @ np.conj(C), np.eye(32))          # J^2 = +1
assert close(Jconj(chi), -chi)                    # J anticommutes with gamma_F
print("J built from gammas", T, "; J^2=+1; J gamma_F = -gamma_F J;",
      "J chi_+ J^-1 = -chi_+:", close(Jconj(chi_p), -chi_p),
      "; J chi_- J^-1 = +chi_-:", close(Jconj(chi_m), chi_m))

# ---- even Clifford algebras of the two blocks (real algebras) ----
def even_products(gs):
    out = []
    for r in range(0, len(gs) + 1, 2):
        for S in itertools.combinations(range(len(gs)), r):
            M = np.eye(gs[0].shape[0], dtype=complex)
            for a in S:
                M = M @ gs[a]
            out.append(M)
    return out
E6 = even_products(g6)   # 32 elements: real basis of Cl^0(6,0) = M4(C)
E4 = even_products(g4)   # 8 elements:  real basis of Cl^0(0,4) = H (+) H
def real_dim(mats):
    A = np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats])
    return np.linalg.matrix_rank(A, tol=1e-8)
print("real dim Cl^0(V+) =", real_dim(E6), " (expect 32 = dim_R M4(C));  real dim Cl^0(V-) =", real_dim(E4), " (expect 8 = dim_R H+H)")
# block structure of Cl^0(V+) w.r.t. chi6, of Cl^0(V-) w.r.t. chi4
print("Cl^0(V+) commutes with chi6:", all(close(m @ chi6, chi6 @ m) for m in E6),
      "; Cl^0(V-) commutes with chi4:", all(close(m @ chi4, chi4 @ m) for m in E4))

# ---- CC representation of A_F = Cl^0(V+) (+) Cl^0(V-) ----
def pi_CC(mhat, qhat):
    return P4b @ np.kron(mhat, I4) + P4 @ np.kron(I8, qhat)
def pi_LR(mhat, qhat):   # alternative support assignment: M4 on L, H on R
    return PL @ np.kron(mhat, I4) + PR @ np.kron(I8, qhat)
rng = np.random.default_rng(0)
def rand_elem():
    m = sum(rng.normal() * e for e in E6)
    q = sum(rng.normal() * e for e in E4)
    return m, q
# *-representation of the direct sum
ok_hom = True
for _ in range(5):
    m1, q1 = rand_elem(); m2, q2 = rand_elem()
    ok_hom &= close(pi_CC(m1, q1) @ pi_CC(m2, q2), pi_CC(m1 @ m2, q1 @ q2))
    ok_hom &= close(pi_CC(m1, q1).conj().T, pi_CC(m1.conj().T, q1.conj().T))
print("pi_CC is a *-homomorphism of the direct-sum algebra:", ok_hom)
# order-zero condition [a, b^o] = 0, b^o = J pi(b)^* J^-1 = C pi(b)^T C^-1
def opp(X):
    return C @ X.T @ Cinv
def orderzero(pi, trials=6):
    worst = 0.0
    for _ in range(trials):
        m1, q1 = rand_elem(); m2, q2 = rand_elem()
        A, B = pi(m1, q1), opp(pi(m2, q2))
        worst = max(worst, np.max(np.abs(A @ B - B @ A)) / (np.linalg.norm(A) * np.linalg.norm(B)))
    return worst
print("order-zero residual, CC assignment (M4 on 4bar-sector, H on 4-sector): %.2e" % orderzero(pi_CC))
print("order-zero residual, L/R assignment (M4 on L-sector, H on R-sector): %.2e" % orderzero(pi_LR))
def pi_CCc(mhat, qhat):  # the conjugate CC assignment
    return P4 @ np.kron(mhat, I4) + P4b @ np.kron(I8, qhat)
print("order-zero residual, conjugate CC assignment (M4 on 4-sector, H on 4bar-sector): %.2e" % orderzero(pi_CCc))

# ---- gauge Lie algebra u(A_F): anti-Hermitian part of pi(A_F) ----
basis_AF = [pi_CC(e, np.zeros((4, 4))) for e in E6] + [pi_CC(np.zeros((8, 8)), e) for e in E4]
print("real dim pi(A_F) =", real_dim(basis_AF), "(expect 40)")
# anti-Hermitian elements: solve for real coefficients c with sum c_i (X_i + X_i^dag) = 0
Msym = np.array([np.concatenate([(x + x.conj().T).real.ravel(), (x + x.conj().T).imag.ravel()]) for x in basis_AF]).T
u, s, vt = np.linalg.svd(Msym)
null = vt[np.sum(s > 1e-8):]
print("real dim of anti-Hermitian part u(A_F) =", null.shape[0], "(expect 22 = 16 + 3 + 3; unimodular -> 21)")

# ---- compact generators and Casimirs on S ----
so6 = [0.5 * np.kron(g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]     # 15
M4d = {(a, b): 0.5 * np.kron(I8, g4[a] @ g4[b]) for a in range(4) for b in range(a + 1, 4)}  # 6
def M4(a, b):
    return M4d[(a, b)] if a < b else -M4d[(b, a)]
# split so(4) = su(2)_A (+) su(2)_B via self/anti-self-dual combos
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
suA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
suB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
assert all(close(x @ y, y @ x) for x in suA for y in suB)
assert all(close(x, -x.conj().T) for x in so6 + suA + suB)   # compact = anti-Hermitian
mixed = [np.kron(g6[a], I4) @ np.kron(chi6, g4[b]) for a in range(6) for b in range(4)]
print("mixed bivectors (boosts, m-directions) Hermitian:", all(close(x, x.conj().T) for x in mixed), "; count", len(mixed))
C2_su4 = -0.5 * sum(x @ x for x in so6)
C2_A = -sum(x @ x for x in suA)
C2_B = -sum(x @ x for x in suB)
# which su(2) acts on chi4=+1 ("L")?  check on PL sector
actsA_onL = np.linalg.norm(PL @ C2_A @ PL) > 1e-6
suL, suR = (suA, suB) if actsA_onL else (suB, suA)
C2_L = -sum(x @ x for x in suL); C2_R = -sum(x @ x for x in suR)
def eig_label(P):
    """Casimir eigenvalues on the range of projector P (should be scalars)."""
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    vals = []
    for Cas in (C2_su4, C2_L, C2_R):
        ev = np.linalg.eigvalsh((P @ Cas @ P)[np.ix_(idx, idx)])
        vals.append((round(ev.min(), 4), round(ev.max(), 4)))
    return len(idx), vals
for name, P in [("(chi=+1, 4-sector)", P16 @ P4), ("(chi=+1, 4bar-sector)", P16 @ P4b),
                ("(chi=-1, 4-sector)", P16b @ P4), ("(chi=-1, 4bar-sector)", P16b @ P4b)]:
    print(name, "dim, (C2 su4, C2 L, C2 R) ranges:", eig_label(P))
print("expected: 16 = (4,2,1)+(4bar,1,2): su4 15/8 everywhere; L 3/4 on the 4-sector, R 3/4 on the 4bar-sector")
np.save("fst_state.npy", np.array([0]))  # marker
