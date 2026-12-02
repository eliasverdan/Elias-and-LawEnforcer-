"""Third batch (orchestrator, 24 Sep 2026): the commutant with n = 2 families.

The proof reviewer derived (not checked) that Theorem 7.1 is family-blind:
for H in Sym^2(C^8 (x) C^n), dim_R C(H) <= 24, with equality iff H = (c (x) r)(c (x) r)^T (x) F, 0 != F in Sym^2(C^n).
A_PS acts trivially on the family index.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

rng = np.random.default_rng(924)
nf = 2

T1 = np.zeros((16, 8))
for I in range(4):
    for a in range(2):
        T1[4 * I + 2 + a, 2 * I + a] = 1.0
T = np.kron(T1, np.eye(nf))                     # (colour x slot) x family  <-  (colour x right) x family

def D_E0(H):                                    # phi = 0; H in Sym^2(C^8 (x) C^nf), index (2I+a)*nf + f
    M = T @ H @ T.T
    Z = np.zeros_like(M)
    return np.block([[Z, M], [M.conj().T, Z]])

def quat(a, b):
    return np.array([[a, -np.conj(b)], [b, np.conj(a)]])

def pi(m, qL, qR):
    slots = np.zeros((4, 4), complex)
    slots[0:2, 0:2] = qL
    slots[2:4, 2:4] = qR
    top = np.kron(np.kron(np.eye(4), slots), np.eye(nf))
    bot = np.kron(np.kron(m, np.eye(4)), np.eye(nf))
    Z = np.zeros_like(top)
    return np.block([[top, Z], [Z, bot]])

basis = []
for r_ in range(4):
    for c_ in range(4):
        for z in (1.0, 1j):
            m = np.zeros((4, 4), complex); m[r_, c_] = z
            basis.append((m, np.zeros((2, 2)), np.zeros((2, 2))))
qs = [quat(1, 0), quat(1j, 0), quat(0, 1), quat(0, 1j)]
basis += [(np.zeros((4, 4)), q, np.zeros((2, 2))) for q in qs]
basis += [(np.zeros((4, 4)), np.zeros((2, 2)), q) for q in qs]

def commutant_dim(H):
    D = D_E0(H)
    cols = []
    for (m, qL, qR) in basis:
        P = pi(m, qL, qR)
        C = D @ P - P @ D
        cols.append(np.concatenate([C.real.ravel(), C.imag.ravel()]))
    s = np.linalg.svd(np.array(cols).T, compute_uv=False)
    return int((s < 1e-9 * max(1.0, s[0])).sum())

def cvec(n):
    return rng.normal(size=n) + 1j * rng.normal(size=n)
def sym(n):
    A = cvec(n * n).reshape(n, n); return A + A.T

c, r = cvec(4), cvec(2)
z = np.kron(c, r)
Zp = np.outer(z, z)
F_inv = sym(nf)
f1 = cvec(nf); F_r1 = np.outer(f1, f1)
e = np.eye(nf)
c2, r2 = cvec(4), cvec(2)
z2 = np.kron(c2, r2)
z_sameC = np.kron(c, r2)                        # same colour line, different weak line
z_ent = cvec(8)

cases = [
    ("product line x F, F invertible", np.kron(Zp, F_inv)),
    ("product line x F, F rank one", np.kron(Zp, F_r1)),
    ("families on different product lines", np.kron(np.outer(z, z), np.outer(e[0], e[0])) + np.kron(np.outer(z2, z2), np.outer(e[1], e[1]))),
    ("same colour, different weak line", np.kron(np.outer(z, z), np.outer(e[0], e[0])) + np.kron(np.outer(z_sameC, z_sameC), np.outer(e[1], e[1]))),
    ("entangled line x F", np.kron(np.outer(z_ent, z_ent), F_inv)),
    ("random H", sym(8 * nf)),
]
for name, H in cases:
    assert np.allclose(H, H.T)
    print(f"n=2 families, {name:40s}: dim_R C(H) = {commutant_dim(H)}")
