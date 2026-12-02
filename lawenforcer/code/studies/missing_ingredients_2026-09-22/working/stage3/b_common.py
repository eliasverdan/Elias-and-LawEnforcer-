"""Stage 3 / boundary lens: shared finite-space machinery.
Copied (not imported) from stage2/p1_graded.py so that nothing runs on import except definitions.
Conventions: H_F = particle(16) + antiparticle(16); particle = colour(4) x weak(L1 L2 R1 R2);
D_E(phi, H) = [[A, M],[M^dag, A^*]], A = 1_4 (x) [[0,phi],[phi^dag,0]], M = T H T^T (Majorana, R slots only).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

def kron(*a):
    out = np.array([[1.0+0j]])
    for x in a:
        out = np.kron(out, x)
    return out
def dag(A):
    return A.conj().T

T = np.zeros((16, 8), complex)
for i in range(4):
    for a in range(2):
        T[4*i+2+a, 2*i+a] = 1

def composite(X):
    H = np.zeros((8, 8), complex)
    for i in range(4):
        for a in range(2):
            for j in range(4):
                for b in range(2):
                    H[2*i+a, 2*j+b] = X[j, a]*X[i, b]
    return H

def DE(phi, H):
    h = np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]])
    A = kron(np.eye(4), h)
    M = T @ H @ T.T
    return np.block([[A, M], [dag(M), A.conj()]])

def sector_diag(w):
    """w = (w_pL, w_pR, w_aL, w_aR) -> diagonal 32x32"""
    v = np.zeros(32)
    for blk in range(2):
        for i in range(4):
            for wk in range(4):
                s = ('p' if blk == 0 else 'a') + ('L' if wk < 2 else 'R')
                v[blk*16 + 4*i + wk] = w[['pL', 'pR', 'aL', 'aR'].index(s)]
    return np.diag(v).astype(complex)

ONE = sector_diag((1, 1, 1, 1))
GAMMA_F = sector_diag((1, -1, -1, 1))
CHI_P = sector_diag((1, 1, -1, -1))
CHI_M = sector_diag((1, -1, 1, -1))   # reading A's Krein form eta_F = chi_-
PSWAP = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]]).astype(complex)

def JF_conj(Op):
    """J_F Op J_F^{-1} for J_F = PSWAP o complex conjugation"""
    return PSWAP @ Op.conj() @ PSWAP

def split(D, chiF):
    """part of D commuting / anticommuting with chiF"""
    Dc = 0.5*(D + chiF @ D @ chiF)
    Da = 0.5*(D - chiF @ D @ chiF)
    return Dc, Da

def cone_X(x, y):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = y; return X
