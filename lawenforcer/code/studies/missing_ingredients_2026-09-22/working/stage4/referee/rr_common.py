"""R4 referee: independent re-implementation of the one-family Pati-Salam finite triple (CCvS / KO-6).

Deliberately NOT copied from stage3/referee/r4_order_one.py or stage4/e_common.py:
  * ordering is WEAK (x) COLOUR (weak index first), blocks (P_L, P_R, A_L, A_R), 8 each, total 32;
  * weak index w: 0 = up-type (nu, u), 1 = down-type (e, d); colour c: 0,1,2 quarks, 3 = lepton;
    carrier index k = 4*w + c;
  * pi(qL, qR, m) = diag(qL (x) 1_4, qR (x) 1_4, 1_2 (x) m, 1_2 (x) m);
  * J(x_P, x_A) = (conj x_A, conj x_P), so J X J^-1 = S conj(X) S;
  * D(H, Phi): P_L <-Phi- P_R (Phi 8x8), antiparticle block = conj, Majorana H: P_R -> A_R (symmetric).
All dimensions below are REAL dimensions.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from itertools import product

I2, I4, I8 = np.eye(2), np.eye(4), np.eye(8)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1.]).astype(complex)
QB = [I2.astype(complex), 1j*s1, 1j*s2, 1j*s3]          # real basis of the quaternions inside M_2(C)

def dag(X): return X.conj().T
def idx(w, c): return 4*w + c
NU, E_, = idx(0, 3), idx(1, 3)

Z8 = np.zeros((8, 8), complex)
def pi(qL=None, qR=None, m=None):
    qL = np.zeros((2, 2)) if qL is None else qL
    qR = np.zeros((2, 2)) if qR is None else qR
    m = np.zeros((4, 4)) if m is None else m
    out = np.zeros((32, 32), complex)
    out[0:8, 0:8] = np.kron(qL, I4); out[8:16, 8:16] = np.kron(qR, I4)
    out[16:24, 16:24] = np.kron(I2, m); out[24:32, 24:32] = np.kron(I2, m)
    return out

S = np.zeros((32, 32)); S[0:16, 16:32] = np.eye(16); S[16:32, 0:16] = np.eye(16)
def Jconj(X): return S @ X.conj() @ S

def D(H=None, Phi=None):
    H = Z8 if H is None else H; Phi = Z8 if Phi is None else Phi
    DP = np.zeros((16, 16), complex); DP[0:8, 8:16] = Phi; DP[8:16, 0:8] = dag(Phi)
    out = np.zeros((32, 32), complex)
    out[0:16, 0:16] = DP; out[16:32, 16:32] = DP.conj()
    out[24:32, 8:16] = H          # P_R -> A_R
    out[8:16, 24:32] = dag(H)     # A_R -> P_R  (= conj H for symmetric H)
    return out

# ---- real bases of the algebras -------------------------------------------------------------
def basis_PS():
    B = [pi(qL=q) for q in QB] + [pi(qR=q) for q in QB]
    for i, j in product(range(4), range(4)):
        for ph in (1, 1j):
            m = np.zeros((4, 4), complex); m[i, j] = ph; B.append(pi(m=m))
    return B                                                   # 40 real

def basis_SM():
    """A_SM = C + H_L + M_3(C) embedded as qR = diag(l, conj l), m = diag(m3, l)."""
    B = []
    for ph in (1, 1j):
        m = np.zeros((4, 4), complex); m[3, 3] = ph
        B.append(pi(qR=np.diag([ph, np.conj(ph)]), m=m))
    B += [pi(qL=q) for q in QB]
    for i, j in product(range(3), range(3)):
        for ph in (1, 1j):
            m = np.zeros((4, 4), complex); m[i, j] = ph; B.append(pi(m=m))
    return B                                                   # 24 real

def basis_CF():
    """CCM C_F = {(lam, lam, 0)}: qL = qR = diag(lam, conj lam), m = diag(0,0,0,lam)."""
    B = []
    for ph in (1, 1j):
        m = np.zeros((4, 4), complex); m[3, 3] = ph
        d = np.diag([ph, np.conj(ph)])
        B.append(pi(qL=d, qR=d, m=m))
    return B

BPS, BSM, BCF = basis_PS(), basis_SM(), basis_CF()

def rv(X): return np.concatenate([X.real.ravel(), X.imag.ravel()])

def null_dim(Mrows, tol=1e-9):
    s = np.linalg.svd(Mrows, compute_uv=False)
    smax = s[0] if s.size and s[0] > 0 else 1.0
    return int(np.sum(s < tol*max(1.0, smax))) + max(0, Mrows.shape[1] - Mrows.shape[0])

def commutant_dim(Dop, basis=BPS, tol=1e-9):
    cols = np.array([rv(Dop @ b - b @ Dop) for b in basis]).T
    s = np.linalg.svd(cols, compute_uv=False)
    return int(np.sum(s < tol*max(1.0, s[0]))) + max(0, len(basis) - len(s))

# ---- Majorana carrier helpers ------------------------------------------------------------------
def vec(w_vec, c_vec):
    """carrier vector r (x) c with r in C^2_R (weak), c in C^4 (colour)."""
    return np.kron(w_vec, c_vec)
def Zmat(z):  # 2x4 matrix Z[w, c]
    return z.reshape(2, 4)
def sq(z): return np.outer(z, z)

def P6(H):
    """(6,1,1) projector on Sym^2(C^2 (x) C^4): antisymmetric in weak and in colour."""
    Ht = H.reshape(2, 4, 2, 4)
    return ((Ht - Ht.transpose(2, 1, 0, 3))/2).reshape(8, 8)   # antisym in weak <=> antisym in colour for symmetric H

# ---- Lie algebra of PS acting on the carrier (4bar,1,2) ~ C^2_R (x) C^4 ----------------------------
def su(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            X = np.zeros((n, n), complex); X[i, j] = 1; X[j, i] = -1; out.append(X)
            X = np.zeros((n, n), complex); X[i, j] = 1j; X[j, i] = 1j; out.append(X)
    for k in range(n-1):
        X = np.zeros((n, n), complex); X[k, k] = 1j; X[k+1, k+1] = -1j; out.append(X)
    return out
LIE_R = [np.kron(x, I4) for x in su(2)] + [np.kron(I2, x) for x in su(4)]    # su(2)_R + su(4), 18 real
U1F = [1j*I8]                                                            # accidental fermion number

def lie_act(Y, H): return Y @ H + H @ Y.T

def stabiliser(H, gens=LIE_R, tol=1e-9):
    """basis (as coefficient vectors) of {Y in span gens : Y.H = 0}."""
    A = np.array([rv(lie_act(Y, H)) for Y in gens]).T
    u, s, vt = np.linalg.svd(A)
    r = int(np.sum(s > tol*max(1.0, s[0])))
    return vt[r:].T   # columns = coefficient vectors

def sym_basis():
    out = []
    for i in range(8):
        for j in range(i, 8):
            for ph in (1, 1j):
                K = np.zeros((8, 8), complex); K[i, j] += ph; K[j, i] += ph if i != j else 0
                out.append(K)
    return out   # 72 real
SYMB = sym_basis()

def fixed_space(H, gens=LIE_R, extra=(), tol=1e-9):
    """real basis of {K in Sym^2 : Y.K = 0 for all Y in stab(H)} (stab computed in span(gens)+extra)."""
    allg = list(gens) + list(extra)
    C = stabiliser(H, allg, tol)
    Ys = [sum(c[k]*allg[k] for k in range(len(allg))) for c in C.T]
    if not Ys:
        return SYMB
    rows = []
    for K in SYMB:
        rows.append(np.concatenate([rv(lie_act(Y, K)) for Y in Ys]))
    A = np.array(rows).T
    u, s, vt = np.linalg.svd(A)
    r = int(np.sum(s > tol*max(1.0, s[0])))
    coeffs = vt[r:]
    return [sum(c[k]*SYMB[k] for k in range(72)) for c in coeffs]

def rand_unitary(n, rng):
    X = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); q, r = np.linalg.qr(X)
    return q @ np.diag(np.diag(r)/abs(np.diag(r)))
def rand_SU2(rng):
    c = rng.normal(size=4); c /= np.linalg.norm(c); return sum(ci*q for ci, q in zip(c, QB))
