"""Common finite-geometry machinery for the E (equivalence) lens, stage 4.
Definitions copied from stage3/referee/r4_order_one.py (CCvS Pati-Salam finite triple, one family) and
stage3/o1_orbits.py (Lie actions on the arenas), generalised to a colour-dependent Dirac block.

Conventions (as r4):
  H_F = particle(16) + antiparticle(16); particle index 4*colour + weak, weak slots (L1, L2, R1, R2); colour 3 = lepton.
  a = (qR, qL, m) in H_R + H_L + M_4(C): pi(a) = [1_4 (x) diag(qL, qR)] on particles, [m (x) 1_4] on antiparticles.
  J = swap(p <-> a) o K.
  Majorana block: M = T H T^T, H in Sym^2(C^8), C^8 index 2*colour + a (a = 0 up = T3R +1/2, a = 1 down).
  Dirac block: A = TL Phi TR^T + h.c., Phi (8x8): R-part (2i+a) -> L-part (2j+b); colour-universal Phi = 1_4 (x) phi.
  A_SM = C + H + M_3(C): qR = diag(lam, conj lam), qL = q, m = diag(m3, lam).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

def dag(A): return A.conj().T
T = np.zeros((16, 8), complex)
TL = np.zeros((16, 8), complex)
for i in range(4):
    for a in range(2):
        T[4*i+2+a, 2*i+a] = 1
        TL[4*i+a, 2*i+a] = 1
TR = T

def D_full(H=None, Phi=None):
    if H is None: H = np.zeros((8, 8), complex)
    if Phi is None: Phi = np.zeros((8, 8), complex)
    A = TL @ Phi @ TR.T + TR @ dag(Phi) @ TL.T
    M = T @ H @ T.T
    return np.block([[A, M], [dag(M), A.conj()]])

def quat(c):
    s1 = np.array([[0, 1], [1, 0]]); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1])
    return c[0]*np.eye(2) + 1j*(c[1]*s1 + c[2]*s2 + c[3]*s3)

def pi(qR, qL, m):
    Z = np.zeros((16, 16), complex)
    wk = np.block([[qL, np.zeros((2, 2))], [np.zeros((2, 2)), qR]])
    return np.block([[np.kron(np.eye(4), wk), Z], [Z, np.kron(m, np.eye(4))]])

SW = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]]).astype(complex)
def Jc(A): return SW @ A.conj() @ SW

def basis_PS():
    B = []
    for k in range(4):
        c = np.zeros(4); c[k] = 1; B.append(pi(quat(c), np.zeros((2, 2)), np.zeros((4, 4))))
    for k in range(4):
        c = np.zeros(4); c[k] = 1; B.append(pi(np.zeros((2, 2)), quat(c), np.zeros((4, 4))))
    for i in range(4):
        for j in range(4):
            for ph in (1, 1j):
                m = np.zeros((4, 4), complex); m[i, j] = ph; B.append(pi(np.zeros((2, 2)), np.zeros((2, 2)), m))
    return B

def basis_SM():
    B = []
    for ph in (1, 1j):
        m = np.zeros((4, 4), complex); m[3, 3] = ph
        B.append(pi(np.diag([ph, np.conj(ph)]), np.zeros((2, 2)), m))
    for k in range(4):
        c = np.zeros(4); c[k] = 1; B.append(pi(np.zeros((2, 2)), quat(c), np.zeros((4, 4))))
    for i in range(3):
        for j in range(3):
            for ph in (1, 1j):
                m = np.zeros((4, 4), complex); m[i, j] = ph; B.append(pi(np.zeros((2, 2)), np.zeros((2, 2)), m))
    return B

def basis_CF():
    out = []
    for ph in (1, 1j):
        m = np.zeros((4, 4), complex); m[3, 3] = ph
        out.append(pi(np.diag([ph, np.conj(ph)]), np.diag([ph, np.conj(ph)]), m))
    return out

BPS = basis_PS(); BSM = basis_SM(); BCF = basis_CF()

def rvec(C): return np.concatenate([C.real.reshape(-1), C.imag.reshape(-1)])

def commutant_dim(D, basis=None):
    """real dim of {a in span_R(basis) : [D, a] = 0}"""
    if basis is None: basis = BPS
    Mc = np.array([rvec(D @ a - a @ D) for a in basis]).T
    s = np.linalg.svd(Mc, compute_uv=False)
    return int(np.sum(s < 1e-9*max(s.max(), 1)))

def commutant_basis(D, basis=None):
    if basis is None: basis = BPS
    Mc = np.array([rvec(D @ a - a @ D) for a in basis]).T
    U, s, Vt = np.linalg.svd(Mc)
    r = int(np.sum(s > 1e-9*max(s.max(), 1)))
    return Vt[r:].T   # coefficient vectors

def order_one_defect(D, alg=None):
    if alg is None: alg = BSM
    JB = [Jc(b) for b in alg]
    V = 0.0
    for a in alg:
        Ca = D @ a - a @ D
        for jb in JB:
            C = Ca @ jb - jb @ Ca; V += np.linalg.norm(C)**2
    return V

def comp(X):
    """composite cone (crossed): H_(Ia),(Jb) = X_(Ja) X_(Ib)"""
    return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)

# ---- Lie actions (o1 conventions) on C^8 = C^4 (x) C^2_R ----
def gm(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            A = np.zeros((n, n), complex); A[i, j] = A[j, i] = 0.5; out.append(A)
            B = np.zeros((n, n), complex); B[i, j] = -0.5j; B[j, i] = 0.5j; out.append(B)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return out
T4 = gm(4); T2 = gm(2)
GEN8 = [np.kron(Tc, np.eye(2)) for Tc in T4] + [np.kron(np.eye(4), t) for t in T2]   # su(4)+su(2)_R on C^8 (hermitian)

IU = np.triu_indices(8)
WT = np.where(IU[0] == IU[1], 1.0, np.sqrt(2.0))
def rH(H):
    u = H[IU]*WT; return np.concatenate([u.real, u.imag])
def cH(v):
    u = (v[:36] + 1j*v[36:])/WT
    H = np.zeros((8, 8), complex); H[IU] = u; H = H + H.T - np.diag(np.diag(H)); return H

def lie_stab_H(H, gens=None):
    """Lie stabiliser of the vector H in Sym^2(C^8) under span_R(-i gens): returns (dim, coefficient basis)"""
    if gens is None: gens = GEN8
    M = np.array([rH(-1j*(G @ H + H @ G.T)) for G in gens]).T
    U, s, Vt = np.linalg.svd(M)
    r = int(np.sum(s > 1e-9*max(1, s.max())))
    return len(gens) - r, Vt[r:].T

# charges on C^8 (index 2*colour + a): B-L = 1/3 quarks, -1 lepton; T3R = +1/2 up, -1/2 down
BL8 = np.array([1/3]*6 + [-1, -1]); T3R8 = np.array([0.5, -0.5]*4)
Y8 = T3R8 + BL8/2
NAMES8 = [f'{"q%d" % (i+1) if i < 3 else "lep"}/{"up" if a == 0 else "dn"}' for i in range(4) for a in range(2)]
def idx(col, a): return 2*col + a
LEP, UP, DN = 3, 0, 1
def e4(i): v = np.zeros(4, complex); v[i] = 1; return v
def f2(a): v = np.zeros(2, complex); v[a] = 1; return v
