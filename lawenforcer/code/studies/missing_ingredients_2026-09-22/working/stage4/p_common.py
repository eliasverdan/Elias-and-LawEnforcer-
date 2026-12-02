"""Common finite-geometry machinery for stage 4 (principles lens).
Copied (not imported, to avoid re-running) from stage3/referee/r4_order_one.py (CCvS PS finite triple, one family)
and stage3/o1_orbits.py (PS generators on C^8 = C^4 (colour, lepton = 3) x C^2 (SU(2)_R, up = 0), index 2I+a).

H_F = particle(16) + antiparticle(16); index 4*colour + weak, weak slots (L1, L2, R1, R2).
a = (qR, qL, m) in H_R + H_L + M_4(C): pi(a) = [1_4 (x) diag(qL, qR)] on particles, [m (x) 1_4] on antiparticles.
J = swap o K. Majorana block M = T H T^T (particle R slots <- antiparticle R slots), D = [[A, M], [M^dag, A^*]].
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

def dag(A): return A.conj().T
T = np.zeros((16, 8), complex)
for i in range(4):
    for a in range(2):
        T[4*i+2+a, 2*i+a] = 1

def D_of(H, phi=np.zeros((2, 2), complex)):
    h = np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]])
    A = np.kron(np.eye(4), h)
    M = T @ H @ T.T
    return np.block([[A, M], [dag(M), A.conj()]])

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
def quat(c):
    return c[0]*np.eye(2) + 1j*(c[1]*s1 + c[2]*s2 + c[3]*s3)

def pi(qR, qL, m):
    Z = np.zeros((16, 16), complex)
    wk = np.block([[qL, np.zeros((2, 2))], [np.zeros((2, 2)), qR]])
    return np.block([[np.kron(np.eye(4), wk), Z], [Z, np.kron(m, np.eye(4))]])

SW = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]]).astype(complex)
def Jc(A): return SW @ A.conj() @ SW          # J A J^-1 for J = SW o K

# grading, KO-dim 6: particles L +1, R -1; antiparticles opposite (J gamma = - gamma J)
gp = np.kron(np.eye(4), np.diag([1, 1, -1, -1])).astype(complex)
GAMMA = np.block([[gp, np.zeros((16, 16))], [np.zeros((16, 16)), -gp]])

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
BPS = basis_PS()

def comm_basis(D, basis=None, tol=1e-9):
    """real basis (as operators) of {a in span_R(basis) : [D, a] = 0}"""
    basis = BPS if basis is None else basis
    cols = [np.concatenate([(D @ a - a @ D).real.ravel(), (D @ a - a @ D).imag.ravel()]) for a in basis]
    Mc = np.array(cols).T
    U, s, Vt = np.linalg.svd(Mc)
    r = int(np.sum(s > tol*max(s.max(), 1)))
    null = Vt[r:]
    return [sum(v[k]*basis[k] for k in range(len(basis))) for v in null]

def order_one_defect(D, basis):
    """max || [[D, a], J b J^-1] || over a, b in a real basis"""
    JB = [Jc(b) for b in basis]
    mx = 0.0
    for a in basis:
        Ca = D @ a - a @ D
        for jb in JB:
            mx = max(mx, np.linalg.norm(Ca @ jb - jb @ Ca))
    return mx

# ---- Lie generators on C^8 (from o1) ----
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
GEN8 = [np.kron(t, np.eye(2)) for t in T4] + [np.kron(np.eye(4), t) for t in T2]   # su(4)+su(2)_R on C^8 (Hermitian)

def vecZ(Z):
    """4x2 matrix Z (colour x R-weak) -> C^8, index 2I+a"""
    return Z.reshape(8)

def lie_stab_vec(z, gens=GEN8, tol=1e-9):
    """Lie-algebra stabiliser (real dim) of the vector z under g -> gens (anti-Hermitian i*T)"""
    M = np.array([np.concatenate([(t @ z).real, (t @ z).imag]) for t in gens]).T
    s = np.linalg.svd(M, compute_uv=False)
    return len(gens) - int(np.sum(s > tol*max(1, s.max())))

def lie_stab_H(H, gens=GEN8, tol=1e-9):
    """Lie stabiliser of H in Sym^2(C^8) under H -> t H + H t^T"""
    M = np.array([np.concatenate([(t @ H + H @ t.T).real.ravel(), (t @ H + H @ t.T).imag.ravel()]) for t in gens]).T
    U, s, Vt = np.linalg.svd(M)
    r = int(np.sum(s > tol*max(1, s.max())))
    return len(gens) - r, Vt[r:]

e4 = np.eye(4); f2 = np.eye(2)
LEP, UP, DN = 3, 0, 1
