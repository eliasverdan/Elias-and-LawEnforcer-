"""
Auditor F, check F1 (correlated fluctuation image), independent of the record's scripts.
Map: P = sum_i a_i (x) b_i^op, normalized (sum a_i b_i = 1) and self-adjoint, acting by
   D_P = sum_{i,j} a_i ahat_j D b_i bhat_j,   ahat = J a J^-1   (RA eq:correlated-map).
Parametrisation: P = sum_k (x_k (x) y_k + y_k^* (x) x_k^*) + (c/2)(x)1 + 1(x)(c/2), c = 1 - sum_k (x_k y_k + h.c.).
Claims tested (RA prop:correlated-image): image = {phi quaternion, H_{Ia,Jb} = X_{Ja} X_{Ib}}, 4+16 = 20 real.
Control: the complex (complexified-algebra) version must give a larger image (quaternion condition lost).
"""
import numpy as np
from numpy.linalg import norm, matrix_rank, svd
import importlib.util, sys, os
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("t", os.path.join(here, "F1_triple.py"))
# re-implement the few helpers rather than importing (F1_triple runs its checks on import)
rng = np.random.default_rng(7)
def quat(a):
    al = a[0] + 1j*a[1]; be = a[2] + 1j*a[3]
    return np.array([[al, be], [-np.conj(be), np.conj(al)]])
def pidx(I, s): return 4*I + s
def J_apply(X):
    n = X.shape[0]//2
    P = np.zeros_like(X)
    P[:n,:n] = np.conj(X[n:,n:]); P[n:,n:] = np.conj(X[:n,:n])
    P[:n,n:] = np.conj(X[n:,:n]); P[n:,:n] = np.conj(X[:n,n:])
    return P
def pi_RS(m, qL, qR):
    q = np.zeros((4,4), dtype=complex); q[:2,:2] = qL; q[2:,2:] = qR
    Z = np.zeros((16,16))
    return np.block([[np.kron(np.eye(4), q), Z],[Z, np.kron(m, np.eye(4))]])
T = np.zeros((16, 8))
for I in range(4):
    for a in range(2):
        T[pidx(I, 2+a), 2*I + a] = 1.0
def D_E(phi, H):
    A = np.kron(np.eye(4), np.block([[np.zeros((2,2)), phi],[phi.conj().T, np.zeros((2,2))]]))
    M = T @ H @ T.T
    return np.block([[A, M],[M.conj().T, np.conj(A)]])
OUT = []
def rep(s): print(s); OUT.append(s)

# algebra elements as triples; real coordinates: m (32), qL (4), qR (4)
def elem(v, complex_alg=False):
    m = (v[:16] + 1j*v[16:32]).reshape(4,4)
    if not complex_alg:
        return (m, quat(v[32:36]), quat(v[36:40]))
    # complexified quaternion blocks: arbitrary complex 2x2 (control)
    qL = (v[32:36] + 1j*v[40:44]).reshape(2,2); qR = (v[36:40] + 1j*v[44:48]).reshape(2,2)
    return (m, qL, qR)
def mul(a, b): return (a[0]@b[0], a[1]@b[1], a[2]@b[2])
def add(a, b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
def scal(s, a): return (s*a[0], s*a[1], s*a[2])
def star(a): return (a[0].conj().T, a[1].conj().T, a[2].conj().T)
ONE = (np.eye(4, dtype=complex), np.eye(2, dtype=complex), np.eye(2, dtype=complex))

def pairs_from_params(p, K, complex_alg=False):
    n = 48 if complex_alg else 40
    pairs = []; S = scal(0, ONE)
    for k in range(K):
        x = elem(p[2*k*n:(2*k+1)*n], complex_alg); y = elem(p[(2*k+1)*n:(2*k+2)*n], complex_alg)
        pairs.append((x, y)); pairs.append((star(y), star(x)))
        S = add(S, add(mul(x, y), mul(star(y), star(x))))
    c = add(ONE, scal(-1, S))
    pairs.append((scal(0.5, c), ONE)); pairs.append((ONE, scal(0.5, c)))
    return pairs

def D_P(pairs, D0):
    A = [pi_RS(*a) for a, b in pairs]; B = [pi_RS(*b) for a, b in pairs]
    Ah = [J_apply(x) for x in A]; Bh = [J_apply(x) for x in B]
    D1 = sum(a @ D0 @ b for a, b in zip(A, B))
    return sum(ah @ D1 @ bh for ah, bh in zip(Ah, Bh))

sD, sM = 0.8, 1.3
e_nu = np.zeros(8); e_nu[6] = 1.0
D0 = D_E(sD*np.eye(2), sM*np.outer(e_nu, e_nu).astype(complex))

def fields(D):
    A = D[:16,:16]; M = D[:16,16:]
    phi = A[pidx(3,0):pidx(3,0)+2, pidx(3,2):pidx(3,2)+2]   # lepton colour block, L->R
    H = T.T @ M @ T
    # residual: D minus the RS embedding of (phi, H)
    resid = norm(D - D_E(phi, H))
    return phi, H, resid

def reshuffle(H):
    R = np.zeros_like(H)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    R[2*I+a, 2*J+b] = H[2*J+a, 2*I+b]
    return R

# 1) structure of random image points
K = 3
ok_struct = True; maxres = 0; maxq = 0; maxr1 = 0
for trial in range(20):
    p = rng.normal(size=2*40*K)*0.6
    Dp = D_P(pairs_from_params(p, K), D0)
    phi, H, resid = fields(Dp)
    q = phi[0,0]*np.array([[1,0],[0,0]])  # quaternion test
    qerr = norm(phi - np.array([[phi[0,0], phi[0,1]],[-np.conj(phi[0,1]), np.conj(phi[0,0])]]))
    sv = svd(reshuffle(H), compute_uv=False)
    r1 = sv[1]/max(sv[0], 1e-30)
    maxres = max(maxres, resid/norm(Dp)); maxq = max(maxq, qerr/max(norm(phi),1e-30)); maxr1 = max(maxr1, r1)
    ok_struct &= norm(Dp - Dp.conj().T) < 1e-9*norm(Dp)
rep(f"image points: max rel residual outside (phi,H)-embedding = {maxres:.2e}; max rel quaternion defect = {maxq:.2e}; "
    f"max sv2/sv1 of reshuffled H = {maxr1:.2e}; self-adjoint: {ok_struct}")
okA = maxres < 1e-9 and maxq < 1e-9 and maxr1 < 1e-9 and ok_struct
rep(f"[{'PASS' if okA else 'FAIL'}] every sampled image point is (quaternion phi, H = H(X) with rank-<=1 reshuffle)")

# 2) Jacobian rank (dimension of the image near generic points)
def jac_rank(p, K, complex_alg=False, h=1e-6):
    f0 = D_P(pairs_from_params(p, K, complex_alg), D0)
    cols = []
    for i in range(len(p)):
        e = np.zeros(len(p)); e[i] = h
        d = (D_P(pairs_from_params(p+e, K, complex_alg), D0) - D_P(pairs_from_params(p-e, K, complex_alg), D0))/(2*h)
        cols.append(np.concatenate([d.real.ravel(), d.imag.ravel()]))
    Jm = np.array(cols).T
    sv = svd(Jm, compute_uv=False)
    return sv
for K in (1, 2, 3):
    p = rng.normal(size=2*40*K)*0.6
    sv = jac_rank(p, K)
    r = int(np.sum(sv > 1e-6*sv[0]))
    rep(f"K={K}: real Jacobian rank = {r}  (singular values around the gap: {sv[max(r-2,0):r+2]})")
p = rng.normal(size=2*48*2)*0.6
sv = jac_rank(p, 2, complex_alg=True)
rc = int(np.sum(sv > 1e-6*sv[0]))
rep(f"control (complexified quaternion blocks, K=2): Jacobian rank = {rc} (must exceed 20)")
# 3) image at the identity tensor P = 1 (x) 1 : tangent rank there
rep("Record claim: 20 real coordinates (4 quaternion + 16 for X).")
with open(os.path.join(here, "F1b_image_output.txt"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
