"""Part 3: finite Dirac operator, inner fluctuations (first and second order),
irrep decomposition of the physical Higgs space, first-order equalizer.
"""
import itertools
import numpy as np
import fst_check2 as F
from fst_check2 import (g6, g4, chi6, chi4, I8, I4, Gam, chi, chi_p, chi_m, P4, P4b, PL, PR, P16, P16b,
                        C, Cinv, Jconj, Jvec, E6, E4, pi_CC, opp, so6, suL, suR, C2_su4, C2_L, C2_R, close, real_dim)

np.set_printoptions(precision=4, suppress=True, linewidth=140)
rng = np.random.default_rng(1)
N = 32

# ---------- finite Dirac operator of Chamseddine-Connes type ----------
# Dirac (Yukawa) block: odd in Cl(V-), even in Cl(V+), colour-diagonal, J-real, Hermitian
y = rng.normal(size=4)
D_dir = sum(1j * y[b] * np.kron(I8, g4[b]) for b in range(4))
# Majorana block on a line l in (4, 2_R): l = e_I (x) e_adot with e_I in the chi6=+1 block, e_adot in chi4=-1 block
def basis_vec(P, k):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    v = np.zeros(P.shape[0], dtype=complex); v[idx[k]] = 1.0
    return v
e4 = [basis_vec((np.eye(8) + chi6) / 2, k) for k in range(4)]       # the "4" inside S(V+)
e2R = [basis_vec((np.eye(4) - chi4) / 2, k) for k in range(2)]      # the "2_R" inside S(V-)
def majorana_on(l, m=1.0):
    Jl = Jvec(l)
    return m * (np.outer(Jl, l.conj()) + np.outer(l, Jl.conj()))
l_segre = np.kron(e4[3], e2R[0])                                   # nu_R direction (I=4, adot=1)
l_rank2 = (np.kron(e4[3], e2R[0]) + np.kron(e4[2], e2R[1])) / np.sqrt(2)
D_maj = majorana_on(l_segre)
D_F = D_dir + D_maj
def props(D, name):
    print(f"{name}: Hermitian {close(D, D.conj().T)}, odd (anticommutes with gamma_F) {close(D @ chi + chi @ D, 0*D)}, "
          f"J-commuting {close(Jconj(D), D)}")
props(D_dir, "D_Dirac"); props(D_maj, "D_Majorana(Segre)"); props(D_F, "D_F")

# ---------- fluctuation spaces ----------
basis_AF = [(e, np.zeros((4, 4))) for e in E6] + [(np.zeros((8, 8)), e) for e in E4]
piA = [pi_CC(m, q) for (m, q) in basis_AF]                      # 40 operators
def span_basis(gen, tol=1e-7, batch=1500):
    """Orthonormal basis (rows, as vecs) of the complex span of a stream of matrices."""
    Q = np.zeros((0, N * N), dtype=complex)
    buf = []
    def flush(Q, buf):
        B = np.array([m.ravel() for m in buf])
        if Q.shape[0]:
            B = B - (B @ Q.conj().T) @ Q
        u, s, vt = np.linalg.svd(B, full_matrices=False)
        k = int(np.sum(s > tol))
        return np.vstack([Q, vt[:k]]) if k else Q
    for m in gen:
        buf.append(m)
        if len(buf) >= batch:
            Q = flush(Q, buf); buf = []
    if buf:
        Q = flush(Q, buf)
    return Q
def to_mats(V):
    return [v.reshape(N, N) for v in V]
A1 = span_basis(a @ (D_F @ b - b @ D_F) for a in piA for b in piA)
print("dim_C Omega^1_D (first-order fluctuations a[D_F,b]) =", A1.shape[0])
A1_dir = span_basis(a @ (D_dir @ b - b @ D_dir) for a in piA for b in piA)
A1_maj = span_basis(a @ (D_maj @ b - b @ D_maj) for a in piA for b in piA)
print("   from Dirac block alone:", A1_dir.shape[0], "; from Majorana block alone:", A1_maj.shape[0])
# second order: ahat [A1, bhat], ahat = J a J^-1
piAhat = [Jconj(a) for a in piA]
A1m = to_mats(A1)
A2 = span_basis(ah @ (X @ bh - bh @ X) for ah in piAhat for X in A1m for bh in piAhat)
print("dim_C second-order space ahat[A1,bhat] =", A2.shape[0])

# ---------- physical (self-adjoint, J-commuting) fluctuations: real subspaces ----------
def real_closure(V):
    """Real span closed under X -> X^dag and X -> J X J^-1, returned as orthonormal real basis of
    self-adjoint J-commuting elements (physical fields)."""
    mats = to_mats(V)
    gens = []
    for X in mats:
        for Y in (X, X.conj().T, Jconj(X), Jconj(X).conj().T):
            gens.append(Y); gens.append(1j * Y)
    # project to self-adjoint and J-commuting: Z = (Y + Y^dag)/2 then (Z + JZJ^-1)/2
    phys = []
    for Y in gens:
        Z = (Y + Y.conj().T) / 2
        Z = (Z + Jconj(Z)) / 2
        phys.append(Z)
    A = np.array([np.concatenate([z.real.ravel(), z.imag.ravel()]) for z in phys])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > 1e-8 * max(1.0, s[0])))
    B = vt[:k]
    return [b[:N * N].reshape(N, N) + 1j * b[N * N:].reshape(N, N) for b in B]
W1 = real_closure(A1)
W2 = real_closure(A2)
print("real dim of physical first-order Higgs space  =", len(W1))
print("real dim of physical second-order Higgs space =", len(W2))

# ---------- irrep decomposition under the gauge algebra ----------
# generators acting on H_F through pi and through the opposite (J) action: X_tot = pi(X) + J pi(X) J^-1
def tot(X):
    return X + Jconj(X)
# gauge generators inside pi(A_F): so(6) part lives in Cl^0(V+) on the 4bar-sector, su(2)s on the 4-sector
gen_su4 = [tot(pi_CC(2 * x[:8, :8] if False else None, None)) if False else None for x in []]  # placeholder
# build directly: pi_CC(m, 0) with m = 1/2 g6a g6b ; pi_CC(0, q) with q = su(2) elements
su4_pi = [tot(pi_CC(0.5 * g6[a] @ g6[b], np.zeros((4, 4)))) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
Mqd = {(a, b): 0.5 * g4[a] @ g4[b] for a in range(4) for b in range(a + 1, 4)}
def Mq(a, b):
    return Mqd[(a, b)] if a < b else -Mqd[(b, a)]
qA = [0.5 * (Mq(j, k) + Mq(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (Mq(j, k) - Mq(0, i)) for (i, j, k) in eps3]
chi4L = (np.eye(4) + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
suL_pi = [tot(pi_CC(np.zeros((8, 8)), q)) for q in qL]
suR_pi = [tot(pi_CC(np.zeros((8, 8)), q)) for q in qR]
u1_pi = tot(pi_CC(chi6 * 1j * 0 + (g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]), np.zeros((4, 4))))  # omega = i on 4bar? (central in Cl^0(V+))
def casimir_on(W, gens, scale):
    """Matrix of -scale * sum ad(X)^2 restricted to the real space W (list of matrices)."""
    k = len(W)
    B = np.array([np.concatenate([w.real.ravel(), w.imag.ravel()]) for w in W])   # k x 2N^2, orthonormal rows
    def ad(X, Wm):
        return X @ Wm - Wm @ X
    Mtot = np.zeros((k, k))
    resid = 0.0
    for X in gens:
        # matrix of ad(X) on W
        img = [ad(X, w) for w in W]
        V = np.array([np.concatenate([v.real.ravel(), v.imag.ravel()]) for v in img])
        coef = V @ B.T                         # k x k: img_i = sum_j coef[i,j] W_j
        resid = max(resid, np.max(np.abs(V - coef @ B)))
        Mtot += -scale * (coef.T @ coef.T)     # ad^2 in the basis (row convention)
    return Mtot, resid
def decompose(W, label):
    if len(W) == 0:
        print(label, ": empty"); return
    C4, r1 = casimir_on(W, su4_pi, 0.5)
    CL, r2 = casimir_on(W, suL_pi, 1.0)
    CR, r3 = casimir_on(W, suR_pi, 1.0)
    Q1, r4 = casimir_on(W, [u1_pi], 1.0)
    print(f"{label}: invariance residuals {max(r1, r2, r3, r4):.1e}")
    # simultaneous diagonalisation via a random combination
    M = C4 + np.pi * CL + np.e * CR + 0.1 * Q1
    ev, vec = np.linalg.eig(M)
    vec = np.real_if_close(vec)
    # group eigenvectors by (C4, CL, CR, Q) values
    labels = {}
    for i in range(len(ev)):
        v = vec[:, i].real; v = v / np.linalg.norm(v)
        key = tuple(round(float(v @ Mx @ v), 3) for Mx in (C4, CL, CR, Q1))
        labels[key] = labels.get(key, 0) + 1
    for key, cnt in sorted(labels.items()):
        print(f"   (C2 su4, C2 L, C2 R, -ad(omega)^2) = {key}  real multiplicity {cnt}")
decompose(W1, "first-order physical Higgs space")
decompose(W2, "second-order physical Higgs space")

# ---------- first-order equalizer for Majorana lines ----------
def equalizer_dim(D):
    """Real dimension of {a in A_F : [[D, pi(a)], b^o] = 0 for all b}."""
    rows = []
    for (m, q) in basis_AF:
        a = pi_CC(m, q)
        Da = D @ a - a @ D
        cols = []
        for b in piA:
            bo = opp(b)
            cols.append((Da @ bo - bo @ Da).ravel())
        rows.append(np.concatenate(cols))
    Mx = np.array(rows).T          # constraints x 40 coefficients (real coefficients)
    Mr = np.vstack([Mx.real, Mx.imag])
    s = np.linalg.svd(Mr, compute_uv=False)
    rank = int(np.sum(s > 1e-8 * max(1.0, s[0])))
    return 40 - rank
print("first-order equalizer real dim, Majorana line Segre (nu_R):", equalizer_dim(majorana_on(l_segre)), " (paper: 24 = dim C+H+M3(C))")
print("first-order equalizer real dim, Majorana line rank 2      :", equalizer_dim(majorana_on(l_rank2)), " (paper: 13)")
print("first-order equalizer real dim, Dirac block only          :", equalizer_dim(D_dir), " (expect 40: Dirac block satisfies order one)")
print("first-order equalizer real dim, full D_F (Dirac + Segre)  :", equalizer_dim(D_F))
