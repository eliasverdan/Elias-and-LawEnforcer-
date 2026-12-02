# Agent G quick checks (14 Nov 2026). C^8 = C^4 (colour 0-2, lepton 3) x C^2_R (0 = up, 1 = down).
# H in Sym^2(C^8) transforms H -> g H g^T; Hermitian generator T acts as T H + H T^T.
import numpy as np
np.set_printoptions(precision=4, suppress=True)

def gellmann(n):
    G = []
    for i in range(n):
        for j in range(i+1, n):
            S = np.zeros((n,n), complex); S[i,j] = S[j,i] = 0.5; G.append(S)
            A = np.zeros((n,n), complex); A[i,j] = -0.5j; A[j,i] = 0.5j; G.append(A)
    for k in range(1, n):
        D = np.zeros((n,n), complex)
        for i in range(k): D[i,i] = 1
        D[k,k] = -k
        D *= 1/np.sqrt(2*k*(k+1)); G.append(D)
    return G  # Tr(Ta Tb) = delta/2

T4 = [np.kron(t, np.eye(2)) for t in gellmann(4)]
TR = [np.kron(np.eye(4), t) for t in gellmann(2)]
idx = lambda c, r: 2*c + r

# basis of Sym^2(C^8): 36 complex
basis = []
for a in range(8):
    for b in range(a, 8):
        E = np.zeros((8,8), complex); E[a,b] = 1; E[b,a] = 1
        basis.append(E / np.linalg.norm(E))
B = np.array([e.flatten() for e in basis]).T  # 64 x 36, orthonormal columns

def act(T, H): return T @ H + H @ T.T
def op(T):  # matrix of the action on Sym^2 in the orthonormal basis
    return np.array([B.conj().T @ act(T, e).flatten() for e in basis]).T

C4 = sum(op(t) @ op(t) for t in T4)
CR = sum(op(t) @ op(t) for t in TR)
print("C4 eigenvalues on Sym^2:", np.unique(np.round(np.linalg.eigvalsh(C4), 6)))
print("CR eigenvalues on Sym^2:", np.unique(np.round(np.linalg.eigvalsh(CR), 6)))
K = C4 - CR
print("Krein-supertrace C4 - CR on Sym^2 (check constancy):", np.unique(np.round(np.linalg.eigvalsh(K), 6)))
print("C4 + CR on Sym^2:", np.unique(np.round(np.linalg.eigvalsh(C4 + CR), 6)))
print("C4 - k*CR, k = 1.5:", np.unique(np.round(np.linalg.eigvalsh(C4 - 1.5*CR), 6)))

def stab_dim(H, gens):
    vecs = []
    for t in gens:
        v = act(1j*t, H).flatten(); vecs.append(np.concatenate([v.real, v.imag]))
    r = np.linalg.matrix_rank(np.array(vecs), tol=1e-9)
    return len(gens) - r

def e(c, r):
    v = np.zeros(8, complex); v[idx(c, r)] = 1; return v

D5 = np.outer(e(3,0), e(3,0))
eps = np.array([[0,1],[-1,0]], complex)
def wedge(i, j):
    A = np.zeros((4,4), complex); A[i,j] = 1; A[j,i] = -1; return A
sext_null = np.kron(wedge(0,1), eps)
sext_real = np.kron(wedge(0,1) + wedge(2,3), eps)
spread_18 = np.eye(8, dtype=complex)                      # 1_4 x 1_2
spread_lep = np.kron(np.diag([0,0,0,1]).astype(complex), np.eye(2))  # leptonic, rank 2 in isospin
v_ent = (e(3,0) + e(2,1))/np.sqrt(2); ent_rank1 = np.outer(v_ent, v_ent)  # entangled rank one
gens = T4 + TR
for name, H in [("D5", D5), ("sextet null", sext_null), ("sextet real/Sp4", sext_real),
                ("spread 1_8", spread_18), ("leptonic triplet-spread", spread_lep), ("entangled rank-1", ent_rank1)]:
    Hn = H / np.linalg.norm(H)
    m4 = sum(abs(np.vdot(Hn, act(t, Hn)))**2 for t in T4)
    mR = sum(abs(np.vdot(Hn, act(t, Hn)))**2 for t in TR)
    sv = np.linalg.svd(Hn, compute_uv=False)
    print(f"{name:26s} stab dim in su4+su2R = {stab_dim(H, gens):2d};  |mu4|^2 = {m4:.4f}, |muR|^2 = {mR:.4f};"
          f"  Tr(HdH)^2/(TrHdH)^2 = {np.sum(sv**4):.4f}")

# SM singlets in (10,1,3)+(6,1,1): vectors annihilated by su(3)_c and by Y = T3R + (B-L)/2
BL = np.kron(np.diag([1/3,1/3,1/3,-1]).astype(complex), np.eye(2))
T3R = np.kron(np.eye(4), np.diag([0.5,-0.5]).astype(complex))
Y = T3R + BL/2
su3 = [np.kron(np.pad(t, ((0,1),(0,1))), np.eye(2)) for t in gellmann(3)]
M = np.vstack([op(t) for t in su3] + [op(Y)])
ns = np.linalg.svd(M)[2][np.sum(np.linalg.svd(M)[1] > 1e-9):]
print("dim of SU(3)xU(1)_Y-invariant subspace of Sym^2(C^8):", ns.shape[0])
for v in ns:
    Hs = sum(c*b for c, b in zip(v, basis)); print("  invariant element support (nonzero entries):", np.argwhere(abs(Hs) > 1e-9).tolist())

# DeWitt metric at lambda: G(h,k) = tr(eta h eta k) + lam tr(eta h) tr(eta k); null 4-plane {l (.) w}
eta = np.diag([-1., 1, 1, 1])
def G(h, k, lam): return np.trace(eta@h@eta@k) + lam*np.trace(eta@h)*np.trace(eta@k)
rng = np.random.default_rng(1)
n = rng.normal(size=3); l = np.concatenate([[np.linalg.norm(n)], n])
for lam in [-0.5, -0.25, -1.0]:
    vals = []
    for _ in range(5):
        w, w2 = rng.normal(size=4), rng.normal(size=4)
        h = np.outer(l, w) + np.outer(w, l); k = np.outer(l, w2) + np.outer(w2, l)
        vals.append(G(h, k, lam))
    print(f"lambda = {lam}: max |G(l.w, l.w')| over samples = {max(abs(np.array(vals))):.3e}")
# signature at lambda = -1/2
Bs = []
for a in range(4):
    for b in range(a, 4):
        E = np.zeros((4,4)); E[a,b] = 1; E[b,a] = 1; Bs.append(E)
Gm = np.array([[G(x, y, -0.5) for y in Bs] for x in Bs])
ev = np.linalg.eigvalsh(Gm); print("DeWitt signature at -1/2: (+,-) =", (ev > 1e-9).sum(), (ev < -1e-9).sum())
