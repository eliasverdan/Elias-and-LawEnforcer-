"""Clifford identity for the pure-gauge directions, and the ghost-space reading of the fibre spinor (17 Nov 2026).
Exploratory check, not pre-registered.

V = Sym^2 T* (dim 10), m = diag(-1,1,1,1), G_lam(h,h') = tr(m^-1 h m^-1 h') + lam tr(m^-1 h) tr(m^-1 h').
k.xi := k xi^T + xi k^T (the symbol of the Lie derivative).
Claims checked:
  C1  {gamma(k.xi), gamma(k.zeta)} = 4 m(k,k) m(xi,zeta) for every k, iff lam = -1/2.
  C2  null k: the four Q_mu = gamma(k.e_mu) anticommute and square to zero; joint kernel has dim 2 (1 in S+, 1 in S-);
      Q_0 Q_1 Q_2 Q_3 has rank 2; the ranks of the images of p-fold products follow the exterior algebra.
  C3  helicity (rotation about the axis of k, induced action lifted to the spin group): weights on S+ are
      +-2 (x2... see output), and the joint kernel carries helicity +-1.
  C4  timelike k: N_k has signature (1,3), its complement (5,1).
Run: py -3.11 gs_clifford.py > gs_clifford_output.txt
"""
import itertools
import numpy as np
rng = np.random.default_rng(20261117)
m = np.diag([-1.0, 1, 1, 1]); mi = np.linalg.inv(m)
pairs = [(i, j) for i in range(4) for j in range(i, 4)]

def vec(h):
    return np.array([h[i, j] for (i, j) in pairs])

def mat(v):
    h = np.zeros((4, 4))
    for c, (i, j) in zip(v, pairs):
        h[i, j] = c; h[j, i] = c
    return h

def Gram(lam):
    B = np.zeros((10, 10))
    E = [mat(np.eye(10)[a]) for a in range(10)]
    for a in range(10):
        for b in range(10):
            B[a, b] = np.trace(mi @ E[a] @ mi @ E[b]) + lam * np.trace(mi @ E[a]) * np.trace(mi @ E[b])
    return B

def sym(k, xi):
    return vec(np.outer(k, xi) + np.outer(xi, k))

def gammas(p, q):
    n = p + q; mm = n // 2
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
    I2 = np.eye(2, dtype=complex); G = []
    for kk in range(mm):
        for a in (0, 1):
            mats = [s[2]] * kk + [s[a]] + [I2] * (mm - kk - 1)
            M = mats[0]
            for x in mats[1:]:
                M = np.kron(M, x)
            G.append(M)
    chi = np.eye(2 ** mm, dtype=complex)
    for g in G:
        chi = chi @ g
    for i in range(p, n):
        G[i] = 1j * G[i]
    return G, chi

def clifford(lam):
    """orthonormal frame of (V, G_lam) and the map v -> gamma(v); returns None if G is degenerate"""
    B = Gram(lam)
    w, U = np.linalg.eigh(B)
    if np.min(np.abs(w)) < 1e-9:
        return None
    order = np.argsort(-w); w = w[order]; U = U[:, order]
    p = int((w > 0).sum()); q = 10 - p
    F = U / np.sqrt(np.abs(w))                 # columns: orthonormal frame, first p positive
    g, chi = gammas(p, q)
    comp = lambda v: F.T @ B @ v * np.sign(w)   # components of v in the frame
    gam = lambda v: sum(c * gi for c, gi in zip(comp(v), g))
    return B, (p, q), gam, chi, g, F, np.sign(w)

def rank(M, tol=1e-8):
    return int((np.linalg.svd(M, compute_uv=False) > tol).sum())

def null(M, tol=1e-8):
    u, s, vh = np.linalg.svd(M)
    r = int((s > tol).sum())
    return vh[r:].conj().T

print("C1  {gamma(k.xi), gamma(k.zeta)} = 4 m(k,k) m(xi,zeta), random k, xi, zeta (worst deviation over 20 draws)")
for lam in (-0.5, -1.0, 0.0, -0.3, 1.0):
    c = clifford(lam)
    if c is None:
        print(f"   lam = {lam:5.2f}: form degenerate"); continue
    B, sig, gam, chi, g, F, sg = c
    worst = 0.0
    for _ in range(20):
        k, xi, ze = rng.normal(size=(3, 4))
        A = gam(sym(k, xi)); C = gam(sym(k, ze))
        lhs = A @ C + C @ A
        rhs = 4 * (k @ m @ k) * (xi @ m @ ze) * np.eye(32)
        worst = max(worst, np.abs(lhs - rhs).max())
    print(f"   lam = {lam:5.2f}: signature {sig}, worst deviation {worst:.2e}  {'HOLDS' if worst < 1e-9 else 'fails'}")

B, sig, gam, chi, g, F, sg = clifford(-0.5)
chi = chi / np.sqrt((chi @ chi)[0, 0])
Pp = (np.eye(32) + chi) / 2; Pm = (np.eye(32) - chi) / 2
e = np.eye(4)

print("\nC2  null k = (1,0,0,1): Q_mu = gamma(k.e_mu)")
k = np.array([1.0, 0, 0, 1])
Q = [gam(sym(k, e[mu])) for mu in range(4)]
worst = max(np.abs(Q[a] @ Q[b] + Q[b] @ Q[a]).max() for a in range(4) for b in range(4))
print(f"   max |{{Q_mu, Q_nu}}| = {worst:.2e}")
print(f"   rank of each Q_mu: {[rank(q) for q in Q]}   (16 = half of 32 for a nonzero null vector)")
print(f"   dim span of the four k.e_mu in V: {rank(np.array([sym(k, e[mu]) for mu in range(4)]))}")
K = null(np.vstack(Q))
print(f"   joint kernel: dim {K.shape[1]};  in S+: {rank(Pp @ K)}, in S-: {rank(Pm @ K)}")
for p in range(5):
    ims = []
    for I in itertools.combinations(range(4), p):
        M = np.eye(32, dtype=complex)
        for i in I:
            M = M @ Q[i]
        ims.append(M)
    tot = rank(np.hstack(ims))
    print(f"   p = {p}: dim of the sum of images of p-fold products = {tot}")
print("   (exterior algebra on 4 generators times a 2-dim space: 32, 30, 22, 10, 2)")

# helicity: rotation in the 1-2 plane, induced action on h: (A h) = -(L^T h + h L), L the generator on vectors
L = np.zeros((4, 4)); L[1, 2] = -1; L[2, 1] = 1
A = np.zeros((10, 10))
for a in range(10):
    h = mat(np.eye(10)[a])
    A[:, a] = vec(-(L.T @ h + h @ L))
assert np.abs(A.T @ B + B @ A).max() < 1e-12, "rotation is not G-antisymmetric"
# spin lift: Sig = 1/4 sum_{a,b} G(f_a, A f_b) s_a s_b g_a g_b
Sig = np.zeros((32, 32), complex)
for a in range(10):
    for b in range(10):
        Sig += 0.25 * (F[:, a] @ B @ A @ F[:, b]) * sg[a] * sg[b] * (g[a] @ g[b])
v = rng.normal(size=10)
dev = np.abs(Sig @ gam(v) - gam(v) @ Sig - gam(A @ v)).max()
dev2 = np.abs(Sig @ gam(v) - gam(v) @ Sig + gam(A @ v)).max()
if dev2 < dev:
    Sig = -Sig; dev = dev2
print(f"\nC3  helicity: [Sig, gamma(v)] = gamma(A v), deviation {dev:.2e}")
def weights(P):
    W = null(np.eye(32) - P)                       # basis of the image of the projector
    hl = np.linalg.eigvals(W.conj().T @ (1j * Sig) @ W).real
    vals, cnt = np.unique(np.round(hl, 6), return_counts=True)
    return {float(a): int(b) for a, b in zip(vals, cnt)}
print(f"   helicity weights on S+: {weights(Pp)}")
print(f"   helicity weights on S-: {weights(Pm)}")
print("   (2 x (spin 2 + spin 1) restricted to one axis: -2: 2, -1: 4, 0: 4, 1: 4, 2: 2)")
for name, P in (("S+", Pp), ("S-", Pm)):
    u, s, vh = np.linalg.svd(P @ K)
    Kc = u[:, : int((s > 1e-8).sum())]
    hl = np.linalg.eigvals(Kc.conj().T @ (1j * Sig) @ Kc).real
    print(f"   joint kernel in {name}: helicity {np.round(hl, 6).tolist()}")
# helicity of the gauge directions themselves and of the transverse plane
Nk = np.array([sym(k, e[mu]) for mu in range(4)]).T
perp = null((Nk.T @ B))
print(f"   N_k inside its orthogonal complement: dim N_k^perp = {perp.shape[1]} (6), so N_k^perp / N_k has dim 2")

print("\nC4  timelike k = (1,0,0,0)")
k = np.array([1.0, 0, 0, 0])
Nk = np.array([sym(k, e[mu]) for mu in range(4)]).T
w = np.linalg.eigvalsh(Nk.T @ B @ Nk)
perp = null(Nk.T @ B).real
wp = np.linalg.eigvalsh(perp.T @ B @ perp)
print(f"   signature of N_k: ({int((w > 0).sum())},{int((w < 0).sum())});  of its complement: ({int((wp > 1e-9).sum())},{int((wp < -1e-9).sum())})")
Q = [gam(sym(k, e[mu])) for mu in range(4)]
print(f"   Q_mu^2 / (2 k^2): {[round(float((q @ q)[0, 0].real / (2 * (k @ m @ k))), 6) for q in Q]}  (= m_mumu: -1, 1, 1, 1)")
