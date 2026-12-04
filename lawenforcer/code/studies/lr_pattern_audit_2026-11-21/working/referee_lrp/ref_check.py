# Referee recomputation for LRP Part B (independent of lrp_fibre_scan.py).
# EXPECTED (written before run):
#  (1) G_lam on Sym^2 for random Lorentzian g (D=3..8): inertia (D(D-1)/2, D) for lam<-1/D, (D(D-1)/2+1, D-1) for lam>-1/D.
#  (2) For random null k (w.r.t. g), N_k = k.xi totally null iff lam = -1/2 (residual ~1e-15), else not.
#  (3) rank of projection of N_k onto ANY G-negative subspace (along its G-orthogonal complement) = D: automatic,
#      since N_k is totally null and meets the positive complement trivially.
#  (4) Tautology check: random (6,4) form, random maximal null 4-plane -> projection onto negative block rank 4.
#  (5) D=5, lam=-0.15: q=4, max null dim 4 exists abstractly, but N_k (dim 5) not null.
#  (6) S8 rival Lambda^2+V_1 with B = (Killing-type split form on Lambda^2) + eta on V_1: signature (6,4).
import numpy as np
rng = np.random.default_rng(7)

def sym_basis(D):
    B = []
    for a in range(D):
        for b in range(a, D):
            E = np.zeros((D, D)); E[a, b] = E[b, a] = 1.0; B.append(E)
    return B

def rand_lor(D):
    A = rng.normal(size=(D, D)) + 3*np.eye(D)
    return A.T @ np.diag([-1.0] + [1.0]*(D-1)) @ A

def null_k(g):
    # lower-index k with g^{-1}(k,k)=0
    gi = np.linalg.inv(g); D = len(g)
    w, U = np.linalg.eigh(gi)
    t = U[:, 0]/np.sqrt(-w[0]); s = U[:, 1:] @ (rng.normal(size=D-1)/np.sqrt(w[1:]))
    s = s/np.sqrt(s @ gi @ s); return t + s

def inertia(M, tol=1e-9):
    w = np.linalg.eigvalsh(M); return int((w > tol).sum()), int((w < -tol).sum())

def check(D, lam, g):
    gi = np.linalg.inv(g); B = sym_basis(D)
    G = np.array([[np.trace(gi@X@gi@Y) + lam*np.trace(gi@X)*np.trace(gi@Y) for Y in B] for X in B])
    p, q = inertia(G)
    k = null_k(g)
    def coords(H): return np.array([H[a, b] for a in range(D) for b in range(a, D)])
    N = np.array([coords(np.outer(k, x) + np.outer(x, k)) for x in np.eye(D)]).T
    res = np.abs(N.T @ G @ N).max() / np.abs(G).max()
    w, U = np.linalg.eigh(G); Vm = U[:, w < -1e-9]; Vp = U[:, w > 1e-9]
    # projection along Vp onto Vm: solve N = Vm a + Vp b
    coef = np.linalg.solve(np.hstack([Vm, Vp]), N)[:Vm.shape[1]] if Vm.shape[1]+Vp.shape[1] == N.shape[0] else None
    rk = np.linalg.matrix_rank(coef, tol=1e-8)
    return (p, q), res, rk

print("(1)-(3),(5): D lam inertia null-res rank(proj N_k -> V_-)   [3 random g, k each]")
for D in range(3, 9):
    for lam in (-0.5, -1.0/D + 0.05, -1.0):
        for trial in range(3):
            inr, res, rk = check(D, lam, rand_lor(D))
            print(D, round(lam, 3), inr, "%.1e" % res, rk)

print("(4) random (6,4) forms, random maximal null 4-planes: projection ranks")
ranks = []
for t in range(200):
    S = rng.normal(size=(10, 10)); S = np.linalg.qr(S)[0]
    d = np.concatenate([rng.uniform(.5, 3, 6), -rng.uniform(.5, 3, 4)])
    G = S @ np.diag(d) @ S.T
    w, U = np.linalg.eigh(G); Vm = U[:, :4]/np.sqrt(-w[:4]); Vp = U[:, 4:]/np.sqrt(w[4:])  # run1 bug: multiplied instead of divided
    O = np.linalg.qr(rng.normal(size=(6, 4)))[0]  # isometric embedding R^4 -> R^6
    N = Vm + Vp @ O  # null 4-plane
    assert np.abs(N.T @ G @ N).max() < 1e-9
    coef = np.linalg.solve(np.hstack([Vm, Vp]), N)[:4]
    ranks.append(np.linalg.matrix_rank(coef))
print("ranks set:", set(ranks))

print("(6) Lambda^2 + V_1: Killing-type form tr(F eta F eta) on Lambda^2 plus eta on V_1")
eta = np.diag([-1., 1, 1, 1]); L2 = []
for a in range(4):
    for b in range(a+1, 4):
        F = np.zeros((4, 4)); F[a, b] = 1; F[b, a] = -1; L2.append(F)
K = np.array([[-np.trace(X@eta@Y@eta) for Y in L2] for X in L2])
print("Lambda^2 inertia", inertia(K), " V_1 inertia", inertia(eta), " total", tuple(np.add(inertia(K), inertia(eta))))
print("so(q) of the negative block, all passing modules (Criterion: signature (6,4)) -> q = 4 -> su2+su2")
