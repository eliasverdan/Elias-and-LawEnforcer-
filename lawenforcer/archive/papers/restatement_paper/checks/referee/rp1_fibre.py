"""rp1: referee checks for Section 2 and Props 3.1, 5.1, 5.3, 5.4 (fibre algebra).

Independent of restatement_checks.py.  Everything is built from scratch.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import itertools

np.set_printoptions(precision=6, suppress=True, linewidth=140)
eta = np.diag([1., -1, -1, -1])
delta = np.eye(4)

# basis of Sym^2(R^4): E_ij = e_i e_j^T + e_j e_i^T (i<j), E_ii = e_i e_i^T
def sym_basis():
    B = []
    for i in range(4):
        for j in range(i, 4):
            E = np.zeros((4, 4))
            if i == j:
                E[i, i] = 1.0
            else:
                E[i, j] = E[j, i] = 1.0
            B.append(E)
    return B
B = sym_basis()
def coords(h):
    return np.array([h[i, j] for i in range(4) for j in range(i, 4)])

def Gform(g, lam):
    gi = np.linalg.inv(g)
    return np.array([[np.trace(gi @ h @ gi @ k) + lam*np.trace(gi @ h)*np.trace(gi @ k) for k in B] for h in B])

def inertia(M, tol=1e-10):
    ev = np.linalg.eigvalsh(M)
    return int((ev > tol).sum()), int((ev < -tol).sum()), int((abs(ev) <= tol).sum())

print("=== Prop 2.3 inertia table (lambda scan) ===")
for lam in (-3, -1, -0.5, -0.3, -0.26, -0.25, -0.24, -0.2, 0.0, 0.5, 3):
    print(f"lambda={lam:+.2f}  Lorentzian {inertia(Gform(eta, lam))}   Euclidean {inertia(Gform(delta, lam))}")

# G(g,g) = 4(1+4 lambda)
for lam in (-0.5, 0.3):
    gi = np.linalg.inv(eta)
    val = np.trace(gi @ eta @ gi @ eta) + lam*np.trace(gi @ eta)**2
    print(f"G_lambda(eta,eta) at lambda={lam}: {val:.6f}  vs 4(1+4lam) = {4*(1+4*lam):.6f}")

# explicit tr(eta h eta h) expansion
rng = np.random.default_rng(1)
h = rng.normal(size=(4, 4)); h = h + h.T
lhs = np.trace(eta @ h @ eta @ h)
rhs = h[0, 0]**2 + sum(h[i, i]**2 for i in (1, 2, 3)) + 2*sum(h[i, j]**2 for i in (1, 2, 3) for j in (1, 2, 3) if i < j) - 2*sum(h[0, i]**2 for i in (1, 2, 3))
print("tr(eta h eta h) expansion residual:", abs(lhs - rhs))

# maximal negative subspace: shifts + eta at lambda=-1/2
lam = -0.5
G = Gform(eta, lam)
shifts = [coords(E) for E in (B[1], B[2], B[3])]   # E_01, E_02, E_03
Vm = np.array(shifts + [coords(eta)]).T
Gm = Vm.T @ G @ Vm
print("Gram of (h01,h02,h03,eta) at lambda=-1/2:\n", Gm)

# observer polarisation V_+ : 5 traceless spatial + lapse-like diag(1,1/3,1/3,1/3)
sp = []
E = np.zeros((4, 4)); E[1, 2] = E[2, 1] = 1; sp.append(E)
E = np.zeros((4, 4)); E[1, 3] = E[3, 1] = 1; sp.append(E)
E = np.zeros((4, 4)); E[2, 3] = E[3, 2] = 1; sp.append(E)
sp.append(np.diag([0, 1., -1, 0])); sp.append(np.diag([0, 1., 1, -2]))
sp.append(np.diag([1, 1/3, 1/3, 1/3]))
Vp = np.array([coords(x) for x in sp]).T
print("V_+ Gram eigenvalues:", np.linalg.eigvalsh(Vp.T @ G @ Vp))
print("V_+ / V_- cross Gram max:", np.abs(Vp.T @ G @ Vm).max())
print("lapse-like mode: G(L,L) =", coords(sp[-1]) @ G @ coords(sp[-1]), "(expect 4/3)")

# ---- Lorentz image rho_V on V : h -> -(X^T h + h X), X in so(1,3)
def lorentz_gens():
    gens = []
    for a in range(4):
        for b in range(a+1, 4):
            M = np.zeros((4, 4)); M[a, b] = 1; M[b, a] = -1
            X = eta @ M          # X^T eta + eta X = 0 ?
            assert np.allclose(X.T @ eta + eta @ X, 0)
            gens.append(X)
    return gens
LG = lorentz_gens()
# matrix of rho_V(X) in basis B (solve coordinates: coords() maps h to its upper-triangular entries,
# and the basis B has E_ij with entries 1 at (i,j) and (j,i) so coords(E_ij) = unit vector) -> OK
def rhoV(X):
    return np.array([coords(-(X.T @ b + b @ X)) for b in B]).T
RL = [rhoV(X) for X in LG]

def null_dim(A, tol=1e-9):
    s = np.linalg.svd(A, compute_uv=False)
    return int((s < tol*max(1, s[0])).sum()) + max(0, A.shape[1]-len(s))

print("\n=== Prop 2.2 uniqueness: invariant symmetric bilinear forms on V ===")
# unknown symmetric 10x10 S: S R + R^T S = 0 for all R
n = 10
idx = [(i, j) for i in range(n) for j in range(i, n)]
def Smat(v):
    S = np.zeros((n, n))
    for c, (i, j) in zip(v, idx):
        S[i, j] += c
        if i != j: S[j, i] += c
    return S
rows = []
for R in RL:
    cols = []
    for k in range(len(idx)):
        v = np.zeros(len(idx)); v[k] = 1
        S = Smat(v)
        cols.append((S @ R + R.T @ S).ravel())
    rows.append(np.array(cols).T)
A = np.vstack(rows)
print("dim of Lorentz-invariant symmetric forms on V:", null_dim(A), "(expect 2)")

print("\n=== Prop 5.1 centraliser of rho_V(so(1,3)) ===")
def centraliser_dim(lam, in_so=True):
    G = Gform(eta, lam)
    rows = []
    # X in gl(V) (100 unknowns): [X, R] = 0, and optionally G X + X^T G = 0
    for R in RL:
        cols = []
        for k in range(n*n):
            X = np.zeros(n*n); X[k] = 1; X = X.reshape(n, n)
            cols.append((X @ R - R @ X).ravel())
        rows.append(np.array(cols).T)
    if in_so:
        cols = []
        for k in range(n*n):
            X = np.zeros(n*n); X[k] = 1; X = X.reshape(n, n)
            cols.append((G @ X + X.T @ G).ravel())
        rows.append(np.array(cols).T)
    return null_dim(np.vstack(rows))
for lam in (-0.5, -0.3, 0.0, 1.0):
    print(f"lambda={lam:+.2f}: dim centraliser in so(V,G) = {centraliser_dim(lam)}, in gl(V) = {centraliser_dim(lam, False)}")
G = Gform(eta, -0.5)
print("Lorentz image is G-skew:", max(np.abs(G @ R + R.T @ G).max() for R in RL) < 1e-12)

print("\n=== Prop 5.3 holonomy of GL(4)/O(1,3) ===")
# p = {eta h}; [p,p] should be so(1,3) (dim 6); [1,p] = 0
P = [eta @ b for b in B]
brk = [X @ Y - Y @ X for X in P for Y in P]
M = np.array([b.ravel() for b in brk])
rk = np.linalg.matrix_rank(M, tol=1e-9)
print("dim [p,p] =", rk, "(expect 6)")
in_so = all(np.allclose(b.T @ eta + eta @ b, 0) for b in brk)
print("[p,p] inside so(1,3):", in_so)
print("[1_4, p] = 0:", all(np.allclose(np.eye(4) @ X - X @ np.eye(4), 0) for X in P))
# curvature R(X,Y)Z = -[[X,Y],Z] ; holonomy algebra = span of ad([X,Y])|_p acting on p ~ V
def adp(Z):   # matrix of W -> [Z, W] on p in basis P (coordinates via eta^{-1} W = h)
    return np.array([coords(np.linalg.inv(eta) @ (Z @ W - W @ Z)) for W in P]).T
hol = np.array([adp(b).ravel() for b in brk])
print("dim holonomy algebra (ad of [p,p] on p):", np.linalg.matrix_rank(hol, tol=1e-9))
# compare with rho_V(so(1,3)) span
both = np.vstack([hol, np.array([R.ravel() for R in RL])])
print("span(hol) == span(rho_V(so(1,3))):", np.linalg.matrix_rank(both, tol=1e-9) == 6)
# conformal direction: curvature with 1_4 vanishes, and holonomy fixes it
c1 = coords(np.linalg.inv(eta) @ np.eye(4))
print("holonomy annihilates the conformal direction:", max(np.abs(adp(b) @ c1).max() for b in brk) < 1e-12)

print("\n=== Prop 3.1 dimensions of maximal compact subalgebras ===")
so = lambda k: k*(k-1)//2
print("so(6)+so(4) =", so(6)+so(4), "; so(7)+so(3) =", so(7)+so(3), "; so(9) =", so(9), "; so(10) =", so(10))

print("\n=== Prop 3.2(i) Killing form of so(6,4) on k and m ===")
etaV = np.diag([1.]*6 + [-1.]*4)
gens = []
for a in range(10):
    for b in range(a+1, 10):
        Mab = np.zeros((10, 10)); Mab[a, b] = 1; Mab[b, a] = -1
        gens.append(etaV @ Mab)
kidx = [i for i, (a, b) in enumerate([(a, b) for a in range(10) for b in range(a+1, 10)]) if (a < 6) == (b < 6)]
midx = [i for i in range(45) if i not in kidx]
# Killing form K(X,Y) = tr(ad X ad Y); for so(n) K = (n-2) tr(XY)
def ad(X):
    Gm = np.array([g.ravel() for g in gens]).T
    return np.linalg.lstsq(Gm, np.array([(X @ g - g @ X).ravel() for g in gens]).T, rcond=None)[0]
ADs = [ad(g) for g in gens]
K = np.array([[np.trace(ADs[i] @ ADs[j]) for j in range(45)] for i in range(45)])
ek = np.linalg.eigvalsh(K[np.ix_(kidx, kidx)]); em = np.linalg.eigvalsh(K[np.ix_(midx, midx)])
print(f"dim k = {len(kidx)}, Killing eigenvalues on k in [{ek.min():.3f},{ek.max():.3f}]")
print(f"dim m = {len(midx)}, Killing eigenvalues on m in [{em.min():.3f},{em.max():.3f}]")
print("k-m cross block max:", np.abs(K[np.ix_(kidx, midx)]).max())

print("\n=== Prop 5.4 parity / time reversal on V ===")
Pm = np.diag([1., -1, -1, -1]); Tm = np.diag([-1., 1, 1, 1])
PV = np.array([coords(Pm @ b @ Pm) for b in B]).T
TV = np.array([coords(Tm @ b @ Tm) for b in B]).T
print("P fixes V_+ :", np.allclose(PV @ Vp, Vp))
PVm = np.linalg.lstsq(Vm, PV @ Vm, rcond=None)[0]
print("P on V_- (basis h01,h02,h03,eta):", np.round(np.diag(PVm), 6), " det =", round(np.linalg.det(PVm), 6))
print("T acts as P on V:", np.allclose(PV, TV), "; PT trivial:", np.allclose(PV @ TV, np.eye(10)))
print("P preserves G_lambda:", np.allclose(PV.T @ G @ PV, G))
