# Round PG screen, quick checks (21 Nov 2026). Run: py -3.11 s_quick_checks.py
# EXPECTATIONS (written before running):
#  C1 (G18/G25): DeWitt G_lambda on Sym^2 R^{1,3} has signature (6,4) for lambda < -1/4, (7,3) for lambda > -1/4,
#     degenerate (6,3,1 null) at lambda = -1/4. Only one critical value.
#  C2 (G18/G25): centraliser of rho(so(1,3)) in the isometry algebra of G_{-1/4} (non-reductive) is abelian, small
#     (expected dim <= 1-2, no compact semisimple part); at lambda=-1/2 it is 0 (T2 check).
#  C3 (G22): an order-3 element of S5 acting on the 16 half-spinor weights of D5: orbits 5 triplets + 1 singlet.
#  C4 (G23): traceless 54 vev diag(2^6,-3^4) has signature (6,4); stabiliser so(6)+so(4) (known).
#  C5 (G21): one-loop SU(4) b0 with 3x16 only ~ 10.7; transmutation scale from M_Pl with g^2 = 0.25 is far below
#     1e13-1e15; and the required g^2 for 1e-4..1e-5 is ~0.6-0.8 -- but measured PS couplings at m_R are perturbative
#     (g4 ~ 0.5-0.6), so m_R is not a strong-coupling scale of PS: the transmutation reading conflicts with R3.
import itertools
import numpy as np

eta = np.diag([-1.0, 1, 1, 1])
# basis of Sym^2 R^4
basis = []
for i in range(4):
    for j in range(i, 4):
        E = np.zeros((4, 4)); E[i, j] = 1; E[j, i] = 1
        if i == j: E[i, i] = 1
        basis.append(E)
B = np.array(basis)
gi = np.linalg.inv(eta)

def G(lam):
    n = len(B); M = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            M[a, b] = np.trace(gi @ B[a] @ gi @ B[b]) + lam * np.trace(gi @ B[a]) * np.trace(gi @ B[b])
    return M

def coords(S):
    return np.array([S[i, j] for i in range(4) for j in range(i, 4)])

def sig(M, tol=1e-9):
    w = np.linalg.eigvalsh(M)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())

print("C1 signatures:")
for lam in [-1.0, -0.5, -0.3, -0.25, -0.2, 0.0, 1.0]:
    print("  lambda", lam, "(+,-,0) =", sig(G(lam)))

# Lorentz generators L with L^T eta + eta L = 0, acting on h by h -> L^T h + h L (metric-type tensor)
gens = []
for a in range(4):
    for b in range(a + 1, 4):
        X = np.zeros((4, 4)); X[a, b] = 1; X[b, a] = -1
        L = X @ eta  # so(1,3) element: L^T eta + eta L = 0 check below
        gens.append(L)
gens = [L for L in gens if np.allclose(L.T @ eta + eta @ L, 0)] or gens
rho = []
for L in gens:
    R = np.array([coords(-(L.T @ S + S @ L)) for S in B]).T  # columns images (coords in non-orthonormal basis)
    rho.append(R)

def centraliser_dim(lam):
    Gm = G(lam); n = Gm.shape[0]
    rows = []
    # unknown X (n x n). isometry: X^T G + G X = 0 ; commute: X R - R X = 0
    I = np.eye(n)
    rows.append(np.kron(I, Gm) @ np.eye(n * n)[:, :] if False else None)
    A = []
    # vec(X^T G + G X): use explicit construction
    for p in range(n * n):
        Xp = np.zeros(n * n); Xp[p] = 1; X = Xp.reshape(n, n)
        col = [ (X.T @ Gm + Gm @ X).ravel() ]
        for R in rho:
            col.append((X @ R - R @ X).ravel())
        A.append(np.concatenate(col))
    A = np.array(A).T
    s = np.linalg.svd(A, compute_uv=False)
    null = int((s < 1e-9).sum()) + (n * n - len(s) if n * n > len(s) else 0)
    # basis of the null space
    u, s2, vt = np.linalg.svd(A)
    ns = vt[len(s2[s2 > 1e-9]):]
    return null, ns

print("Lorentz images rank-check:", len(rho))
for lam in [-0.5, -0.25]:
    d, ns = centraliser_dim(lam)
    print("C2 lambda", lam, "centraliser dim in isometry algebra =", d)
    if d:
        Xs = [v.reshape(10, 10) for v in ns]
        comm = max(np.abs(a @ b - b @ a).max() for a in Xs for b in Xs)
        nil = [np.abs(np.linalg.matrix_power(X, 3)).max() for X in Xs]
        ev = [np.round(np.linalg.eigvals(X), 6) for X in Xs]
        print("   abelian max|[X,Y]| =", comm, " |X^3| =", nil)
        print("   eigenvalues:", ev)

# C3
w = [s for s in itertools.product([0.5, -0.5], repeat=5) if sum(x < 0 for x in s) % 2 == 0]
perm = lambda s: (s[1], s[2], s[0], s[3], s[4])
seen, orbits = set(), []
for s in w:
    if s in seen: continue
    o = [s]; t = perm(s)
    while t != s: o.append(t); t = perm(t)
    seen.update(o); orbits.append(len(o))
print("C3 orbit sizes of a 3-cycle on 16 weights:", sorted(orbits))

# C4
v = np.diag([2.0] * 6 + [-3.0] * 4)
print("C4 54 vev trace =", np.trace(v), "signature", sig(v))

# C5
b4 = 44.0 / 3 - (2.0 / 3) * 0.5 * 12  # (first run used the Dirac 4/3 by mistake, b4=6.67) 12 Weyl 4-plets (3 families: 4,2,1 gives 2; 4bar,1,2 gives 2)
MPl = 2.4e18
for g2 in [0.25, 0.3, 0.4]:
    print("C5 b4 = %.2f g^2 = %.2f Lambda2 = %.2e GeV" % (b4, g2, MPl * np.exp(-8 * np.pi ** 2 / (b4 * g2))))
for target in [1e13, 1e15]:
    g2 = 8 * np.pi ** 2 / (b4 * np.log(MPl / target))
    print("C5 required g^2(M_Pl) for Lambda2 = %.0e: %.3f (g = %.3f)" % (target, g2, np.sqrt(g2)))
# 1/alpha4 running up from m_R with alpha4(m_R) ~ 1/45 (perturbative); g4 never ~ 1 between m_R and M_Pl
a_inv = 45.0
print("C5 1/alpha4 at M_Pl from 1/alpha4(4.5e13)=45:", a_inv + b4 / (2 * np.pi) * np.log(MPl / 4.5e13))
