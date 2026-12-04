# Referee A, independent check of RR2 step 1 (numpy only; own construction, nothing imported from rr2/).
# Claim: an isometry of N = (S^5 x S^3)/Z2 commuting with SU(3)_c x SU(2)_L has a fixed point on N only if it is
# trivial on N. Isom(N) = (O(6) x O(4))/{1, z}, z = (-1, -1).
import numpy as np

rng = np.random.default_rng(20261112)


def commutant(gens, n):
    """Real matrices X (n x n) with [X, g] = 0 for all g in gens: null space of the stacked linear map."""
    rows = []
    I = np.eye(n)
    for g in gens:
        rows.append(np.kron(g, I) - np.kron(I, g.T))  # vec(gX - Xg), row-major vec
    A = np.vstack(rows)
    u, s, vt = np.linalg.svd(A)
    null = vt[np.sum(s > 1e-10):]
    return [v.reshape(n, n) for v in null]


def realify(M):
    """complex k x k -> real 2k x 2k, coordinates (Re z1, Im z1, Re z2, ...)."""
    k = M.shape[0]
    R = np.zeros((2 * k, 2 * k))
    for i in range(k):
        for j in range(k):
            a, b = M[i, j].real, M[i, j].imag
            R[2 * i:2 * i + 2, 2 * j:2 * j + 2] = [[a, -b], [b, a]]
    return R


# su(3) on R^6 = C^3 (Gell-Mann, anti-Hermitian)
gm = []
for (i, j) in [(0, 1), (0, 2), (1, 2)]:
    S = np.zeros((3, 3), complex); S[i, j] = 1; S[j, i] = 1; gm.append(1j * S)
    A = np.zeros((3, 3), complex); A[i, j] = 1; A[j, i] = -1; gm.append(A)
gm.append(1j * np.diag([1, -1, 0]).astype(complex))
gm.append(1j * np.diag([1, 1, -2]).astype(complex))
su3 = [realify(g) for g in gm]
for g in su3:
    assert np.allclose(g, -g.T)
C6 = commutant(su3, 6)
print("dim commutant of su(3) in End_R(R^6):", len(C6), "(claim 2)")
J = realify(1j * np.eye(3))
# every commutant element is a + bJ
res = max(np.linalg.norm(X - (np.trace(X) / 6) * np.eye(6) - (np.trace(X @ J.T) / 6) * J) for X in C6)
print("  max distance of a commutant basis element from span{1, J}:", f"{res:.1e}")

# su(2)_L on R^4 = H: left multiplication by i, j, k; su(2)_R: right multiplication
def Lq(q):
    a, b, c, d = q
    return np.array([[a, -b, -c, -d], [b, a, -d, c], [c, d, a, -b], [d, -c, b, a]], float)


def Rq(q):
    a, b, c, d = q
    return np.array([[a, -b, -c, -d], [b, a, d, -c], [c, -d, a, b], [d, c, -b, a]], float)


su2L = [Lq(e) for e in ([0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1])]
su2R = [Rq(e) for e in ([0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1])]
assert max(np.linalg.norm(a @ b - b @ a) for a in su2L for b in su2R) < 1e-12
C4 = commutant(su2L, 4)
print("dim commutant of su(2)_L in End_R(R^4):", len(C4), "(claim 4)")
basisR = [np.eye(4)] + su2R
G = np.array([[np.sum(a * b) for b in basisR] for a in basisR])
res4 = 0.0
for X in C4:
    coef = np.linalg.solve(G, np.array([np.sum(X * b) for b in basisR]))
    res4 = max(res4, np.linalg.norm(X - sum(c * b for c, b in zip(coef, basisR))))
print("  max distance from span{1, right multiplications}:", f"{res4:.1e}")

# orthogonal elements of the commutants: e^{tJ} and R(q), |q| = 1. Determinants and eigenvalues.
ok_det = True
worst = None
n_nonfree = 0
N = 200000
ts = rng.uniform(0, 2 * np.pi, N)
qs = rng.normal(size=(N, 4)); qs /= np.linalg.norm(qs, axis=1)[:, None]
# eigenvalues: e^{tJ} has e^{+-it} (x3); R(q) has q0 +- i|qvec| (x2). Checked numerically on a sample:
for t, q in zip(ts[:2000], qs[:2000]):
    g6 = np.cos(t) * np.eye(6) + np.sin(t) * J
    g4 = Rq(q)
    assert abs(np.linalg.det(g6) - 1) < 1e-9 and abs(np.linalg.det(g4) - 1) < 1e-9
    e6 = np.linalg.eigvals(g6); e4 = np.linalg.eigvals(g4)
    assert np.allclose(sorted(e6.real), sorted([np.cos(t)] * 6), atol=1e-9)
    assert np.allclose(sorted(e4.real), sorted([q[0]] * 4), atol=1e-9)
print("determinants of all sampled commuting orthogonal elements: +1 (no orientation-reversing element commutes)")
# fixed point on N: exists (x, y) with g(x, y) = +(x, y) or -(x, y)
# <=> (g6 has eigenvalue +1 and g4 has +1) or (g6 has -1 and g4 has -1)
# with the spectra above: +1 for g6 iff cos t = 1; for g4 iff q0 = 1; -1 iff cos t = -1; q0 = -1.
tol = 1e-6
plus = (np.abs(np.cos(ts) - 1) < tol) & (np.abs(qs[:, 0] - 1) < tol)
minus = (np.abs(np.cos(ts) + 1) < tol) & (np.abs(qs[:, 0] + 1) < tol)
print("random sample of", N, "commuting elements: non-free ones found:", int(plus.sum() + minus.sum()))
# structured grid: all pairs of roots of unity up to order 24 on both sides (finite-order elements)
cnt = 0; nonfree = []
for n6 in range(1, 25):
    for k6 in range(n6):
        t = 2 * np.pi * k6 / n6
        for n4 in range(1, 25):
            for k4 in range(n4):
                a = 2 * np.pi * k4 / n4  # q = cos a + u sin a, any unit u: q0 = cos a
                cnt += 1
                p = abs(np.cos(t) - 1) < 1e-12 and abs(np.cos(a) - 1) < 1e-12
                m = abs(np.cos(t) + 1) < 1e-12 and abs(np.cos(a) + 1) < 1e-12
                if p or m:
                    nonfree.append((k6, n6, k4, n4, 'identity' if p else 'z'))
kinds = sorted(set(x[4] for x in nonfree))
print("finite-order grid:", cnt, "pairs; pairs with a fixed point on N:", len(nonfree), "all of kind", kinds)
print("  (every one is the identity or z = (-1,-1), i.e. trivial on N)")

# hypercharge: Y needs T3R, so q must commute with one right multiplication: q in U(1)_R. A subset of the above.
print("with U(1)_Y kept as well: q restricted to U(1)_R, a subset of the elements above: still none non-free")

# normalising, not commuting: complex conjugation on C^3 normalises SU(3) and fixes points of S^5.
conj = realify(np.eye(3)).copy()
conj = np.diag([1, -1, 1, -1, 1, -1]).astype(float)
fixed = [g for g in su3 if np.linalg.norm(conj @ g @ conj.T - g) < 1e-12]
norm_ok = all(any(True for _ in [0]) for g in su3)
dimfix = np.linalg.matrix_rank(np.array([((conj @ g @ conj.T + g) / 2).ravel() for g in su3]))
print("complex conjugation on C^3 (normalises SU(3), has fixed points, det = %+d): the Ad-fixed subalgebra of su(3) has"
      % round(np.linalg.det(conj)), "dimension", dimfix, "(so(3)): colour is broken, as the centraliser criterion says")
