"""Referee check D (13 Nov 2026): independent recomputation of the edge-class signatures of the DeWitt form.

Different route from proto_simplex.py:
  - no inversion of the edge map and no squared-edge coordinates;
  - the "spacelike-edge axes" subspace is built as the null space (SVD) of the timelike-edge constraints
    { h : h(e,e) = 0 for every timelike edge e }, and the reverse for the "timelike-edge axes";
  - the DeWitt form is evaluated by einsum on an orthonormal basis of Sym^2(R^4);
  - exact equilateral CDT simplices (a^2 = 1 spacelike, -alpha timelike) are added, with an alpha scan;
  - a statistical scan over random simplices, keeping only those whose edge types are really (6S,4T) or (4S,6T);
  - the G-orthogonal complement of each class is computed too;
  - an analytic check: on { h = n (x) v + v (x) n }, G(h,h) = 2 n^2 v^2 for lambda = -1/2.
"""
import itertools
from collections import Counter

import numpy as np

eta = np.diag([-1.0, 1.0, 1.0, 1.0])
LAM = -0.5

# orthonormal (Frobenius) basis of Sym^2(R^4)
BASIS = []
for a in range(4):
    for b in range(a, 4):
        h = np.zeros((4, 4))
        if a == b:
            h[a, a] = 1.0
        else:
            h[a, b] = h[b, a] = 1.0 / np.sqrt(2.0)
        BASIS.append(h)
BASIS = np.array(BASIS)  # (10,4,4)


def gram(g, lam=LAM):
    gi = np.linalg.inv(g)
    up = np.einsum("ac,ncd,db->nab", gi, BASIS, gi)  # indices raised
    t1 = np.einsum("nab,mab->nm", up, BASIS)
    tr = np.einsum("ab,nab->n", gi, BASIS)
    return t1 + lam * np.outer(tr, tr)


def sig(M, tol=1e-9):
    e = np.linalg.eigvalsh((M + M.T) / 2)
    return int(np.sum(e > tol)), int(np.sum(e < -tol))


def null_space(A, tol=1e-10):
    if A.shape[0] == 0:
        return np.eye(A.shape[1]), 0
    u, s, vt = np.linalg.svd(A)
    rank = int(np.sum(s > tol * s[0]))
    return vt[rank:].T, rank


def classes(P, g=eta):
    edges = list(itertools.combinations(range(5), 2))
    vecs = [P[a] - P[b] for a, b in edges]
    types = ["S" if v @ g @ v > 0 else "T" for v in vecs]
    # row e: the linear functional h -> h(e,e) in the BASIS coordinates
    F = np.array([[v @ B @ v for B in BASIS] for v in vecs])
    return types, F


def analyse(P, g=eta):
    types, F = classes(P, g)
    G = gram(g)
    S = [i for i, t in enumerate(types) if t == "S"]
    T = [i for i, t in enumerate(types) if t == "T"]
    rankF = np.linalg.matrix_rank(F)
    if not S or not T:
        return dict(nS=len(S), nT=len(T), rankF=rankF)
    NS, _ = null_space(F[T])  # only spacelike edges vary
    NT, _ = null_space(F[S])  # only timelike edges vary
    out = dict(nS=len(S), nT=len(T), rankF=rankF,
               sigS=sig(NS.T @ G @ NS), sigT=sig(NT.T @ G @ NT),
               cross=float(np.max(np.abs(NS.T @ G @ NT))))
    # G-orthogonal complements
    CS, _ = null_space(NS.T @ G)
    CT, _ = null_space(NT.T @ G)
    out["sigSperp"] = sig(CS.T @ G @ CS)
    out["sigTperp"] = sig(CT.T @ G @ CT)
    return out


def cdt41(alpha):
    # regular unit tetrahedron at t = 0, apex over the centroid; timelike edge^2 = -alpha
    tet = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / (2 * np.sqrt(2.0))  # edge 1, R^2 = 3/8
    t = np.sqrt(alpha + 3.0 / 8.0)
    P = [np.concatenate([[0.0], v]) for v in tet] + [np.array([t, 0, 0, 0.0])]
    return np.array(P)


def cdt32(alpha):
    # unit triangle at t = 0 in the xy-plane, unit segment at t = H along z; timelike edge^2 = -alpha
    tri = [np.array([np.cos(th), np.sin(th), 0.0]) / np.sqrt(3.0) for th in (0, 2 * np.pi / 3, 4 * np.pi / 3)]
    H = np.sqrt(alpha + 1.0 / 3.0 + 1.0 / 4.0)
    P = [np.concatenate([[0.0], v]) for v in tri] + [np.array([H, 0, 0, 0.5]), np.array([H, 0, 0, -0.5])]
    return np.array(P)


print("1. DeWitt form at lambda = -1/2 at eta: signature", sig(gram(eta)))
print("   lambda scan at eta:", {lam: sig(gram(eta, lam)) for lam in (-1.0, -0.5, -0.26, -0.25, -0.24, 0.0)})

print("\n2. Exact equilateral CDT simplices (edge^2: spacelike 1, timelike -alpha)")
for name, f in (("(4,1)", cdt41), ("(3,2)", cdt32)):
    for alpha in (0.05, 0.25, 7.0 / 12.0, 1.0, 2.0, 10.0, 100.0):
        P = f(alpha)
        types, _ = classes(P)
        e2 = sorted({round(float((P[a] - P[b]) @ eta @ (P[a] - P[b])), 9) for a, b in itertools.combinations(range(5), 2)})
        r = analyse(P)
        print(f"   {name} alpha={alpha:8.4f}: edge^2 values {e2}; S{r['nS']} T{r['nT']} rank {r['rankF']}; "
              f"S-class {r['sigS']}, T-class {r['sigT']}, max|cross| {r['cross']:.3f}; "
              f"G-perp of S-class {r['sigSperp']}, of T-class {r['sigTperp']}")

print("\n3. Reproduction of the nine + nine cases of proto_simplex.py (same seeds, same construction)")


def simplex(n_low, n_high, height, rng):
    P = []
    for t, k in ((0.0, n_low), (height, n_high)):
        for _ in range(k):
            P.append(np.concatenate([[t], rng.normal(size=3)]))
    return np.array(P)


for n_low, n_high in ((4, 1), (3, 2)):
    for height in (4.0, 8.0, 20.0):
        for trial in range(3):
            P = simplex(n_low, n_high, height, np.random.default_rng(10 * trial + 1))
            r = analyse(P)
            print(f"   ({n_low},{n_high}) h={height} trial {trial}: S{r['nS']} T{r['nT']}; S-class {r['sigS']}, "
                  f"T-class {r['sigT']}; G-perp of T-class {r['sigTperp']}")

print("\n4. Statistics over random simplices (5000 per row), keeping only genuine edge-type counts")
rng = np.random.default_rng(20261113)
for n_low, n_high, want in ((4, 1, (6, 4)), (3, 2, (4, 6))):
    for height in (1.0, 2.0, 4.0, 8.0, 20.0, 100.0):
        cS, cT, kept = Counter(), Counter(), 0
        for _ in range(5000):
            P = simplex(n_low, n_high, height, rng)
            r = analyse(P)
            if (r["nS"], r["nT"]) != want or r["rankF"] < 10:
                continue
            kept += 1
            cS[r["sigS"]] += 1
            cT[r["sigT"]] += 1
        print(f"   ({n_low},{n_high}) h={height:6.1f}: kept {kept}/5000; S-class {dict(cS)}; T-class {dict(cT)}")

print("\n5. Boosted / non-eta frames: the same (4,1) simplex in a random linear frame (g = A^T eta A, P -> A^-1 P)")
P0 = cdt41(1.0)
for k in range(3):
    A = np.random.default_rng(100 + k).normal(size=(4, 4))
    g = A.T @ eta @ A
    P = P0 @ np.linalg.inv(A).T
    types, F = classes(P, g)
    G = gram(g)
    T = [i for i, t in enumerate(types) if t == "T"]
    S = [i for i, t in enumerate(types) if t == "S"]
    NS, _ = null_space(F[T]); NT, _ = null_space(F[S])
    print(f"   frame {k}: S{len(S)} T{len(T)}; S-class {sig(NS.T @ G @ NS)}, T-class {sig(NT.T @ G @ NT)}")

print("\n6. Analytic check: h = n(x)v + v(x)n with n the conormal of the base; G(h,h) = 2 n^2 v^2 at lambda = -1/2")
n = np.array([1.0, 0, 0, 0])  # conormal dt
n2 = n @ eta @ n
worst = 0.0
for k in range(200):
    v = np.random.default_rng(k).normal(size=4)
    h = np.outer(n, v) + np.outer(v, n)
    lhs = np.trace(eta @ h @ eta @ h) - 0.5 * np.trace(eta @ h) ** 2
    rhs = 2 * n2 * (v @ eta @ v)
    worst = max(worst, abs(lhs - rhs))
print(f"   max |G(h,h) - 2 n^2 v^2| over 200 random v: {worst:.2e}  (n^2 = {n2}); so the form on v is -2*eta: (1,3)")

print("\n7. Is any edge-coordinate 6+4 partition a (6,0)+(0,4) split? Exact CDT (4,1), alpha = 1: all 210 partitions")
P = cdt41(1.0)
types, F = classes(P)
G = gram(eta)
Li = np.linalg.inv(F)
Ge = Li.T @ G @ Li
cnt = Counter()
for T4 in itertools.combinations(range(10), 4):
    S6 = [i for i in range(10) if i not in T4]
    cnt[(sig(Ge[np.ix_(S6, S6)]), sig(Ge[np.ix_(list(T4), list(T4))]))] += 1
for k, v in sorted(cnt.items(), key=lambda kv: -kv[1]):
    print(f"   6-axes {k[0]}, 4-axes {k[1]}: {v} partitions")
