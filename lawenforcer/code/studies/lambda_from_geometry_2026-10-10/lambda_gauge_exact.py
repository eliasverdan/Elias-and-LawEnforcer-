"""Exact (rational) re-check of the uniqueness claims in lambda_gauge_checks.py part 6 (10 Oct 2026).

Unknown: an arbitrary symmetric bilinear form B on V = Sym^2(R^4) (55 rational unknowns, basis E_ij = e_i e_j + e_j e_i
for i < j and E_ii = e_i e_i; covectors in coordinates, g = diag(1,-1,-1,-1)).

 A. 'Gupta-Bleuler': B(k.x, k.y) = 0 for every null covector k and all x, y.  Null covectors with rational entries
    from Pythagorean quadruples.  Expect: solution space = span(G_{-1/2}), dimension 1.
 B. 'homothetic symbol' (Laplace-type orbit operator): B(k.x, k.y) = 2 g(k,k) g(x,y) for all k, x, y.
    Expect: the unique solution G_{-1/2}.
"""
import sys
from itertools import combinations_with_replacement, product
from pathlib import Path

HERE = Path(__file__).resolve()
DEPS = HERE.parents[2] / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

import sympy as sp

n = 4
g = sp.diag(1, -1, -1, -1)
gi = g.inv()
idx = list(combinations_with_replacement(range(n), 2))          # basis of Sym^2: (i,j), i <= j
m = len(idx)                                                     # 10
pairs = list(combinations_with_replacement(range(m), 2))        # 55 unknowns
unk = sp.symbols('b0:%d' % len(pairs))
Bmat = sp.zeros(m, m)
for t, (a, b) in enumerate(pairs):
    Bmat[a, b] = unk[t]
    Bmat[b, a] = unk[t]


def coords(M):
    # coordinates of a symmetric matrix M in the basis E_ii (one 1) and E_ij = e_i e_j + e_j e_i (i < j)
    return sp.Matrix([M[i, j] for (i, j) in idx])


def odot(a, b):
    return a * b.T + b * a.T


def Bval(M1, M2):
    return (coords(M1).T * Bmat * coords(M2))[0]


def G(M1, M2, lam):
    return (gi * M1 * gi * M2).trace() + lam * (gi * M1).trace() * (gi * M2).trace()


# rational null covectors (k0; k1, k2, k3) with k1^2 + k2^2 + k3^2 = k0^2
quads = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 4, 0), (0, 3, 4), (4, 0, 3), (2, 2, 1), (1, 2, 2), (2, 1, 2),
         (-2, 2, 1), (2, -1, 2), (1, 2, -2), (-3, 0, 4), (4, -3, 0), (2, 3, 6), (6, -2, 3)]
nulls = []
for q in quads:
    r = sp.sqrt(sum(c * c for c in q))
    nulls.append(sp.Matrix([1] + [sp.Rational(c) / r for c in q]))
for kv in nulls:
    assert (kv.T * gi * kv)[0] == 0
E = [sp.Matrix([1 if i == j else 0 for i in range(n)]) for j in range(n)]

print('A. B(k.x, k.y) = 0 for null k (exact)')
eqs = []
for kv in nulls:
    for x, y in combinations_with_replacement(E, 2):
        eqs.append(sp.expand(Bval(odot(kv, x), odot(kv, y))))
A, _ = sp.linear_eq_to_matrix(eqs, unk)
ns = A.nullspace()
print('   equations %d, unknowns %d, rank %d, solution space dimension %d' % (A.shape[0], A.shape[1], A.rank(), len(ns)))
# compare the solution with G_{-1/2} written in the same coordinates
basisM = []
for (i, j) in idx:
    M = sp.zeros(n, n)
    if i == j:
        M[i, i] = 1
    else:
        M[i, j] = M[j, i] = 1
    basisM.append(M)
# B(u, v) = coords(u)^T Bmat coords(v); for basis elements coords are unit vectors, so Bmat[a,b] = B(basisM[a], basisM[b])
Gm = sp.Matrix(m, m, lambda a, b: G(basisM[a], basisM[b], sp.Rational(-1, 2)))
sol = sp.zeros(m, m)
v = ns[0]
for t, (a, b) in enumerate(pairs):
    sol[a, b] = sol[b, a] = v[t]
ratio = None
for a in range(m):
    for b in range(m):
        if Gm[a, b] != 0:
            ratio = sol[a, b] / Gm[a, b]
            break
    if ratio is not None:
        break
print('   the solution is a multiple of G_{-1/2}: %s' % (sp.simplify(sol - ratio * Gm) == sp.zeros(m, m)))

print('B. B(k.x, k.y) = 2 g(k,k) g(x,y) for all k (exact, rational k)')
eqs = []
ks = [sp.Matrix(c) for c in product([-1, 0, 1, 2], repeat=4) if any(c)][:120]
for kv in ks:
    for x, y in combinations_with_replacement(E, 2):
        lhs = Bval(odot(kv, x), odot(kv, y))
        rhs = 2 * (kv.T * gi * kv)[0] * (x.T * gi * y)[0]
        eqs.append(sp.expand(lhs - rhs))
A2, b2 = sp.linear_eq_to_matrix(eqs, unk)
sol2 = A2.gauss_jordan_solve(b2)
params = sol2[1]
print('   free parameters in the solution: %d' % len(params))
S = sp.zeros(m, m)
for t, (a, b) in enumerate(pairs):
    S[a, b] = S[b, a] = sol2[0][t]
print('   the unique solution equals G_{-1/2}: %s' % (sp.simplify(S - Gm) == sp.zeros(m, m)))
