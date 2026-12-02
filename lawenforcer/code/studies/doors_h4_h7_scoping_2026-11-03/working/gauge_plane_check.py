"""Exact check G1 for the doors H4/H7 scoping note (3 Nov 2026).

H9N (door_h9_redundancy_2026-10-15/NOTE.md l.174-177) excludes a Pati-Salam action on the metric fibre without
BDGH or Weinberg-Witten: theta in PS would have to preserve every pure-gauge plane N_k = {k (.) xi} of a null wave,
and the stabiliser of one such plane is not K. This script checks the whole-group version used in the note:

  G1  the linear maps A of V = Sym^2(R^4) with A(N_k) in N_k for every null k form the scalars (dimension 1)

so a compact connected group that preserves every null gauge plane acts trivially on V.
Null covectors used: rational points k = (1, n) with n on the unit sphere. No files are read or written.
Run: python gauge_plane_check.py   (sympy)
"""
import sympy as sp

n = 4
pairs = [(a, b) for a in range(n) for b in range(a, n)]
dimV = len(pairs)

# coordinates of a symmetric matrix S in the basis B_p, found by solving S = sum_p c_p B_p exactly
def basis_mat(a, b):
    M = sp.zeros(n, n)
    M[a, b] += 1
    M[b, a] += 1
    return M  # B_aa = 2 e_a e_a ; B_ab = e_a e_b + e_b e_a
B = [basis_mat(a, b) for (a, b) in pairs]
Bflat = sp.Matrix.hstack(*[Bm.reshape(n * n, 1) for Bm in B])
def coords(M):
    sol = Bflat.solve_least_squares(M.reshape(n * n, 1))
    assert Bflat * sol == M.reshape(n * n, 1)
    return sol

def symm(u, v):
    M = sp.zeros(n, n)
    for a in range(n):
        for b in range(n):
            M[a, b] = u[a] * v[b] + u[b] * v[a]
    return coords(M)

R = sp.Rational
unit = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1),
        (R(3, 5), R(4, 5), 0), (0, R(3, 5), R(4, 5)), (R(4, 5), 0, R(3, 5)),
        (R(2, 3), R(2, 3), R(1, 3)), (R(-2, 3), R(1, 3), R(2, 3)), (R(2, 7), R(3, 7), R(6, 7))]
nulls = [sp.Matrix([1, x, y, z]) for (x, y, z) in unit]
eta = sp.diag(-1, 1, 1, 1)
for k in nulls:
    assert (k.T * eta.inv() * k)[0, 0] == 0  # null covector

xs = sp.symbols('a0:%d' % (dimV * dimV))
A = sp.Matrix(dimV, dimV, xs)
eqs = []
E4 = [sp.Matrix([1 if i == j else 0 for i in range(n)]) for j in range(n)]
for k in nulls:
    Nk = sp.Matrix.hstack(*[symm(k, e) for e in E4])          # 10 x 4, the gauge plane N_k
    assert Nk.rank() == 4
    # projector-free test: A Nk must lie in span(Nk); use a basis of the annihilator of span(Nk)
    ann = Nk.T.nullspace()                                     # 6 vectors w with w^T Nk = 0
    W = sp.Matrix.hstack(*ann).T                               # 6 x 10
    eqs += list(W * A * Nk)
M, _ = sp.linear_eq_to_matrix(eqs, xs)
dim_stab = dimV * dimV - M.rank()
print("G1 dim of the common stabiliser of the null gauge planes in gl(V):", dim_stab,
      "(%d null covectors)" % len(nulls))
ns = M.nullspace()
is_scalar = len(ns) == 1 and sp.Matrix(dimV, dimV, list(ns[0])) == ns[0][0] * sp.eye(dimV)
print("G1 the stabiliser is the scalars:", is_scalar)
print("ALL PASS" if (dim_stab == 1 and is_scalar) else "FAIL")
