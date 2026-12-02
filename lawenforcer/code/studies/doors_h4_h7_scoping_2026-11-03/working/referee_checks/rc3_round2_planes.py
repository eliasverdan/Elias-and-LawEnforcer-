"""Referee round 2, check rc3 (3 Nov 2026): Lemma G's gauge-plane condition for gauge groups other than full Diff,
and for a second dynamical metric. Exact (sympy). No files are read or written.

  T1  TDiff (unimodular gravity): planes T_k = {k (.) xi : <k, xi> = 0} (SPEC l.81). Common stabiliser in gl(V):
      dimension, derived series, and whether every basis element has only real eigenvalues (then, by Lie's theorem
      for a solvable algebra, no element of a compact subalgebra is non-zero).
  T2  WTDiff: planes T_k + R eta.  Same tests.
  T3  Diff x Weyl: planes N_k + R eta (outside 𝒦 by SPEC l.83-84). Same tests.
  T4  A second dynamical metric f with background eta (bimetric): joint planes {(k (.) xi, k (.) xi)} in V + V.
      Exhibits X = (J h_-, -J h_-) with h_- = (h - f)/2 and J a rotation generator of V: it preserves every joint
      plane, has eigenvalues +-i (so it generates a compact group), and acts non-trivially on h.
  T5  J4 of working/frame_plane_check.py reproduced by a different formulation: each complex plane
      {(k (.) xi, i xi_0)} is realified to an 8-dimensional subspace of R^22 (real and imaginary parts), a real
      map X of V + R acts as X (+) X on it, and the common stabiliser is computed with real arithmetic only.
Covectors: 10 null and 15 off-shell, as in working/frame_plane_check.py.
Runs: run 1 (T1-T4); run 2 (adds T5, nothing else changed).
Run: python rc3_round2_planes.py
"""
import itertools
import sympy as sp

n = 4
eta = sp.diag(-1, 1, 1, 1)
ei = eta.inv()
pairs = [(a, b) for a in range(n) for b in range(a, n)]
dV = len(pairs)


def vec(S):
    return sp.Matrix([S[a, b] for (a, b) in pairs])


def sym(k, xi):
    return vec(k * xi.T + xi * k.T)


R = sp.Rational
units = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (R(3, 5), R(4, 5), 0), (0, R(3, 5), R(4, 5)),
         (R(4, 5), 0, R(3, 5)), (R(2, 3), R(2, 3), R(1, 3)), (R(-2, 3), R(1, 3), R(2, 3)), (R(2, 7), R(3, 7), R(6, 7))]
ks = []
for (x, y, z) in units:
    ks.append(sp.Matrix([1, x, y, z]))
for (x, y, z) in units[:5]:
    m = sp.Matrix([x, y, z])
    ks += [sp.Matrix([2]).col_join(m), sp.Matrix([1]).col_join(2 * m), sp.Matrix([0]).col_join(m)]
E = [sp.Matrix([1 if i == j else 0 for i in range(n)]) for j in range(n)]
etav = vec(eta)


def tdiff_basis(k):
    # xi (covector) with eta^{mu nu} k_mu xi_nu = 0
    row = (k.T * ei)
    return [sp.Matrix(v) for v in row.nullspace()]


def stabiliser(planes, dim):
    X = sp.Matrix(dim, dim, sp.symbols('x0:%d' % (dim * dim)))
    eqs = []
    for P in planes:
        W = sp.Matrix.hstack(*P.T.nullspace()).T
        eqs += list(W * X * P)
    M, _ = sp.linear_eq_to_matrix(eqs, list(X))
    return [sp.Matrix(dim, dim, list(v)) for v in M.nullspace()]


def derived_series(basis, dim):
    series, cur = [len(basis)], basis
    while cur:
        comms = [A * B - B * A for A, B in itertools.combinations(cur, 2)]
        comms = [c for c in comms if not c.is_zero_matrix]
        if not comms:
            series.append(0)
            break
        cols = sp.Matrix.hstack(*[c.reshape(dim * dim, 1) for c in comms]).columnspace()
        cur = [c.reshape(dim, dim) for c in cols]
        series.append(len(cur))
        if series[-1] == series[-2]:
            break
    return series


def all_real(basis, dim):
    t = sp.Symbol('t')
    return all(len(sp.real_roots(sp.Poly(B.charpoly(t).as_expr(), t))) == dim for B in basis)


def report(name, planes, dim):
    b = stabiliser(planes, dim)
    s = derived_series(b, dim)
    r = all_real(b, dim)
    print("%s: stabiliser dim %d | derived series %s | solvable %s | all basis spectra real %s"
          % (name, len(b), s, s[-1] == 0, r))


# T1 TDiff
P1 = [sp.Matrix.hstack(*[sym(k, xi) for xi in tdiff_basis(k)]) for k in ks]
assert all(P.rank() == 3 for P in P1)
report("T1 TDiff planes", P1, dV)
# T2 WTDiff
P2 = [sp.Matrix.hstack(P, etav) for P in P1]
assert all(P.rank() == 4 for P in P2)
report("T2 WTDiff planes", P2, dV)
# T3 Diff x Weyl
P3 = [sp.Matrix.hstack(*([sym(k, xi) for xi in E] + [etav])) for k in ks]
assert all(P.rank() == 5 for P in P3)
report("T3 Diff x Weyl planes", P3, dV)

# T4 bimetric: joint planes {(k (.) xi, k (.) xi)} in V + V
D = 2 * dV
P4 = [sp.Matrix.hstack(*[sym(k, xi).col_join(sym(k, xi)) for xi in E]) for k in ks]
J = sp.zeros(dV, dV)
J[1, 2], J[2, 1] = 1, -1        # a rotation generator in the plane of two coordinates of V (skew, Euclidean)
half = sp.Rational(1, 2)
X = sp.zeros(D, D)
# X(h, f) = (J (h - f)/2, -J (h - f)/2)
X[:dV, :dV] = half * J
X[:dV, dV:] = -half * J
X[dV:, :dV] = -half * J
X[dV:, dV:] = half * J
preserves = all((sp.Matrix.hstack(*P.T.nullspace()).T * X * P).is_zero_matrix for P in P4)
ev = X.eigenvals()
acts_on_h = not (X[:dV, :dV]).is_zero_matrix
print("T4 bimetric: X preserves every joint plane:", preserves, "| eigenvalues:", ev,
      "| acts non-trivially on h:", acts_on_h)

# T5: realified version of J4
dK = dV + 1
Y = sp.Matrix(dK, dK, sp.symbols('y0:%d' % (dK * dK)))
YY = sp.diag(Y, Y)                      # acts on (real part, imaginary part)
eqs5 = []
for k in ks:
    cols = []
    for xi in E:
        re_part = sym(k, xi).col_join(sp.Matrix([0]))        # k (.) xi is real
        im_part = sp.zeros(dV, 1).col_join(sp.Matrix([xi[0]]))  # i xi_0
        # complex vector v = re + i im; as real 22-vector (re, im); multiplying by i gives (-im, re)
        cols.append(re_part.col_join(im_part))
        cols.append((-im_part).col_join(re_part))
    P = sp.Matrix.hstack(*cols)                                  # 22 x 8, real span of the complex plane
    assert P.rank() == 8
    W = sp.Matrix.hstack(*P.T.nullspace()).T
    eqs5 += list(W * YY * P)
M5, _ = sp.linear_eq_to_matrix(eqs5, list(Y))
ns5 = M5.nullspace()
sc = len(ns5) == 1 and sp.Matrix(dK, dK, list(ns5[0])) == ns5[0][0] * sp.eye(dK)
print("T5 realified scalar-time-function planes: stabiliser dim %d | scalars: %s" % (len(ns5), sc))
