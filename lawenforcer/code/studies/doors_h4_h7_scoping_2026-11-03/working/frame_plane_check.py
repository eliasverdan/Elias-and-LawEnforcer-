"""Exact checks J0-J3 for the doors H4/H7 scoping note (3 Nov 2026), written after the referee's item M1
(working/referee.txt; the referee's own versions are working/referee_checks/rc1 R7 and rc2).

A dynamical vector frame u^mu (Einstein-aether type), linearised around the constant timelike u = (1,0,0,0) on
Minkowski space, eta = diag(-1,1,1,1). A linearised diffeomorphism with parameter xi_mu e^{ik.x} shifts the fields at
momentum k by (a common factor i dropped)
  delta h_{mu nu} = k_mu xi_nu + k_nu xi_mu,      delta u^mu = -(u.k) eta^{mu nu} xi_nu,      u.k = u^mu k_mu = k_0,
so the joint pure-gauge plane is J_k = {(k (.) xi, -(u.k) eta^{-1} xi)} inside V + R^4, with V = Sym^2(R^4).

  J0  the planes J_k span a 13-dimensional subspace; its annihilator is the gauge-invariant scalar
      delta(g(u,u)) = h(u,u) + 2 eta(u, delta u)
  J1  block-diagonal maps (A on V, Y on R^4) with (A + Y) J_k in J_k for every k used: only (c 1_V, c 1_4)
  J2  the same with Y = 0 (a group that does not act on the frame): only A = 0
  J3  all maps of V + R^4 (h and delta u may mix): the common stabiliser algebra, its dimension, its derived series,
      and the exact characteristic polynomial of each basis element. If the algebra is solvable and every basis
      element has only real eigenvalues, then (Lie's theorem: a common triangular basis over C, in which the diagonal
      is linear in the element) every element has only real eigenvalues. An element of a compact subalgebra is
      semisimple with imaginary eigenvalues, so it is then 0.
  J4  (added in run 2) a dynamical scalar time function T (a khronon), linearised around T = x^0. A diffeomorphism
      shifts delta T = xi^mu d_mu T = -xi_0, so after dividing by i the plane is J_k = {(k (.) xi, i xi_0)} in
      V + R, a complex plane. Real maps of V + R (h and delta T may mix) acting C-linearly: only the scalars.
Covectors used: null k = (1, n) and off-shell k = (2, n), (1, 2n), (0, n), with n rational unit vectors.
No files are read or written. Run: python frame_plane_check.py   (sympy)
Run 1 had J0-J3 only (working/frame_plane_check_run1_output.txt); run 2 adds J4 and changes nothing else.
"""
import itertools
import sympy as sp

n = 4
eta = sp.diag(-1, 1, 1, 1)
etainv = eta.inv()
pairs = [(a, b) for a in range(n) for b in range(a, n)]
dV = len(pairs)           # 10
dT = dV + n               # 14
u = sp.Matrix([1, 0, 0, 0])

def vec(S):               # coordinates of a symmetric matrix: its entries with a <= b
    return sp.Matrix([S[a, b] for (a, b) in pairs])

def plane(k):             # 14 x 4 matrix whose columns span J_k
    cols = []
    for j in range(n):
        xi = sp.Matrix([1 if i == j else 0 for i in range(n)])
        S = k * xi.T + xi * k.T
        du = -(u.T * k)[0, 0] * (etainv * xi)
        cols.append(vec(S).col_join(du))
    return sp.Matrix.hstack(*cols)

R = sp.Rational
units = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (R(3, 5), R(4, 5), 0), (0, R(3, 5), R(4, 5)),
         (R(4, 5), 0, R(3, 5)), (R(2, 3), R(2, 3), R(1, 3)), (R(-2, 3), R(1, 3), R(2, 3)), (R(2, 7), R(3, 7), R(6, 7))]
ks = []
for (x, y, z) in units:
    m = sp.Matrix([x, y, z])
    ks.append(sp.Matrix([1]).col_join(m))         # null
for (x, y, z) in units[:5]:
    m = sp.Matrix([x, y, z])
    ks += [sp.Matrix([2]).col_join(m), sp.Matrix([1]).col_join(2 * m), sp.Matrix([0]).col_join(m)]   # off-shell
nnull = sum(1 for k in ks if (k.T * etainv * k)[0, 0] == 0)
planes = [plane(k) for k in ks]
for P in planes:
    assert P.rank() == 4
anns = [sp.Matrix.hstack(*P.T.nullspace()).T for P in planes]     # rows annihilate J_k

# J0
span = sp.Matrix.hstack(*planes)
rk = span.rank()
ann = span.T.nullspace()
w = ann[0] if len(ann) == 1 else None
# delta(g(u,u)) = h_00 + 2 eta_00 du^0 = h_00 - 2 du^0 for u = e_0; in these coordinates h_00 is entry 0, du^0 entry 10
target = sp.zeros(dT, 1); target[0] = 1; target[dV] = -2
j0 = rk == 13 and w is not None and sp.Matrix.hstack(w, target).rank() == 1
print("J0 rank of the span of all joint planes:", rk, "| annihilator is delta(g(u,u)):", j0)

def stabiliser(unknown_blocks):
    """unknown_blocks: list of (rows, cols) index ranges that carry unknowns; other entries of X are 0."""
    syms, X = [], sp.zeros(dT, dT)
    for (rows, cols) in unknown_blocks:
        for i in rows:
            for j in cols:
                s = sp.Symbol('x_%d_%d' % (i, j))
                syms.append(s)
                X[i, j] = s
    eqs = []
    for P, W in zip(planes, anns):
        eqs += list(W * X * P)
    M, _ = sp.linear_eq_to_matrix(eqs, syms)
    basis = []
    for v in M.nullspace():
        B = sp.zeros(dT, dT)
        for s, val in zip(syms, v):
            i, j = map(int, s.name.split('_')[1:])
            B[i, j] = val
        basis.append(B)
    return basis

Vr, Tr, Ar = range(dV), range(dV, dT), range(dT)

# J1
b1 = stabiliser([(Vr, Vr), (Tr, Tr)])
j1 = len(b1) == 1 and b1[0] == b1[0][0, 0] * sp.eye(dT)
print("J1 block-diagonal stabiliser: dim", len(b1), "| it is (c 1_V, c 1_4):", j1)

# J2
b2 = stabiliser([(Vr, Vr)])
print("J2 with Y = 0: dim of the stabiliser in gl(V):", len(b2))

# J3
b3 = stabiliser([(Ar, Ar)])
d3 = len(b3)
def span_dim(mats):
    if not mats:
        return 0, []
    A = sp.Matrix.hstack(*[m.reshape(dT * dT, 1) for m in mats])
    cols = A.columnspace()
    return len(cols), [c.reshape(dT, dT) for c in cols]
series, cur = [d3], b3
while cur:
    comms = [X * Y - Y * X for X, Y in itertools.combinations(cur, 2)]
    dim, cur = span_dim(comms)
    series.append(dim)
    if dim == series[-2]:
        break
solvable = series[-1] == 0
t = sp.Symbol('t')
allreal = True
spectra = []
for B in b3:
    p = sp.Poly(B.charpoly(t).as_expr(), t)
    rr = sp.real_roots(p)
    allreal = allreal and len(rr) == dT
    spectra.append(sorted(set(rr)))
print("J3 dim of the stabiliser of all joint planes in gl(V + R^4):", d3)
print("J3 derived series:", series, "| solvable:", solvable)
print("J3 every basis element has only real eigenvalues (exact):", allreal)
print("J3 distinct eigenvalues of the basis elements:", spectra)

# J4: scalar time function T, planes {(k (.) xi, i xi_0)} in V + R (complex), real unknown maps of V + R
dK = dV + 1
def kplane(k):
    cols = []
    for j in range(n):
        xi = sp.Matrix([1 if i == j else 0 for i in range(n)])
        S = k * xi.T + xi * k.T
        cols.append(vec(S).col_join(sp.Matrix([sp.I * xi[0]])))
    return sp.Matrix.hstack(*cols)
ksyms, XK = [], sp.zeros(dK, dK)
for i in range(dK):
    for j in range(dK):
        s = sp.Symbol('y_%d_%d' % (i, j), real=True)
        ksyms.append(s)
        XK[i, j] = s
keqs = []
for k in ks:
    P = kplane(k)
    assert P.rank() == 4
    W = sp.Matrix.hstack(*P.T.nullspace()).T            # rows w with w^T P = 0 (bilinear, so it annihilates J_k)
    for e in list(W * XK * P):
        e = sp.expand(e)
        keqs += [sp.re(e), sp.im(e)]
MK, _ = sp.linear_eq_to_matrix(keqs, ksyms)
nk = MK.nullspace()
j4 = len(nk) == 1 and sp.Matrix(dK, dK, list(nk[0])) == nk[0][0] * sp.eye(dK)
print("J4 scalar time function: dim of the stabiliser of all planes in gl(V + R):", len(nk), "| scalars:", j4)
print("covectors: %d (%d null, %d off-shell)" % (len(ks), nnull, len(ks) - nnull))
ok = j0 and j1 and len(b2) == 0 and solvable and allreal and j4
print("ALL PASS" if ok else "FAIL")
