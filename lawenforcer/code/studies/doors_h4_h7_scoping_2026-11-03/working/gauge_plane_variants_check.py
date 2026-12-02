"""Exact checks G2-G4 and B1 for the doors H4/H7 scoping note (3 Nov 2026), written after the referee's round-2 items
M1 and M2 (working/referee_round2.txt; the referee's own versions are working/referee_checks/rc3 T1-T4).

Lemma G's hypothesis (G) is widened from Diff to the gauge structures the record considers with the kinematic layer
(SPEC l.81-84). Their pure-gauge planes in V = Sym^2(R^4), eta = diag(-1,1,1,1), <k, xi> = eta^{mu nu} k_mu xi_nu:
  G2  TDiff (unimodular):  T_k = {k (.) xi : <k, xi> = 0}
  G3  WTDiff:              T_k + R eta
  G4  Diff x Weyl:         N_k + R eta,   N_k = {k (.) xi}
For each, the common stabiliser algebra in gl(V) of all planes used, its derived series, and the exact characteristic
polynomial of each basis element. If the algebra is solvable and every basis element has only real eigenvalues, then
(Lie's theorem: a common triangular basis over C, in which the diagonal is linear in the element) every element has
only real eigenvalues, so the algebra contains no non-zero element of a compact subalgebra.
  B1  a second metric f with the same background: the joint planes {(k (.) xi, k (.) xi)} in V + V. The map
      X(h, f) = (J(h - f)/2, -J(h - f)/2), with J the generator of a rotation of V, kills every joint plane (so it
      preserves them) and has eigenvalues +-i: a compact group can act on h through h - f.
Covectors: null k = (1, n) and off-shell k = (3, n), (1, 3n), (0, n), with n rational unit vectors other than those
of frame_plane_check.py. No files are read or written. Run: python gauge_plane_variants_check.py   (sympy)
"""
import itertools
import sympy as sp

n = 4
eta = sp.diag(-1, 1, 1, 1)
etainv = eta.inv()
pairs = [(a, b) for a in range(n) for b in range(a, n)]
dV = len(pairs)

def vec(S):
    return sp.Matrix([S[a, b] for (a, b) in pairs])

def sym(k, xi):
    return vec(k * xi.T + xi * k.T)

E4 = [sp.Matrix([1 if i == j else 0 for i in range(n)]) for j in range(n)]
veta = vec(eta)

def N_plane(k):
    return sp.Matrix.hstack(*[sym(k, e) for e in E4])

def T_plane(k):
    perp = (etainv * k).T.nullspace()          # xi with <k, xi> = 0
    return sp.Matrix.hstack(*[sym(k, xi) for xi in perp])

R = sp.Rational
units = [(R(1, 3), R(2, 3), R(2, 3)), (R(6, 7), R(2, 7), R(3, 7)), (0, R(5, 13), R(12, 13)), (R(12, 13), 0, R(5, 13)),
         (R(-1, 3), R(2, 3), R(-2, 3)), (R(3, 7), R(-6, 7), R(2, 7)), (R(5, 13), R(12, 13), 0), (0, 0, -1),
         (R(-2, 7), R(3, 7), R(-6, 7)), (R(8, 9), R(4, 9), R(1, 9))]
ks = []
for u3 in units:
    m = sp.Matrix(u3)
    ks.append(sp.Matrix([1]).col_join(m))
for u3 in units[:4]:
    m = sp.Matrix(u3)
    ks += [sp.Matrix([3]).col_join(m), sp.Matrix([1]).col_join(3 * m), sp.Matrix([0]).col_join(m)]
nnull = sum(1 for k in ks if (k.T * etainv * k)[0, 0] == 0)

xs = sp.symbols('a0:%d' % (dV * dV))
A = sp.Matrix(dV, dV, xs)
t = sp.Symbol('t')

def analyse(name, planes):
    eqs = []
    for P in planes:
        W = sp.Matrix.hstack(*P.T.nullspace()).T
        eqs += list(W * A * P)
    M, _ = sp.linear_eq_to_matrix(eqs, xs)
    basis = [sp.Matrix(dV, dV, list(v)) for v in M.nullspace()]
    series, cur = [len(basis)], basis
    while cur:
        comms = [X * Y - Y * X for X, Y in itertools.combinations(cur, 2)]
        if not comms:
            series.append(0)
            break
        C = sp.Matrix.hstack(*[c.reshape(dV * dV, 1) for c in comms])
        cols = C.columnspace()
        cur = [c.reshape(dV, dV) for c in cols]
        series.append(len(cur))
        if series[-1] == series[-2]:
            break
    solvable = series[-1] == 0
    allreal = all(len(sp.real_roots(sp.Poly(B.charpoly(t).as_expr(), t))) == dV for B in basis)
    print("%s: stabiliser dim %d | derived series %s | solvable %s | all basis spectra real %s"
          % (name, len(basis), series, solvable, allreal))
    return solvable and allreal

ok2 = analyse("G2 TDiff planes T_k", [T_plane(k) for k in ks])
ok3 = analyse("G3 WTDiff planes T_k + R eta", [sp.Matrix.hstack(T_plane(k), veta) for k in ks])
ok4 = analyse("G4 Diff x Weyl planes N_k + R eta", [sp.Matrix.hstack(N_plane(k), veta) for k in ks])

# B1: bimetric joint planes and the map X(h, f) = (J(h - f)/2, -J(h - f)/2)
L = sp.zeros(n, n); L[1, 2], L[2, 1] = -1, 1      # a rotation generator of R^4 (x1-x2 plane)
def Jmap(S):                                      # induced action on symmetric matrices: S -> -(L^T S + S L)
    return -(L.T * S + S * L)
J = sp.zeros(dV, dV)
for j, (a, b) in enumerate(pairs):
    S = sp.zeros(n, n); S[a, b] = 1; S[b, a] = 1
    J[:, j] = vec(Jmap(S))
Bm = sp.Matrix.hstack(sp.eye(dV), -sp.eye(dV))    # (h, f) -> h - f
X = sp.Matrix.vstack(J * Bm / 2, -J * Bm / 2)
kills = all((X * sp.Matrix.vstack(N_plane(k), N_plane(k))).is_zero_matrix for k in ks)
ev = X.eigenvals()
imag = any(sp.im(e) != 0 for e in ev)
print("B1 bimetric: X kills every joint plane:", kills, "| eigenvalues:", dict(ev), "| non-real eigenvalues:", imag)
print("covectors: %d (%d null, %d off-shell)" % (len(ks), nnull, len(ks) - nnull))
print("ALL PASS" if (ok2 and ok3 and ok4 and kills and imag) else "FAIL")
