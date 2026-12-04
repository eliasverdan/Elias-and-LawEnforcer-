"""ref_partV.py -- REFEREE: independent recomputation of Part V (protocol sec. 1) with exact sympy Rationals, plus
three robustness checks the protocol does not run. Does not import fps_vacuum.
  R1. V0 with a second Lorentz-covariant identification of sigma^A with a tensor (the DeWitt dual G^-1, i.e. the
      trace-reversed field) instead of eta-lowering; and, for illustration, V0 with a single momentum.
  R2. V3(b) for 12 random positive-definite M (the bound 3 is the compactness argument: rho is faithful, so the
      residual algebra is a compact subalgebra of so(1,3)).
  R3. 'The other horn' of NOTE sec. 2: with an indefinite internal metric (the congruence diagonal D of G, inertia
      (6,4)) the invertible sigma_0 = Q^-T is Lorentz-invariant up to an so(E, D) compensator (dimension 6), while its
      stabiliser in the compact so(10) is still 0.
Linear maps are turned into explicit Rational matrices by applying them to basis elements (no symbolic solving).
Output: ref_partV_output.txt."""
import sys, pathlib, random
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent.parent / 'scripts' / '_deps'))
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import QQ


def qrank(M):
    return DomainMatrix.from_Matrix(M).convert_to(QQ).rank()

OUT = open(HERE / 'ref_partV_output.txt', 'w', encoding='utf-8', newline='\n')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')
    OUT.flush()


R_ = sp.Rational
eta = sp.diag(1, -1, -1, -1)
IDX = [(a, b) for a in range(4) for b in range(a, 4)]
lam = R_(-1, 2)
BAS = []
for (a, b) in IDX:
    E = sp.zeros(4, 4)
    E[a, b] = 1
    E[b, a] = 1
    BAS.append(E)


def coords(h):
    return sp.Matrix([h[a, b] for (a, b) in IDX])


def flat(M):
    return list(M)


def matrix_of_linear_map(fun, basis):
    cols = [flat(fun(B)) for B in basis]
    return sp.Matrix(len(cols[0]), len(cols), lambda r, c: cols[c][r])


def unit(n, i, j):
    M = sp.zeros(n, n)
    M[i, j] = 1
    return M


def congruence(S):
    n = S.shape[0]
    A, Q = S.copy(), sp.eye(n)
    for i in range(n):
        if A[i, i] == 0:
            j = next((j for j in range(i + 1, n) if A[j, j] != 0), None)
            if j is not None:
                A.row_swap(i, j); A.col_swap(i, j); Q.row_swap(i, j)
            else:
                j = next((j for j in range(i + 1, n) if A[i, j] != 0), None)
                if j is not None:
                    A[i, :] = A[i, :] + A[j, :]; A[:, i] = A[:, i] + A[:, j]; Q[i, :] = Q[i, :] + Q[j, :]
        if A[i, i] == 0:
            continue
        for j in range(i + 1, n):
            if A[j, i] != 0:
                f = -A[j, i] / A[i, i]
                A[j, :] = A[j, :] + f * A[i, :]; A[:, j] = A[:, j] + f * A[:, i]; Q[j, :] = Q[j, :] + f * Q[i, :]
    assert Q * S * Q.T == A and A.is_diagonal()
    return Q, A


def inertia(S):
    _, D = congruence(S)
    d = [D[i, i] for i in range(S.shape[0])]
    return (sum(1 for x in d if x > 0), sum(1 for x in d if x < 0), sum(1 for x in d if x == 0))


G = sp.Matrix(10, 10, lambda I, J: (eta * BAS[I] * eta * BAS[J]).trace()
              + lam * (eta * BAS[I]).trace() * (eta * BAS[J]).trace())
say('inertia(G_-1/2):', inertia(G))
gens = []
for (i, j) in [(1, 2), (1, 3), (2, 3)]:
    L = sp.zeros(4, 4); L[i, j] = 1; L[j, i] = -1; gens.append(L)
for i in (1, 2, 3):
    L = sp.zeros(4, 4); L[0, i] = 1; L[i, 0] = 1; gens.append(L)
assert all((L.T * eta + eta * L) == sp.zeros(4, 4) for L in gens)
rho = [sp.Matrix.hstack(*[coords(L.T * E + E * L) for E in BAS]) for L in gens]
theta = sp.Matrix([[(eta * E).trace() for E in BAS]])

# o(V,G) = {X : X^T G + G X = 0}
U100 = [unit(10, i, j) for i in range(10) for j in range(10)]
A_oG = matrix_of_linear_map(lambda X: X.T * G + G * X, U100)
ns = A_oG.nullspace()
oG = [sp.Matrix(10, 10, list(v)) for v in ns]
say('dim o(V,G) =', len(oG))


def s_of(I):
    a, b = IDX[I]
    u = sp.zeros(4, 4)
    if a == b:
        u[a, a] = 1
    else:
        u[a, b] = u[b, a] = R_(1, 2)
    return u


def fp_upper(sb, s, q):
    ql = eta * q
    q2 = (q.T * eta * q)[0]
    ddot = (eta * sb * eta * s).trace()
    trb, trs = (eta * sb).trace(), (eta * s).trace()
    qsb, qs = ql.T * sb, ql.T * s
    term2 = (qsb * eta * qs.T)[0]
    qsbq, qsq = (ql.T * sb * ql)[0], (ql.T * s * ql)[0]
    return q2 * ddot - 2 * term2 + qsbq * trs + trb * qsq - q2 * trb * trs - (ddot - trb * trs)


qs = [sp.Matrix([2, R_(1, 3), R_(1, 2), R_(1, 5)]), sp.Matrix([R_(3, 2), 1, R_(-1, 2), R_(1, 3)]),
      sp.Matrix([R_(1, 2), 1, R_(2, 3), R_(-1, 5)]), sp.Matrix([1, R_(3, 5), R_(4, 5), 0])]
say('momenta q^2:', [(q.T * eta * q)[0] for q in qs])
Bs = [sp.Matrix(10, 10, lambda I, J: fp_upper(s_of(I), s_of(J), q)) for q in qs]


def invariant_dim(forms, algebra):
    def fun(X):
        out = []
        for B in forms:
            out += flat(X * B + B * X.T)
        return sp.Matrix(out)
    A = matrix_of_linear_map(lambda X: fun(X), algebra)
    return len(algebra) - qrank(A)


say('V0 (eta-lowering identification, as the protocol): dim invariant =', invariant_dim(Bs, oG))
Gi = G.inv()
BVs = [sp.Matrix(10, 10, lambda I, J: fp_upper(eta * BAS[I] * eta, eta * BAS[J] * eta, q)) for q in qs]
Balt = [Gi * BV * Gi for BV in BVs]
say('R1 V0 with the DeWitt-dual (trace-reversed) identification: dim invariant =', invariant_dim(Balt, oG))
say('R1 V0 with only the first (timelike) momentum: dim invariant =', invariant_dim(Bs[:1], oG),
    '(no prediction; shown only to illustrate that one momentum does not suffice: the four together give 0)')

# V1, V2
stack = sp.Matrix.hstack(*rho)
lk = (stack.T).nullspace()
say('V1 left kernel dim =', len(lk), '; proportional to theta:',
    len(lk) == 1 and qrank(sp.Matrix.hstack(lk[0], theta.T)) == 1)
imgs = []
for R in rho[3:]:
    ev = R.eigenvals()
    say('V2 boost eigenvalues (multiplicities):', dict(sorted(ev.items())), '; diagonalisable:', R.is_diagonalizable())
    imgs += R.columnspace()
S = sp.Matrix.hstack(*imgs)
say('V2 dim sum of images =', qrank(S), '; inside ker theta:', (theta * S) == sp.zeros(1, S.shape[1]))
say('V3(c) theta G^-1 theta^T =', (theta * Gi * theta.T)[0], '; expected 4/(1+4 lam) =', 4 / (1 + 4 * lam))


def residual_dim(M):
    A = matrix_of_linear_map(lambda X: X.T * M + M * X, rho)
    return 6 - qrank(A)


random.seed(5)
dims = []
for t in range(12):
    A = sp.Matrix(10, 10, lambda i, j: random.randint(-2, 2))
    dims.append(residual_dim(A.T * A + sp.eye(10) * random.randint(1, 3)))
GJ = sp.Matrix(10, 10, lambda I, J: (BAS[I] * BAS[J]).trace())
say('R2 residual algebra dims for 12 random positive-definite M:', dims, '; for G_J:', residual_dim(GJ))

# R3
Q, Dg = congruence(G)
sig0 = Q.inv().T
assert sig0.T * Dg * sig0 == G
inert = inertia(Dg)
twisted = [sig0 * R * sig0.inv() for R in rho]
ok = all((X.T * Dg + Dg * X) == sp.zeros(10, 10) for X in twisted)
say('R3 internal metric D = congruence diagonal of G, inertia', inert, ': sigma0 rho(L) sigma0^-1 in so(E, D) for all',
    'six L:', ok, '(a 6-dimensional twisted residual algebra with a non-compact compensator)')
antis = []
for a in range(10):
    for b in range(a + 1, 10):
        X = sp.zeros(10, 10); X[a, b] = 1; X[b, a] = -1; antis.append(X)
Am = matrix_of_linear_map(lambda X: X * sig0, antis)
say('R3 stabiliser of that sigma0 in the compact so(10): dim', len(antis) - qrank(Am))
OUT.close()
