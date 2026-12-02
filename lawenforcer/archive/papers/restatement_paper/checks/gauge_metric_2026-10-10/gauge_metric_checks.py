"""Check (A28) for the draft Theorem 'The fibre metric is fixed by the diffeomorphism symmetry' (10 Oct 2026 draft).

Conventions as in the restatement: eta = diag(1,-1,-1,-1); V = Sym^2(T*); G_lam(h,k) = tr(g^-1 h g^-1 k)
+ lam tr(g^-1 h) tr(g^-1 k); for covectors <k,xi> = g^{mu nu} k_mu xi_nu; k.xi := k (x) xi + xi (x) k; T_g h =
h - (1/2) g tr(g^-1 h).  Exact (sympy, rational) where marked [exact]; numerical otherwise.

 1. G_lam(k.xi, k.eta) = 2<k,k><xi,eta> + (2+4 lam)<k,xi><k,eta>                                        [exact]
 2. L_xi eta for a plane wave xi = eps e^{ik.x} is i (k.eps) e^{ik.x}                                   [exact]
 3. uniqueness without invariance, n = 4:
    (a) B(k.xi, k.eta) = 0 for all null k  =>  B in R G_{-1/2}                                          [exact]
    (b) B(k.xi, k.eta) = 2<k,k><xi,eta> for all k  =>  B = G_{-1/2}                                     [exact]
 4. quadric lemma / photon analogue: a quadratic form on covectors vanishing on all null k is c g^{-1} [exact]
 5. n = 3..6: N_k totally null only at lam = -1/2; N_k^perp = {h : k^mu (T h)_{mu nu} = 0}; N_k inside N_k^perp;
    N_k^perp/N_k positive of dimension n(n-3)/2; inertia of G_{-1/2} = (n(n-1)/2, n)
 6. Euclidean base: G_{-1/2} has inertia (9,1) (compact type so(9)); a Euclidean metric has no real null covector
 7. observer majorant R = tau o T: G_{-1/2}(h, R h) = sum h_{mu nu}^2, R^2 = 1                           [exact]
"""
import sys
from itertools import combinations_with_replacement, product
from pathlib import Path

HERE = Path(__file__).resolve()
DEPS = HERE.parents[3] / 'spectral_route_2026-09' / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

import numpy as np
import sympy as sp

results = []


def report(name, ok):
    results.append(bool(ok))
    print('   %-96s %s' % (name, 'PASS' if ok else 'FAIL'))


ETA = sp.diag(1, -1, -1, -1)
EI = ETA.inv()
od = lambda a, b: a * b.T + b * a.T
ip = lambda a, b: (a.T * EI * b)[0]


def Gs(h1, h2, lam):
    return sp.expand((EI * h1 * EI * h2).trace() + lam * (EI * h1).trace() * (EI * h2).trace())


print('1. the identity [exact]')
lam = sp.Symbol('lam')
k = sp.Matrix(sp.symbols('k0:4'))
x = sp.Matrix(sp.symbols('x0:4'))
y = sp.Matrix(sp.symbols('y0:4'))
report('G_lam(k.x, k.y) = 2<k,k><x,y> + (2+4 lam)<k,x><k,y>',
       sp.simplify(Gs(od(k, x), od(k, y), lam) - sp.expand(2 * ip(k, k) * ip(x, y) + (2 + 4 * lam) * ip(k, x) * ip(k, y))) == 0)

print('2. pure-gauge plane waves [exact]')
X = sp.symbols('X0:4')
eps = sp.Matrix(sp.symbols('e0:4'))
phase = sp.exp(sp.I * sum(k[m] * X[m] for m in range(4)))
xi = [eps[m] * phase for m in range(4)]
Lxi = sp.Matrix(4, 4, lambda m, nn: sp.diff(xi[nn], X[m]) + sp.diff(xi[m], X[nn]))
report('L_xi eta = i (k.eps) e^{ik.x}', sp.simplify(Lxi - sp.I * od(k, eps) * phase) == sp.zeros(4, 4))

print('3. uniqueness without assuming invariance (n = 4) [exact]')
n = 4
idx = list(combinations_with_replacement(range(n), 2))
m = len(idx)
pairs = list(combinations_with_replacement(range(m), 2))
unk = sp.symbols('b0:%d' % len(pairs))
Bmat = sp.zeros(m, m)
for t, (a, b) in enumerate(pairs):
    Bmat[a, b] = Bmat[b, a] = unk[t]
coords = lambda M: sp.Matrix([M[i, j] for (i, j) in idx])
Bval = lambda M1, M2: (coords(M1).T * Bmat * coords(M2))[0]
basisM = []
for (i, j) in idx:
    M = sp.zeros(n, n)
    if i == j:
        M[i, i] = 1
    else:
        M[i, j] = M[j, i] = 1
    basisM.append(M)
Gm = sp.Matrix(m, m, lambda a, b: Gs(basisM[a], basisM[b], sp.Rational(-1, 2)))
quads = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 4, 0), (0, 3, 4), (4, 0, 3), (2, 2, 1), (1, 2, 2), (2, 1, 2),
         (-2, 2, 1), (2, -1, 2), (1, 2, -2), (-3, 0, 4), (4, -3, 0), (2, 3, 6), (6, -2, 3)]
nulls = []
for q in quads:
    r = sp.sqrt(sum(c * c for c in q))
    kv = sp.Matrix([1] + [sp.Rational(c) / r for c in q])
    assert ip(kv, kv) == 0
    nulls.append(kv)
E = [sp.Matrix([1 if i == j else 0 for i in range(n)]) for j in range(n)]
eqs = [sp.expand(Bval(od(kv, a), od(kv, b))) for kv in nulls for a, b in combinations_with_replacement(E, 2)]
A, _ = sp.linear_eq_to_matrix(eqs, unk)
ns = A.nullspace()
sol = sp.zeros(m, m)
for t, (a, b) in enumerate(pairs):
    sol[a, b] = sol[b, a] = ns[0][t]
ratio = next(sol[a, b] / Gm[a, b] for a in range(m) for b in range(m) if Gm[a, b] != 0)
report('(a) null-k condition: solution space dimension %d, spanned by G_{-1/2}' % len(ns),
       len(ns) == 1 and sp.simplify(sol - ratio * Gm) == sp.zeros(m, m))
ks = [sp.Matrix(c) for c in product([-1, 0, 1, 2], repeat=4) if any(c)][:120]
eqs2 = [sp.expand(Bval(od(kv, a), od(kv, b)) - 2 * ip(kv, kv) * ip(a, b))
        for kv in ks for a, b in combinations_with_replacement(E, 2)]
A2, b2 = sp.linear_eq_to_matrix(eqs2, unk)
s2, params = A2.gauss_jordan_solve(b2)
S = sp.zeros(m, m)
for t, (a, b) in enumerate(pairs):
    S[a, b] = S[b, a] = s2[t]
report('(b) homothetic condition: %d free parameters, solution = G_{-1/2}' % len(params),
       len(params) == 0 and sp.simplify(S - Gm) == sp.zeros(m, m))

print('4. quadric lemma / photon analogue [exact]')
qs = sp.symbols('q0:10')
Q = sp.zeros(4, 4)
for t, (i, j) in enumerate(idx):
    Q[i, j] = Q[j, i] = qs[t]
eqs3 = [sp.expand((kv.T * Q * kv)[0]) for kv in nulls]
A3, _ = sp.linear_eq_to_matrix(eqs3, qs)
ns3 = A3.nullspace()
Qs = sp.zeros(4, 4)
for t, (i, j) in enumerate(idx):
    Qs[i, j] = Qs[j, i] = ns3[0][t]
report('a quadratic form on covectors vanishing on null k is a multiple of g^{-1} (dim %d)' % len(ns3),
       len(ns3) == 1 and sp.simplify(Qs - Qs[0, 0] * EI) == sp.zeros(4, 4))

print('5. null wave covectors, n = 3..6')


def odn(a, b):
    return np.outer(a, b) + np.outer(b, a)


def fbasis(nn):
    out = []
    for i in range(nn):
        for j in range(i, nn):
            Em = np.zeros((nn, nn))
            if i == j:
                Em[i, i] = 1.0
            else:
                Em[i, j] = Em[j, i] = 2 ** -0.5
            out.append(Em)
    return out


def Gn(a, b, l, gi):
    return np.trace(gi @ a @ gi @ b) + l * np.trace(gi @ a) * np.trace(gi @ b)


def nullsp(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M)
    r = int((s > tol * max(1.0, s[0])).sum())
    return vt[r:].T


def inertia(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum())


for nn in (3, 4, 5, 6):
    g = np.diag([1.0] + [-1.0] * (nn - 1))
    gi = np.linalg.inv(g)
    kv = np.zeros(nn); kv[0] = 1.0; kv[1] = 1.0
    Nk = [odn(kv, e) for e in np.eye(nn)]
    ranks = [np.linalg.matrix_rank(np.array([[Gn(a, b, l, gi) for b in Nk] for a in Nk]), tol=1e-9)
             for l in (-1.0, -0.5, -0.3, 0.0)]
    B = fbasis(nn)
    co = lambda M: np.array([np.trace(Em @ M) for Em in B])
    Gm_n = np.array([[Gn(a, b, -0.5, gi) for b in B] for a in B])
    Nc = np.array([co(h) for h in Nk]).T
    perp = nullsp((Gm_n @ Nc).T)
    T = lambda h: h - 0.5 * g * np.trace(gi @ h)
    harm = nullsp(np.array([[(gi @ kv) @ T(Em)[:, nu] for Em in B] for nu in range(nn)]))
    same = perp.shape[1] == harm.shape[1] and np.linalg.matrix_rank(np.hstack([perp, harm]), tol=1e-9) == perp.shape[1]
    inside = np.linalg.matrix_rank(np.hstack([perp, Nc]), tol=1e-9) == perp.shape[1]
    Qo, _ = np.linalg.qr(Nc)
    comp = perp - Qo @ (Qo.T @ perp)
    U, s, _ = np.linalg.svd(comp)
    cb = U[:, :int((s > 1e-9).sum())]
    qi = inertia(cb.T @ Gm_n @ cb)
    report('n = %d: ranks on N_k at lam = -1, -1/2, -0.3, 0: %s; perp = harmonic: %s; N_k inside: %s; '
           'quotient %s; inertia %s' % (nn, ranks, same, inside, qi, inertia(Gm_n)),
           ranks == [1, 0, 1, 1] and same and inside and qi == (nn * (nn - 3) // 2, 0)
           and inertia(Gm_n) == (nn * (nn - 1) // 2, nn))

print('6. Euclidean base')
gE = np.eye(4)
BE = fbasis(4)
GE = np.array([[Gn(a, b, -0.5, gE) for b in BE] for a in BE])
report('Euclidean G_{-1/2} has inertia (9,1)', inertia(GE) == (9, 1))

print('7. the observer majorant [exact]')
h = sp.Matrix(4, 4, lambda i, j: sp.Symbol('h%d%d' % (min(i, j), max(i, j))))
tau = sp.diag(-1, 1, 1, 1)
Tm = lambda M: M - sp.Rational(1, 2) * ETA * (EI * M).trace()
R = lambda M: tau.T * Tm(M) * tau
report('R^2 = 1 and G_{-1/2}(h, R h) = sum h_{mu nu}^2',
       sp.simplify(R(R(h)) - h) == sp.zeros(4, 4)
       and sp.simplify(Gs(h, R(h), sp.Rational(-1, 2)) - sum(h[i, j] ** 2 for i in range(4) for j in range(4))) == 0)

print()
print('SUMMARY: %d/%d PASS' % (sum(results), len(results)))
