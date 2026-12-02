"""Referee check R4 (independent of h3_checks_L6.py): pointwise classification of multipliers at a fixed k.

For a fixed covector k, count the linear maps M: Sym^2 -> Lambda^2 (lower indices) that are
  (i)   equivariant under the Lie algebra of the stabiliser of k in so(1,3),
  (ii)  zero on pure gauge h = k(.)xi for every xi,
  (iii) closed: k ^ M(h) = 0 for every h,
and check that the space (i) is exactly span{P(k), Q(k)} (P = k ^ (hk), Q = eps(k, hk)), that (i)+(ii)+(iii) is
span{P(k)} on the cone and 0 off it. Basis of so(1,3): L = eta A, A antisymmetric (a different basis from the NOTE's
script); covector action C = -L^T. The linear system is built with Kronecker products and solved exactly (rationals).
Several null k (different directions), one timelike, one spacelike. Also: dim of the stabiliser algebra.
Run: python r4_stabiliser.py > r4_stabiliser_output.txt
"""
import itertools

import sympy as sp

ETA = sp.diag(-1, 1, 1, 1)
SYM = [(a, b) for a in range(4) for b in range(a, 4)]
ALT = list(itertools.combinations(range(4), 2))
RES = []


def rep(name, ok, detail=''):
    RES.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  | {detail}" if detail else ''), flush=True)


def so13():
    out = []
    for i, j in ALT:
        A = sp.zeros(4, 4)
        A[i, j], A[j, i] = 1, -1
        L = ETA * A
        assert L.T * ETA + ETA * L == sp.zeros(4, 4)
        out.append(L)
    return out


def stabiliser(k):
    Ls = so13()
    c = sp.symbols('c0:6')
    Lc = sp.zeros(4, 4)
    for ci, Li in zip(c, Ls):
        Lc += ci * Li
    eqs = list(-Lc.T * k)
    A = sp.Matrix([[sp.diff(q, ci) for ci in c] for q in eqs])
    ns = A.nullspace()
    return [-(sum((v[i] * Ls[i] for i in range(6)), sp.zeros(4, 4))).T for v in ns]


def Esym(i):
    a, b = SYM[i]
    M = sp.zeros(4, 4)
    M[a, b] = M[b, a] = 1
    return M


def vsym(h):
    return sp.Matrix([h[a, b] for a, b in SYM])


def valt(F):
    return sp.Matrix([F[a, b] for a, b in ALT])


def Malt(x):
    F = sp.zeros(4, 4)
    for n, (a, b) in enumerate(ALT):
        F[a, b], F[b, a] = x[n], -x[n]
    return F


def rho_sym(C):
    return sp.Matrix.hstack(*[vsym(C * Esym(i) + Esym(i) * C.T) for i in range(10)])


def rho_alt(C):
    cols = []
    for n in range(6):
        x = sp.zeros(6, 1)
        x[n] = 1
        F = Malt(x)
        cols.append(valt(C * F + F * C.T))
    return sp.Matrix.hstack(*cols)


def map_of(fun, k):
    return sp.Matrix.hstack(*[valt(fun(Esym(i), k)) for i in range(10)])     # 6 x 10


def P(h, k):
    u = h * ETA * k
    return k * u.T - u * k.T


def Q(h, k):
    ku, uu = ETA * k, ETA * (h * ETA * k)
    return sp.Matrix(4, 4, lambda a, b: sum(sp.LeviCivita(a, b, c, d) * ku[c] * uu[d] for c in range(4)
                                            for d in range(4)))


def vec(M):          # column-major vec of a 6 x 10 matrix
    return sp.Matrix([M[i, j] for j in range(M.shape[1]) for i in range(M.shape[0])])


def system(k):
    I6, I10 = sp.eye(6), sp.eye(10)
    rows_i = []
    for C in stabiliser(k):
        # M rho_sym(C) - rho_alt(C) M = 0  <=>  (rho_sym^T kron I6 - I10 kron rho_alt) vec M = 0
        rows_i.append(sp.kronecker_product(rho_sym(C).T, I6) - sp.kronecker_product(I10, rho_alt(C)))
    Ai = sp.Matrix.vstack(*rows_i)
    rows_ii = []
    for j in range(4):
        xi = sp.zeros(4, 1)
        xi[j] = 1
        g = vsym(k * xi.T + xi * k.T).T                 # 1 x 10
        rows_ii.append(sp.kronecker_product(g, I6))     # M g^T = 0 for this xi
    Aii = sp.Matrix.vstack(*rows_ii)
    rows_iii = []
    for i in range(10):
        # k ^ M(E_i) = 0; M(E_i) = column i of M; three-form components linear in that column
        for a, b, c in itertools.combinations(range(4), 3):
            row = sp.zeros(1, 60)
            for (p_, q_), sign, kk in (((b, c), 1, k[a]), ((c, a), 1, k[b]), ((a, b), 1, k[c])):
                if p_ < q_:
                    n = ALT.index((p_, q_))
                    row[0, 6 * i + n] += kk
                else:
                    n = ALT.index((q_, p_))
                    row[0, 6 * i + n] -= kk
            rows_iii.append(row)
    Aiii = sp.Matrix.vstack(*rows_iii)
    return Ai, Aii, Aiii


def qrank(M):
    """Exact rank over QQ via DomainMatrix (sympy's generic Matrix.rank was too slow for one null k; same equations)."""
    from sympy.polys.matrices import DomainMatrix
    from sympy import QQ
    return DomainMatrix.from_Matrix(M).convert_to(QQ).rank()


def dims(k):
    Ai, Aii, Aiii = system(k)
    d1 = 60 - qrank(Ai)
    d2 = 60 - qrank(sp.Matrix.vstack(Ai, Aii))
    A3 = sp.Matrix.vstack(Ai, Aii, Aiii)
    d3 = 60 - qrank(A3)
    vP, vQ = vec(map_of(P, k)), vec(map_of(Q, k))
    PQ_in_i = (Ai * vP == sp.zeros(Ai.shape[0], 1)) and (Ai * vQ == sp.zeros(Ai.shape[0], 1))
    PQ_rank = qrank(sp.Matrix.hstack(vP, vQ))
    P_in_3 = A3 * vP == sp.zeros(A3.shape[0], 1)
    return d1, d2, d3, PQ_in_i, PQ_rank, P_in_3, len(stabiliser(k))


cases = {'null A': sp.Matrix([-1, 0, 0, 1]), 'null B': sp.Matrix([-5, 3, 4, 0]), 'null C': sp.Matrix([-3, 1, 2, 2]),
         'null past': sp.Matrix([3, -1, 2, 2]), 'timelike': sp.Matrix([-2, 1, 0, 0]),
         'spacelike': sp.Matrix([1, 0, 2, -1])}
for name, k in cases.items():
    k2 = (k.T * ETA * k)[0]
    d1, d2, d3, inI, rPQ, P3, ds = dims(k)
    if k2 == 0:
        ok = (ds, d1, d2, d3) == (3, 2, 2, 1) and inI and rPQ == 2 and P3
        rep(f'R-L6a {name} k = {list(k)}: stabiliser dim 3 (E(2)); equivariant maps = span{{P,Q}} (dim 2); '
            f'gauge-invariant 2; closed 1 = span{{P}}', ok, f'stab {ds}; dims {d1}, {d2}, {d3}; P,Q in (i): {inI}, '
                                                             f'rank {rPQ}; P solves all: {P3}')
    else:
        ok = (ds, d1, d2, d3) == (3, 2, 0, 0) and inI and rPQ == 2
        rep(f'R-L6b {name} k = {list(k)} (k^2 = {k2}): stabiliser dim 3; equivariant = span{{P,Q}} (dim 2); '
            f'gauge-invariant 0; closed 0', ok, f'stab {ds}; dims {d1}, {d2}, {d3}; P,Q in (i): {inI}, rank {rPQ}')

print()
print(f'{sum(RES)}/{len(RES)} checks passed')
