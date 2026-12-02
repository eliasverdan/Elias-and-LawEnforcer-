"""s2_lib.py - shared exact routines for Test SEL, question S2 (filter D), 20 Nov 2026.
Own code; nsa_lib.py (Stage I) is imported only by the control script for cross-checks.

CONVENTIONS (fixed before any run)
  mu dg/dmu = -b g^3 / (16 pi^2);  b > 0 <=> asymptotically free.
  b = (11/3) C2(G) - (2/3) sum_Weyl T(R) - (1/3) sum_complex-scalars T(R)   [a real scalar multiplet counts 1/6 T]
  T(fundamental of SU(N)) = 1/2;  C2(SU(N)) = N.
  1/alpha(mu) = 1/alpha(m_R) + (b / 2 pi) ln(mu / m_R).  For b < 0 the one-loop pole is at
  ln(Lambda_pole / m_R) = 2 pi / (|b| alpha(m_R)).
  Irreducible of SU(4) x SU(2)_L x SU(2)_R: ((a,b,c), m, n): Dynkin labels and the two SU(2) dimensions.
  T_4 = T(R) m n;  T_L = dim(R) n t(m);  T_R = dim(R) m t(n);  t(m) = m (m^2 - 1) / 12  (t(2) = 1/2, t(3) = 2).
  G_PS = quotient by (-1,-1,-1): quadrality + (m-1) + (n-1) even. c = (-1_4,1,1) = -1 <=> quadrality odd.
  SU(4) index by two routes: Casimir formula, and Tr h^2 on the character from the Jacobi-Trudi determinant
  (one-parameter subgroup h = diag(5,1,-2,-4)); anomaly A(R) = Tr_R h^3 / Tr_4 h^3 from the same character.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from collections import defaultdict
import math

HVEC = (5, 1, -2, -4)
SHIFT = 5


def su4_dim(d):
    a, b, c = d
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12


def quad(d):
    return (d[0] + 2 * d[1] + 3 * d[2]) % 4


def su4_index_casimir(d):
    a, b, c = d
    l = (a + b + c, b + c, c, 0)
    N = 4
    s = sum(Fr(l[i] * (l[i] - 2 * (i + 1) + N + 1)) for i in range(N)) - Fr(sum(l) ** 2, N)
    C2 = s / 2
    return su4_dim(d) * C2 / 15


# ---- polynomials in one variable as dict exponent -> coefficient
def pmul(p, q):
    r = defaultdict(int)
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            r[e1 + e2] += c1 * c2
    return {e: c for e, c in r.items() if c}


def padd(p, q, s=1):
    r = defaultdict(int)
    for e, c in p.items():
        r[e] += c
    for e, c in q.items():
        r[e] += s * c
    return {e: c for e, c in r.items() if c}


@lru_cache(maxsize=None)
def hk(k):
    """complete homogeneous symmetric polynomial h_k in y_i = t^(HVEC_i + SHIFT), as a polynomial in t"""
    if k < 0:
        return ()
    if k == 0:
        return ((0, 1),)
    exps = [h + SHIFT for h in HVEC]
    cur = {0: 1}
    # h_k = coefficient extraction: iterate variables, degree-bounded
    table = [defaultdict(int) for _ in range(k + 1)]
    table[0][0] = 1
    for e in exps:
        new = [defaultdict(int) for _ in range(k + 1)]
        for deg in range(k + 1):
            for ex, cf in table[deg].items():
                for j in range(0, k - deg + 1):
                    new[deg + j][ex + j * e] += cf
        table = new
    return tuple(sorted(table[k].items()))


@lru_cache(maxsize=None)
def su4_character(d):
    """dict: value of h on a weight -> multiplicity (Jacobi-Trudi, 3x3 determinant)"""
    a, b, c = d
    l = (a + b + c, b + c, c)
    M = [[dict(hk(l[i] - i + j)) for j in range(3)] for i in range(3)]
    det = {}
    for perm, sgn in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        term = {0: 1}
        for i in range(3):
            term = pmul(term, M[i][perm[i]])
            if not term:
                break
        if term:
            det = padd(det, term, sgn)
    tot = sum(l)
    out = {e - SHIFT * tot: m for e, m in det.items()}
    assert all(m > 0 for m in out.values()) and sum(out.values()) == su4_dim(d), d
    return out


@lru_cache(maxsize=None)
def su4_index(d):
    ch = su4_character(d)
    t = Fr(sum(m * x * x for x, m in ch.items()), 2 * sum(h * h for h in HVEC))
    assert t == su4_index_casimir(d), d
    return t


@lru_cache(maxsize=None)
def su4_anom(d):
    ch = su4_character(d)
    q = Fr(sum(m * x ** 3 for x, m in ch.items()), sum(h ** 3 for h in HVEC))
    assert q.denominator == 1, d
    return int(q)


def t2(m):
    return Fr(m * (m * m - 1), 12)


def dim(rep):
    return su4_dim(rep[0]) * rep[1] * rep[2]


def conj(rep):
    (a, b, c), m, n = rep
    return ((c, b, a), m, n)


def swapLR(rep):
    return (rep[0], rep[2], rep[1])


def allowed(rep):
    return (quad(rep[0]) + rep[1] + rep[2]) % 2 == 0


def cminus(rep):
    return quad(rep[0]) % 2 == 1


def anom(rep):
    return su4_anom(rep[0]) * rep[1] * rep[2]


def indices(rep):
    """(T_4, T_L, T_R) of one Weyl fermion (or complex scalar) in rep"""
    d, m, n = rep
    return (su4_index(d) * m * n, su4_dim(d) * n * t2(m), su4_dim(d) * m * t2(n))


CADJ = (Fr(4), Fr(2), Fr(2))


def beta(fermions=(), cscalars=(), rscalars=()):
    """fermions, cscalars, rscalars: iterables of (rep, multiplicity). Returns (b_4, b_L, b_R) exactly."""
    b = [Fr(11, 3) * c for c in CADJ]
    for lst, w in ((fermions, Fr(2, 3)), (cscalars, Fr(1, 3)), (rscalars, Fr(1, 6))):
        for rep, k in lst:
            T = indices(rep)
            for i in range(3):
                b[i] -= w * k * T[i]
    return tuple(b)


def su4_irreps(dmax):
    out = []
    a = 0
    while su4_dim((a, 0, 0)) <= dmax:
        b = 0
        while su4_dim((a, b, 0)) <= dmax:
            c = 0
            while su4_dim((a, b, c)) <= dmax:
                out.append((a, b, c))
                c += 1
            b += 1
        a += 1
    return out


def cminus_irreps(dmax):
    out = []
    for d in su4_irreps(dmax):
        if quad(d) % 2 == 0:
            continue
        dd = su4_dim(d)
        for m in range(1, dmax // dd + 1):
            for n in range(1, dmax // (dd * m) + 1):
                rep = (d, m, n)
                if allowed(rep):
                    out.append(rep)
    out.sort(key=lambda r: (dim(r), r))
    return out


def enumerate_sets(reps, dmax, extra_ok=None):
    """All multisets of reps (never an irreducible together with its conjugate; reps contain no self-conjugate
    one) with total dimension <= dmax and SU(4)^3 = 0. Returns list of (multiset, dim); multiset = tuple of
    (rep, k) in the order of reps. extra_ok(partial totals) may prune (used by the finite proof search)."""
    reps = sorted(reps, key=lambda r: (dim(r), r))
    n = len(reps)
    dims = [dim(r) for r in reps]
    an = [anom(r) for r in reps]
    pos = {r: i for i, r in enumerate(reps)}
    cj = [pos.get(conj(r), -1) for r in reps]
    assert all(conj(r) != r for r in reps)
    out = []
    chosen = [0] * n
    stack = []

    def go(i, d, A):
        if i == n:
            return
        # skip rep i
        go(i + 1, d, A)
        if cj[i] >= 0 and chosen[cj[i]]:
            return
        k = 0
        while d + (k + 1) * dims[i] <= dmax:
            k += 1
            chosen[i] = k
            stack.append((reps[i], k))
            AA = A + k * an[i]
            if AA == 0:
                out.append((tuple(stack), d + k * dims[i]))
            go(i + 1, d + k * dims[i], AA)
            stack.pop()
        chosen[i] = 0

    import sys
    sys.setrecursionlimit(10000)
    go(0, 0, 0)
    return out


_NAMES = {(1, 0, 0): '4', (0, 0, 1): '4b', (1, 1, 0): '20', (0, 1, 1): '20b', (3, 0, 0): "20''", (0, 0, 3): "20''b",
          (2, 0, 1): '36', (1, 0, 2): '36b', (0, 1, 0): '6', (2, 0, 0): '10', (0, 0, 2): '10b', (1, 0, 1): '15',
          (0, 0, 0): '1'}


def label(rep):
    d = rep[0]
    nm = _NAMES.get(d, f"{su4_dim(d)}{list(d)}")
    return f"({nm},{rep[1]},{rep[2]})"


def show(multi):
    return " + ".join((f"{k} " if k > 1 else "") + label(r) for r, k in multi)


F16 = ((((1, 0, 0), 2, 1), 1), (((0, 0, 1), 1, 2), 1))
F16C = ((((1, 0, 0), 1, 2), 1), (((0, 0, 1), 2, 1), 1))


def family_k(multi):
    """k if multi is k copies of the 16 or of its conjugate (L<->R image), else 0"""
    md = dict(multi)
    for S in (F16, F16C):
        r1, r2 = S[0][0], S[1][0]
        if set(md) == {r1, r2} and md[r1] == md[r2]:
            return md[r1]
    return 0


def pole_ratio_ln(b, ainv):
    """ln(Lambda_pole/m_R) for the three factors; math.inf where b >= 0"""
    return tuple(math.inf if bb >= 0 else 2 * math.pi * ai / float(-bb) for bb, ai in zip(b, ainv))
