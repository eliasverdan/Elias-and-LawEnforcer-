# rk_lib.py -- referee KQ (20 Nov 2026).  Independent engine for homogeneous Dirac indices on
#   Q4 = Gr_2(C^4) = SU(4)/S(U(2)xU(2))  (= SO(6)/(SO(2)xSO(4)), oriented two-planes of R^6)
#   X  = Gr_2(R^6) = Q4 / (A -> A-perp)    (unoriented two-planes).
# Written WITHOUT reading kindex_lib.py's algorithms into it: different group picture (SU(4), not SO(6)),
# different coordinates (GL4 weights, scaled to sum zero), different branching method (Gelfand-Tsetlin
# patterns + greedy peeling of U(2)xU(2) characters), and NO use of Bott's closed formula.  The index is
# computed only from Frobenius reciprocity:
#     mult of V_lam in ind(D x E) = dim Hom_H0(V_lam, E (x) S+) - dim Hom_H0(V_lam, E (x) S-),
# which is exact for any G-invariant operator (each isotypic piece is a map of finite-dimensional spaces).
#
# Coordinates: an SU(4) weight w (integer 4-tuple, defined mod (1,1,1,1)) is stored as
#     W4(w) = 4 w - (sum w)(1,1,1,1)      (integer, sum zero, injective on the quotient).
# H0 = S(U(2)xU(2)): blocks A = span(e1,e2) (the point of Gr_2(C^4)), B = span(e3,e4).
# Holomorphic tangent space of Q4 at A: Hom(A,B) = A* (x) B, weights eps_j - eps_i (i in A, j in B).
# Spinors of m (complex orientation): S+ - S- = e^{rho_m} prod_beta (1 - e^{-beta}),
#                                     S+ + S- = e^{rho_m} prod_beta (1 + e^{-beta}),  rho_m = half sum of beta.
# The deck map of Q4 -> X (A -> A-perp) normalises H0 and acts on the torus by the block swap
#     sigma: (w1,w2,w3,w4) -> (w3,w4,w1,w2)     (an even permutation).
import itertools
from collections import defaultdict
from fractions import Fraction

def W4(w):
    s = sum(w)
    return tuple(4 * x - s for x in w)

def cadd(f, g, c=1):
    h = dict(f)
    for k, v in g.items():
        h[k] = h.get(k, 0) + c * v
        if h[k] == 0:
            del h[k]
    return h

def cmul(f, g):
    h = defaultdict(int)
    for k1, v1 in f.items():
        for k2, v2 in g.items():
            h[tuple(a + b for a, b in zip(k1, k2))] += v1 * v2
    return {k: v for k, v in h.items() if v != 0}

def cscale(f, c):
    return {k: c * v for k, v in f.items() if c * v != 0}

def cdim(f):
    return sum(f.values())

def csigma(f):
    return {(k[2], k[3], k[0], k[1]): v for k, v in f.items()}

def cprod(fs):
    out = {(0, 0, 0, 0): 1}
    for f in fs:
        out = cmul(out, f)
    return out

def ext2(f):
    """second exterior power of a genuine character (non-negative multiplicities)"""
    ws = []
    for k, v in f.items():
        assert v > 0
        ws += [k] * v
    out = defaultdict(int)
    for i, j in itertools.combinations(range(len(ws)), 2):
        out[tuple(a + b for a, b in zip(ws[i], ws[j]))] += 1
    return dict(out)

def sym2(f):
    ws = []
    for k, v in f.items():
        assert v > 0
        ws += [k] * v
    out = defaultdict(int)
    for i, j in itertools.combinations_with_replacement(range(len(ws)), 2):
        out[tuple(a + b for a, b in zip(ws[i], ws[j]))] += 1
    return dict(out)

# ---------------- SU(4) irreducibles via Gelfand-Tsetlin patterns ----------------
_gt = {}
def su4_char(lam):
    """lam = partition (l1 >= l2 >= l3 >= 0); returns W4-character of the SU(4) irrep"""
    lam = tuple(lam) + (0,) * (4 - len(lam))
    if lam in _gt:
        return _gt[lam]
    out = defaultdict(int)
    def below(top):
        return itertools.product(*[range(top[i + 1], top[i] + 1) for i in range(len(top) - 1)])
    for r3 in below(lam):
        for r2 in below(r3):
            for r1 in below(r2):
                w = (sum(r1), sum(r2) - sum(r1), sum(r3) - sum(r2), sum(lam) - sum(r3))
                out[W4(w)] += 1
    _gt[lam] = dict(out)
    return _gt[lam]

def su4_dim(lam):
    lam = tuple(lam) + (0,) * (4 - len(lam))
    num = Fraction(1)
    for i in range(4):
        for j in range(i + 1, 4):
            num *= Fraction(lam[i] - lam[j] + j - i, j - i)
    return int(num)

def dynkin(lam):
    lam = tuple(lam) + (0,) * (4 - len(lam))
    return (lam[0] - lam[1], lam[1] - lam[2], lam[2] - lam[3])

def lname(lam):
    return '%d[%d,%d,%d]' % ((su4_dim(lam),) + dynkin(lam))

def partitions(lmax):
    return [(a, b, c) for a in range(lmax + 1) for b in range(a + 1) for c in range(b + 1)]

# ---------------- H0 = S(U(2)xU(2)) characters and greedy decomposition ----------------
def h0_char(hw):
    """W4-character of the H0-irrep with W4 highest weight hw (hw0 >= hw1, hw2 >= hw3)"""
    a = (hw[0] - hw[1]) // 4
    b = (hw[2] - hw[3]) // 4
    assert hw[0] >= hw[1] and hw[2] >= hw[3] and (hw[0] - hw[1]) % 4 == 0 and (hw[2] - hw[3]) % 4 == 0
    return {(hw[0] - 4 * k, hw[1] + 4 * k, hw[2] - 4 * l, hw[3] + 4 * l): 1
            for k in range(a + 1) for l in range(b + 1)}

def _height(v):
    return (v[0] - v[1]) + (v[2] - v[3])

def h0_decomp(ch):
    """greedy peeling in order of decreasing height: a weight that still carries a non-zero coefficient
    when it is reached is a highest weight (all higher weights are already cleared); remove that irrep."""
    import heapq
    cur = defaultdict(int, ch)
    heap = [(-_height(w), w) for w in cur]
    heapq.heapify(heap)
    done = set()
    out = {}
    while heap:
        _, w = heapq.heappop(heap)
        if w in done:
            continue
        done.add(w)
        m = cur.get(w, 0)
        if m == 0:
            continue
        assert w[0] >= w[1] and w[2] >= w[3], ('non-dominant top weight', w)
        out[w] = m
        for v in h0_char(w):
            cur[v] -= m
            if v not in done:
                heapq.heappush(heap, (-_height(v), v))
    assert all(c == 0 for c in cur.values()), 'peeling left a residue'
    return out

def h0_hw(alpha, beta):
    """W4 highest weight of U(alpha) x U(beta) restricted to S(U(2)xU(2)); alpha, beta integer pairs"""
    return W4((alpha[0], alpha[1], beta[0], beta[1]))

def h0_dim(hw):
    return ((hw[0] - hw[1]) // 4 + 1) * ((hw[2] - hw[3]) // 4 + 1)

def h0_sigma(hw):
    return (hw[2], hw[3], hw[0], hw[1])

# ---------------- basic bundles (as H0-characters) ----------------
def wt(*w):
    return W4(w)

EPS = [wt(1, 0, 0, 0), wt(0, 1, 0, 0), wt(0, 0, 1, 0), wt(0, 0, 0, 1)]
BETA = [tuple(a - b for a, b in zip(EPS[j], EPS[i])) for i in (0, 1) for j in (2, 3)]   # eps_j - eps_i
RHO_M = tuple(sum(b[k] for b in BETA) // 2 for k in range(4))
assert all(sum(b[k] for b in BETA) % 2 == 0 for k in range(4))

def _spin(sign):
    out = defaultdict(int)
    for r in range(5):
        for I in itertools.combinations(range(4), r):
            w = tuple(RHO_M[k] - sum(BETA[i][k] for i in I) for k in range(4))
            if sign == 0:
                if r % 2 == 0: out[w] += 1          # S+
            elif sign == 1:
                if r % 2 == 1: out[w] += 1          # S-
    return dict(out)
SP = _spin(0)
SM = _spin(1)
SS = cadd(SP, SM)
SD = cadd(SP, SM, -1)
ONE = {(0, 0, 0, 0): 1}
DETA = {wt(1, 1, 0, 0): 1}
DETB = {wt(0, 0, 1, 1): 1}
GAMMA = cadd(DETA, DETB)                                           # tautological real plane, complexified
PERP = {wt(1, 0, 1, 0): 1, wt(1, 0, 0, 1): 1, wt(0, 1, 1, 0): 1, wt(0, 1, 0, 1): 1}   # A (x) B
TANG = cmul(GAMMA, PERP)                                           # T (x) C
FOUR = su4_char((1, 0, 0))
FOURB = su4_char((1, 1, 1))
SIX = su4_char((1, 1, 0))
FIFTEEN = su4_char((2, 1, 1))

# ---------------- the index by Frobenius reciprocity ----------------
_br = {}
def branch(lam):
    if lam not in _br:
        _br[lam] = h0_decomp(su4_char(lam))
    return _br[lam]

def pair(d1, d2):
    return sum(m * d2.get(k, 0) for k, m in d1.items())

def index_Q4(E, lmax=6, graded=None):
    """K-equivariant index on Q4 of D x E (E an H0-character, possibly virtual); dict lam -> multiplicity.
    graded: optional second twist used as the grading (default S+ - S-)."""
    g = SD if graded is None else graded
    dE = h0_decomp(cmul(E, g))
    out = {}
    for lam in partitions(lmax):
        m = pair(branch(lam), dE)
        if m:
            out[lam] = m
    return out

def hom_dims(lam, E):
    """(dim Hom_H0(V_lam, E (x) S+), dim Hom_H0(V_lam, E (x) S-))"""
    b = branch(lam)
    return pair(b, h0_decomp(cmul(E, SP))), pair(b, h0_decomp(cmul(E, SM)))

def halve(ind):
    assert all(v % 2 == 0 for v in ind.values()), ind
    return {k: v // 2 for k, v in ind.items()}

def istr(ind):
    if not ind:
        return '0'
    return ' '.join('%+d.%s' % (c, lname(l)) for l, c in sorted(ind.items(), key=lambda kv: (su4_dim(kv[0]), kv[0])))

def idim(ind):
    return sum(c * su4_dim(l) for l, c in ind.items())

def is_sigma_inv(E):
    return csigma(E) == E
