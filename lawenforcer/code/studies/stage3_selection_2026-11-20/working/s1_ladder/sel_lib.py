# sel_lib.py - shared routines for Test SEL, S1 (ladder). Exact integer/rational arithmetic only.
# Freudenthal weight multiplicities for A3 = su(4) and D5 = so(10); Weyl dimension formula;
# SU(4) cubic anomaly index from weights; branching D5 -> A3 x A1 x A1 and D5 -> sl2 x sl2 (Lorentz) by weights.
from fractions import Fraction as Fr
from functools import lru_cache
from collections import Counter
import itertools

def cartan(typ, n):
    C = [[0]*n for _ in range(n)]
    for i in range(n):
        C[i][i] = 2
    if typ == 'A':
        for i in range(n-1):
            C[i][i+1] = C[i+1][i] = -1
    elif typ == 'D':
        for i in range(n-2):
            C[i][i+1] = C[i+1][i] = -1
        C[n-3][n-1] = C[n-1][n-3] = -1
    return C

def inv_matrix(C):
    n = len(C)
    M = [[Fr(C[i][j]) for j in range(n)] + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        p = next(r for r in range(i, n) if M[r][i] != 0)
        M[i], M[p] = M[p], M[i]
        d = M[i][i]
        M[i] = [x/d for x in M[i]]
        for r in range(n):
            if r != i and M[r][i] != 0:
                f = M[r][i]
                M[r] = [a - f*b for a, b in zip(M[r], M[i])]
    return [row[n:] for row in M]

class Alg:
    def __init__(self, typ, n):
        self.typ, self.n = typ, n
        self.C = cartan(typ, n)
        self.Ci = inv_matrix(self.C)          # simply laced: metric on weights (Dynkin basis) = C^-1
        # positive roots in Dynkin basis
        roots = set(tuple(r) for r in self.C)
        frontier = set(roots)
        simple = [tuple(r) for r in self.C]
        while frontier:
            new = set()
            for r in frontier:
                for i, s in enumerate(simple):
                    # r + s is a root iff p - <r, s^vee> > 0 with p = length of s-string downward
                    p = 0
                    t = tuple(a - b for a, b in zip(r, s))
                    while t in roots:
                        p += 1
                        t = tuple(a - b for a, b in zip(t, s))
                    if p - r[i] > 0:
                        c = tuple(a + b for a, b in zip(r, s))
                        if c not in roots:
                            new.add(c)
            roots |= new
            frontier = new
        self.pos = sorted(roots)
        self.rho = tuple([1]*n)

    def ip(self, a, b):
        return sum(Fr(a[i])*self.Ci[i][j]*b[j] for i in range(self.n) for j in range(self.n))

    def dim(self, lam):
        num = Fr(1)
        lr = tuple(a + 1 for a in lam)
        for r in self.pos:
            num *= self.ip(lr, r) / self.ip(self.rho, r)
        assert num.denominator == 1
        return int(num)

    def weights(self, lam):
        return _weights(self, tuple(lam))

_cache = {}
def _weights(alg, lam):
    key = (alg.typ, alg.n, lam)
    if key in _cache:
        return _cache[key]
    n = alg.n
    simple = [tuple(r) for r in alg.C]
    # generate weights by level
    levels = [{lam}]
    seen = {lam}
    while True:
        nxt = set()
        for w in levels[-1]:
            for i in range(n):
                # can subtract alpha_i if w + k alpha_i chain allows: use p - q rule
                p = 0
                t = tuple(a + b for a, b in zip(w, simple[i]))
                while t in seen:
                    p += 1
                    t = tuple(a + b for a, b in zip(t, simple[i]))
                if p + w[i] > 0:
                    c = tuple(a - b for a, b in zip(w, simple[i]))
                    nxt.add(c)
        nxt -= seen
        if not nxt:
            break
        seen |= nxt
        levels.append(nxt)
    lr = tuple(a + b for a, b in zip(lam, alg.rho))
    nlr = alg.ip(lr, lr)
    mult = {lam: 1}
    for lev in levels[1:]:
        for w in lev:
            s = Fr(0)
            for r in alg.pos:
                k = 1
                while True:
                    t = tuple(a + k*b for a, b in zip(w, r))
                    if t not in mult:
                        break
                    s += mult[t] * alg.ip(t, r)
                    k += 1
            wr = tuple(a + b for a, b in zip(w, alg.rho))
            den = nlr - alg.ip(wr, wr)
            m = 2*s/den
            assert m.denominator == 1 and m > 0, (lam, w, m)
            mult[w] = int(m)
    assert sum(mult.values()) == alg.dim(lam), (lam, sum(mult.values()), alg.dim(lam))
    _cache[key] = mult
    return mult

A3 = Alg('A', 3)
D5 = Alg('D', 5)

def su4_dim(l):
    a, b, c = l
    return (a+1)*(b+1)*(c+1)*(a+b+2)*(b+c+2)*(a+b+c+3)//12

def su4_quadrality(l):
    return (l[0] + 2*l[1] + 3*l[2]) % 4

def su4_conj(l):
    return (l[2], l[1], l[0])

@lru_cache(None)
def su4_anomaly(l):
    # A(R) = sum_w q(w)^3 / (-24), q = charge under h = diag(1,1,1,-3); A(4) = 1 with 4 = (1,0,0)
    s = sum(m*(w[0] + 2*w[1] + 3*w[2])**3 for w, m in A3.weights(l).items())
    assert s % 24 == 0
    return -s//24

def su4_name(l):
    d = su4_dim(l)
    c = su4_conj(l)
    if l == c:
        return str(d)
    # barred = the one with larger last label than first (convention: 4 = (1,0,0))
    bar = l < c
    return f"{d}{'b' if bar else ''}[{l[0]}{l[1]}{l[2]}]"

# ---- D5 -> A3 x A1 x A1 ------------------------------------------------------------------------------------
def d5_orth(w):
    # Dynkin labels -> orthogonal coordinates (x1..x5), doubled to stay integral: returns 2x
    a1, a2, a3, a4, a5 = w
    x = [0]*5
    # omega1=e1, omega2=e1+e2, omega3=e1+e2+e3, omega4=(e1+e2+e3+e4-e5)/2, omega5=(e1+..+e5)/2
    for i in range(5):
        x[i] += 2*a1*(i < 1) + 2*a2*(i < 2) + 2*a3*(i < 3)
    for i in range(4):
        x[i] += a4 + a5
    x[4] += a5 - a4
    return tuple(x)

def d5_to_ps(w):
    # returns (su4 Dynkin labels, 2*J3_L, 2*J3_R)
    x = d5_orth(w)      # doubled
    x1, x2, x3, x4, x5 = x
    # D3 simple roots e1-e2, e2-e3, e2+e3 ; A3 chain: (e2-e3) - (e1-e2) - (e2+e3)
    l = ((x2 - x3)//2, (x1 - x2)//2, (x2 + x3)//2)
    return (l, (x4 - x5)//2, (x4 + x5)//2)

def d5_to_lorentz(w):
    # sl2 x sl2 weights (2*m1, 2*m2) with e1->(1,1), e2->(1,0), e3->(1,-1), e4->(0,1), e5->(0,0)
    # (the weights of (1,1)+(0,0) = Sym^2 of the vector); returns doubled m's as integers times 1/2 -> use x doubled
    x1, x2, x3, x4, x5 = d5_orth(w)   # = 2x
    return (x1 + x2 + x3, x1 - x3 + x4)   # = 2*m1, 2*m2

def ps_char(l, m, n):
    ch = Counter()
    for w, mu in A3.weights(l).items():
        for a in range(-(m-1), m, 2):
            for b in range(-(n-1), n, 2):
                ch[(w, a, b)] += mu
    return ch

def decompose_ps(char):
    """char: Counter of (su4 weight, 2J3L, 2J3R) -> multiplicity. Returns Counter of (l, m, n)."""
    ch = Counter(char)
    out = Counter()
    def height(k):
        w, a, b = k
        return A3.ip(w, A3.rho)*1000 + a + b   # dominant by rho-height
    while True:
        dom = [k for k, v in ch.items() if v != 0 and min(k[0]) >= 0 and k[1] >= 0 and k[2] >= 0]
        if not dom:
            assert all(v == 0 for v in ch.values())
            break
        # a highest weight: maximal in (rho-height of su4, a, b) lexicographic is not enough; use total height
        k = max(dom, key=lambda k: (A3.ip(k[0], A3.rho), k[1], k[2]))
        mult = ch[k]
        assert mult > 0
        irr = (k[0], k[1] + 1, k[2] + 1)
        out[irr] += mult
        for kk, v in ps_char(*irr).items():
            ch[kk] -= mult*v
    return out

def branch_d5_ps(lam):
    ch = Counter()
    for w, m in D5.weights(lam).items():
        ch[d5_to_ps(w)] += m
    return decompose_ps(ch)

def branch_d5_lorentz(lam):
    ch = Counter()
    for w, m in D5.weights(lam).items():
        ch[d5_to_lorentz(w)] += m
    out = Counter()
    while True:
        dom = [k for k, v in ch.items() if v != 0 and k[0] >= 0 and k[1] >= 0]
        if not dom:
            assert all(v == 0 for v in ch.values())
            break
        k = max(dom, key=lambda k: (k[0] + k[1], k[0]))
        mult = ch[k]
        assert mult > 0
        out[k] += mult     # (2j1, 2j2)
        for a in range(-k[0], k[0] + 1, 2):
            for b in range(-k[1], k[1] + 1, 2):
                ch[(a, b)] -= mult
    return out

def ps_conj(irr):
    l, m, n = irr
    return (su4_conj(l), m, n)

def ps_dim(irr):
    l, m, n = irr
    return su4_dim(l)*m*n

def ps_name(irr):
    l, m, n = irr
    return f"({su4_name(l)},{m},{n})"

def ps_allowed(irr):
    l, m, n = irr
    return (su4_quadrality(l) + (m - 1) + (n - 1)) % 2 == 0

def ps_c(irr):
    return -1 if su4_quadrality(irr[0]) % 2 else 1

def su4_irreps(maxdim):
    out = []
    B = 12
    for a in range(B):
        for b in range(B):
            for c in range(B):
                if su4_dim((a, b, c)) <= maxdim:
                    out.append((a, b, c))
    return out
