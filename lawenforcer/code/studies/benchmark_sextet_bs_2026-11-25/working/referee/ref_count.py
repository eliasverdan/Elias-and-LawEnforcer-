"""Referee BS: independent count of real quartic invariants (own code, no project imports).
Method: Weyl integration with the full root product prod_{all roots}(1 - e^alpha) / |W| (not the Racah-Speiser
shift sum used by fg_fields.count). Real quartic invariants = invariants of Sym^4(V + V*), graded by
(U(1)_X, PQ, sextet number). Fields: R (10,1,3), L (10,3,1), P (1,2,2), S (15,2,2), X (6,1,1).
Gradings: XCH R=L=1 (X variable), PQ R0 L2 P1 S1 X0, sextet number X=1."""
import itertools, sys
from collections import Counter, defaultdict
from fractions import Fraction

def e(i):
    return tuple(1 if k == i else 0 for k in range(4))

def add(*vs):
    return tuple(sum(x) for x in zip(*vs))

def su4norm(w):          # SU(4) weight mod (1,1,1,1)
    return tuple(w[i] - w[3] for i in range(3))

def weights(content, xchX=0, pqX=0):
    XCH = {'R': 1, 'L': 1, 'P': 0, 'S': 0, 'X': xchX}
    PQ = {'R': 0, 'L': 2, 'P': 1, 'S': 1, 'X': pqX}
    W = []
    for nm in content:
        g = (XCH[nm], PQ[nm], 1 if nm == 'X' else 0)
        if nm in ('R', 'L'):
            for i in range(4):
                for j in range(i, 4):
                    c = su4norm(add(e(i), e(j)))
                    for m in (2, 0, -2):
                        W.append(c + ((0, m) if nm == 'R' else (m, 0)) + g)
        elif nm == 'P':
            for a in (1, -1):
                for b in (1, -1):
                    W.append((0, 0, 0, a, b) + g)
        elif nm == 'S':
            ad = [su4norm(tuple(x - y for x, y in zip(e(i), e(j)))) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0)] * 3
            for c in ad:
                for a in (1, -1):
                    for b in (1, -1):
                        W.append(c + (a, b) + g)
        elif nm == 'X':
            for i in range(4):
                for j in range(i + 1, 4):
                    W.append(su4norm(add(e(i), e(j))) + (0, 0) + g)
    return W + [tuple(-x for x in w) for w in W]

def char_sym4(W):
    D1 = Counter(W)
    def sc(D, k): return Counter({tuple(k * x for x in w): m for w, m in D.items()})
    def conv(A, B):
        o = Counter()
        for a, ma in A.items():
            for b, mb in B.items():
                o[tuple(x + y for x, y in zip(a, b))] += ma * mb
        return o
    p1 = D1; p2 = sc(D1, 2); p3 = sc(D1, 3); p4 = sc(D1, 4)
    p11 = conv(p1, p1)
    return p1, p2, p3, p4, p11, conv

def root_product():
    roots = []
    for i in range(4):
        for j in range(4):
            if i != j:
                roots.append(su4norm(tuple(x - y for x, y in zip(e(i), e(j)))) + (0, 0))
    roots += [(0, 0, 0, 2, 0), (0, 0, 0, -2, 0), (0, 0, 0, 0, 2), (0, 0, 0, 0, -2)]
    P = Counter({(0,) * 5: 1})
    for r in roots:
        Q = Counter()
        for w, m in P.items():
            Q[w] += m
            Q[tuple(x + y for x, y in zip(w, r))] -= m
        P = Counter({k: v for k, v in Q.items() if v})
    return P, 24 * 2 * 2

def count(content, grade_filter, xchX=0, pqX=0):
    """number of real quartic invariants with grade (XCH, PQ, sx) satisfying grade_filter, returned per grade."""
    W = weights(content, xchX, pqX)
    p1, p2, p3, p4, p11, conv = char_sym4(W)
    P, nW = root_product()
    # coefficient of the Sym^4 character at weight mu (5 gauge + 3 grades)
    idx11 = defaultdict(list)
    for w, m in p11.items():
        idx11[w[5:]].append((w, m))
    def coef(mu):
        s = 0
        for a, ma in p11.items():
            b = tuple(x - y for x, y in zip(mu, a))
            mb = p11.get(b)
            if mb: s += ma * mb
        t2 = 0
        for a, ma in p11.items():
            b = tuple(x - y for x, y in zip(mu, a)); mb = p2.get(b)
            if mb: t2 += ma * mb
        t22 = 0
        for a, ma in p2.items():
            b = tuple(x - y for x, y in zip(mu, a)); mb = p2.get(b)
            if mb: t22 += ma * mb
        t13 = 0
        for a, ma in p1.items():
            b = tuple(x - y for x, y in zip(mu, a)); mb = p3.get(b)
            if mb: t13 += ma * mb
        return Fraction(s + 6 * t2 + 3 * t22 + 8 * t13 + 6 * p4.get(mu, 0), 24)
    g1 = sorted(set(w[5:] for w in p1))
    grades = set(tuple(sum(z) for z in zip(*c)) for c in itertools.combinations_with_replacement(g1, 4))
    out = {}
    for gr in sorted(grades):
        if not grade_filter(gr):
            continue
        tot = Fraction(0)
        for w, m in P.items():
            mu = tuple(-x for x in w) + gr
            tot += m * coef(mu)
        tot /= nW
        if tot:
            out[gr] = tot
    return out

if __name__ == '__main__':
    neutral = lambda gr: gr[0] == 0 and gr[2] == 0
    r4 = count(['R', 'L', 'P', 'S'], neutral)
    print('RLPS, U(1)_X neutral, by PQ grade:', {k[1]: int(v) for k, v in r4.items()}, 'total', int(sum(r4.values())), flush=True)
    r5 = count(['R', 'L', 'P', 'S', 'X'], neutral)
    print('RLPSX, U(1)_X neutral, sextet number 0, by PQ grade:', {k[1]: int(v) for k, v in r5.items()},
          'total', int(sum(r5.values())), flush=True)
    d = {k[1]: int(r5[k] - r4.get(k, 0)) for k in r5}
    print('  sextet terms by PQ grade:', d, ' PQ-neutral', d.get(0, 0), ' PQ-charged', sum(v for k, v in d.items() if k != 0), flush=True)
    # what the sextet-number restriction removes (one sextet), for X with U(1)_X charge 0 (code) and 1 (126-like)
    for xq in (0, 1):
        rr = count(['R', 'L', 'P', 'S', 'X'], lambda gr: gr[0] == 0 and gr[2] != 0, xchX=xq)
        print(f'X with U(1)_X = {xq}: U(1)_X-neutral invariants with sextet number != 0, by (PQ, sextet number):',
              {(k[1], k[2]): int(v) for k, v in rr.items()}, 'total', int(sum(rr.values())), flush=True)
