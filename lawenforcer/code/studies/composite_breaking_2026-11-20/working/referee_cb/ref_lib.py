"""ref_lib.py - referee's own group data for Scoping CB (20 Nov 2026). No code of the authors is imported.
SU(4) irreducibles from Gelfand-Tsetlin patterns (weights as occupation numbers n1..n4), exact rationals.
Conventions: T(4) = 1/2, A(4) = 1; SU(2) index of the m-dimensional irrep m(m^2-1)/12.
PS irrep = (a, b, c, m, n): SU(4) Dynkin labels [a,b,c], SU(2)_L dimension m, SU(2)_R dimension n.
Quotient G_PS = (SU(4) x SU(2) x SU(2))/Z2: quadrality + m + n even.  c = (-1)^quadrality.
"""
from fractions import Fraction as Fr
from collections import Counter
from functools import lru_cache
from itertools import product


def su4_dim(a, b, c):
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12


def _interlace(row):
    """all rows of length len(row)-1 interlacing with row (non-increasing)"""
    ranges = [range(row[i + 1], row[i] + 1) for i in range(len(row) - 1)]
    return product(*ranges)


@lru_cache(maxsize=None)
def su4_weights(a, b, c):
    top = (a + b + c, b + c, c, 0)
    out = Counter()
    for r3 in _interlace(top):
        for r2 in _interlace(r3):
            for r1 in _interlace(r2):
                s4, s3, s2, s1 = sum(top), sum(r3), sum(r2), sum(r1)
                out[(s1, s2 - s1, s3 - s2, s4 - s3)] += 1
    assert sum(out.values()) == su4_dim(a, b, c)
    return out


@lru_cache(maxsize=None)
def su4_T(a, b, c):
    w = su4_weights(a, b, c)
    return sum(Fr(k[0] - k[1], 2) ** 2 * v for k, v in w.items())


@lru_cache(maxsize=None)
def su4_A(a, b, c):
    w = su4_weights(a, b, c)
    return Fr(sum((k[0] + k[1] + k[2] - 3 * k[3]) ** 3 * v for k, v in w.items()), -24)


@lru_cache(maxsize=None)
def su4_C2(a, b, c):
    return su4_T(a, b, c) * 15 / su4_dim(a, b, c)


def quad(a, b, c):
    return (a + 2 * b + 3 * c) % 4


def su2_T(m):
    return Fr(m * (m * m - 1), 12)


def su2_C2(m):
    return Fr(m * m - 1, 4)


def ps_allowed(r):
    a, b, c, m, n = r
    return (quad(a, b, c) + m + n) % 2 == 0


def ps_dim(r):
    a, b, c, m, n = r
    return su4_dim(a, b, c) * m * n


def ps_T(r):
    a, b, c, m, n = r
    d = su4_dim(a, b, c)
    return (su4_T(a, b, c) * m * n, d * n * su2_T(m), d * m * su2_T(n))


def ps_A(r):
    a, b, c, m, n = r
    return su4_A(a, b, c) * m * n


def ps_conj(r):
    a, b, c, m, n = r
    return (c, b, a, m, n)


def ps_c(r):
    return -1 if quad(*r[:3]) % 2 else +1


NAMES = {(0, 0, 0): '1', (1, 0, 0): '4', (0, 0, 1): '4b', (0, 1, 0): '6', (2, 0, 0): '10', (0, 0, 2): '10b',
         (1, 0, 1): '15', (1, 1, 0): '20', (0, 1, 1): '20b', (0, 2, 0): "20'", (3, 0, 0): "20''", (0, 0, 3): "20''b",
         (2, 0, 1): '36', (1, 0, 2): '36b'}


def nm(r):
    a, b, c, m, n = r
    return '(%s,%d,%d)' % (NAMES.get((a, b, c), '[%d%d%d]' % (a, b, c)), m, n)


def sm_character(r):
    """restriction of a PS irrep to the maximal torus of G_SM: Counter over (su3 weight (2), 2*T3L, 6*Y).
    4 = 3(B-L = 1/3) + 1(B-L = -1); Y = T3R + (B-L)/2."""
    a, b, c, m, n = r
    out = Counter()
    for w, mult in su4_weights(a, b, c).items():
        bl3 = w[0] + w[1] + w[2] - 3 * w[3]            # 3 (B-L)
        for tl in range(-(m - 1), m, 2):               # 2 T3L
            for tr in range(-(n - 1), n, 2):           # 2 T3R
                out[(w[0] - w[2], w[1] - w[2], tl, 3 * tr + bl3)] += mult     # 6Y = 3(2T3R) + 3(B-L)
    return out


if __name__ == '__main__':
    for lab, nmx in sorted(NAMES.items(), key=lambda x: su4_dim(*x[0])):
        print(nmx, su4_dim(*lab), 'T', su4_T(*lab), 'A', su4_A(*lab), 'C2', su4_C2(*lab), 'q', quad(*lab))
