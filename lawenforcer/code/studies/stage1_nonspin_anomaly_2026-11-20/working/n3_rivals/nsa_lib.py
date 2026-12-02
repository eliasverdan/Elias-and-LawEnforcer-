"""nsa_lib.py - shared exact routines for Test NSA, question N3 (20 Nov 2026). Written independently of
minimal_matter_2026-11-17/working/mm_test.py (its Part C was not read; only its output file is compared).

Objects
  SU(4) irreducible: Dynkin labels (a,b,c); weights from semistandard tableaux (content = how often each of the four
  basis vectors of the fundamental occurs). Quadrality a + 2b + 3c mod 4. Conjugate (c,b,a).
  Irreducible of SU(4) x SU(2) x SU(2): (dyn, m, n), m and n the SU(2) dimensions.
  Allowed in G_PS = (SU(4) x SU(2) x SU(2))/<(-1,-1,-1)>: quadrality + (m-1) + (n-1) even.
  c = class of (-1,1,1): acts as (-1)^quadrality.
  Anomaly A(R): Tr_R(h^3)/Tr_4(h^3), h = diag(1,1,1,-3); exact integers.
  Witten index of SU(2) dimension m: T(m) = m(m^2-1)/6 (T(2) = 1).
  Homomorphisms SU(2) -> SU(4) x SU(2) x SU(2): (partition of 4, eL, eR), eL, eR in {2 (identity), 1 (trivial)}.
  Under such a homomorphism every vector gets a value of 2*J3; the isospin content follows from the J3 multiset.
  New-anomaly weight of isospin j = k + 1/2: I_j = k(k+1)(k+2)/3 (Wang-Wen-Witten eq. 2.18 as read on the ar5iv
  page); anomalous iff I_j/2 is odd, which is asserted below to be the same as j = 3/2 mod 4.
  Old (Witten) anomaly: j = 1/2 mod 2.
"""
from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache
import itertools


def su4_dim(d):
    a, b, c = d
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12


@lru_cache(maxsize=None)
def su4_contents(d):
    """Counter of contents (n1,n2,n3,n4) of the semistandard tableaux of shape (a+b+c, b+c, c), entries 1..4"""
    a, b, c = d
    shape = [a + b + c, b + c, c]
    cells = [(r, k) for r in range(3) for k in range(shape[r])]
    out = Counter()
    tab = {}

    def rec(i):
        if i == len(cells):
            cnt = [0, 0, 0, 0]
            for v in tab.values():
                cnt[v - 1] += 1
            out[tuple(cnt)] += 1
            return
        r, k = cells[i]
        lo = 1
        if k > 0:
            lo = max(lo, tab[(r, k - 1)])
        if r > 0:
            lo = max(lo, tab[(r - 1, k)] + 1)
        for v in range(lo, 5):
            tab[(r, k)] = v
            rec(i + 1)
        tab.pop((r, k), None)

    rec(0)
    assert sum(out.values()) == su4_dim(d), d
    return out


H = (1, 1, 1, -3)


@lru_cache(maxsize=None)
def su4_anom(d):
    tot = 0
    for cnt, mult in su4_contents(d).items():
        # the weight of a tableau: sum of the fundamental weights e_i; the trace part drops out because sum(H) = 0
        x = sum(n * h for n, h in zip(cnt, H))
        tot += mult * x ** 3
    q = Fr(tot, sum(h ** 3 for h in H))
    assert q.denominator == 1
    return int(q)


def quad(d):
    a, b, c = d
    return (a + 2 * b + 3 * c) % 4


def conj(rep):
    (a, b, c), m, n = rep
    return ((c, b, a), m, n)


def dim(rep):
    return su4_dim(rep[0]) * rep[1] * rep[2]


def allowed(rep):
    return (quad(rep[0]) + rep[1] - 1 + rep[2] - 1) % 2 == 0


def c_sign(rep):
    return -1 if quad(rep[0]) % 2 else 1


def selfconj(rep):
    return conj(rep) == rep


def T(m):
    return m * (m * m - 1) // 6


def su4_irreps(dmax):
    out = []
    for a in range(dmax):
        if su4_dim((a, 0, 0)) > dmax:
            break
        for b in range(dmax):
            if su4_dim((a, b, 0)) > dmax:
                break
            for c in range(dmax):
                if su4_dim((a, b, c)) > dmax:
                    break
                out.append((a, b, c))
    return out


def all_irreps(dmax, only_allowed=True):
    out = []
    for d in su4_irreps(dmax):
        dd = su4_dim(d)
        for m in range(1, dmax // dd + 1):
            for n in range(1, dmax // (dd * m) + 1):
                rep = (d, m, n)
                if only_allowed and not allowed(rep):
                    continue
                out.append(rep)
    out.sort(key=lambda r: (dim(r), r))
    return out


PRIMES = {}


def su4_name(d):
    """dimension, primes by increasing |anomaly| among non-conjugate irreducibles of that dimension, bar if A < 0
    (or, for A = 0 and not self-conjugate, if a < c)"""
    dd = su4_dim(d)
    if dd not in PRIMES:
        same = [e for e in su4_irreps(dd) if su4_dim(e) == dd]
        classes = sorted({(abs(su4_anom(e)), min(e, e[::-1])) for e in same})
        # MM convention at dimension 20: 20' (A = 0), 20 (|A| = 7), 20'' (|A| = 35); elsewhere order by |A|
        PRIMES[dd] = classes
    cl = (abs(su4_anom(d)), min(d, d[::-1]))
    idx = PRIMES[dd].index(cl)
    if dd == 20:
        pr = {0: "'", 7: "", 35: "''"}[abs(su4_anom(d))]
    else:
        pr = "'" * idx
    A = su4_anom(d)
    bar = "b" if (A < 0 or (A == 0 and d[0] < d[2])) else ""
    return f"{dd}{pr}{bar}"


def label(rep):
    return f"({su4_name(rep[0])},{rep[1]},{rep[2]})"


def show(multi):
    """multi: tuple of (rep, multiplicity)"""
    return " + ".join((f"{k} " if k > 1 else "") + label(r) for r, k in multi)


# ------------------------------------------------------------------ homomorphisms SU(2) -> SU(4) x SU(2) x SU(2)
PARTS4 = [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]


def twoJ3_of_partition(p):
    out = []
    for k in p:
        out += list(range(-(k - 1), k, 2))
    return tuple(out)


HOMS = [(p, eL, eR) for p in PARTS4 for eL in (1, 2) for eR in (1, 2)]


def hom_minus_one(h):
    """image of -1 in SU(4) x SU(2) x SU(2): (s4, sL, sR), s4 = None if not central"""
    p, eL, eR = h
    par = {k % 2 for k in p}
    s4 = None if len(par) == 2 else (-1 if par == {0} else 1)
    return (s4, -1 if eL == 2 else 1, -1 if eR == 2 else 1)


def hom_class(h):
    """'c' if the image of -1 in G_PS is c, '1' if it is the identity, 'other' otherwise"""
    s = hom_minus_one(h)
    if s in ((-1, 1, 1), (1, -1, -1)):
        return 'c'
    if s in ((1, 1, 1), (-1, -1, -1)):
        return '1'
    return 'other'


def su2_restr(m, e):
    """2*J3 values of the dimension-m irreducible restricted along e (2: identity, 1: trivial)"""
    return list(range(-(m - 1), m, 2)) if e == 2 else [0] * m


@lru_cache(maxsize=None)
def isospins(rep, h):
    """Counter {2j: number of multiplets} of rep restricted along h"""
    d, m, n = rep
    p, eL, eR = h
    f = twoJ3_of_partition(p)
    w4 = Counter()
    for cnt, mult in su4_contents(d).items():
        w4[sum(k * x for k, x in zip(cnt, f))] += mult
    wl = Counter(su2_restr(m, eL))
    wr = Counter(su2_restr(n, eR))
    tot = Counter()
    for x, a in w4.items():
        for y, b in wl.items():
            for z, c in wr.items():
                tot[x + y + z] += a * b * c
    out = Counter()
    for t in sorted(tot, reverse=True):
        if t < 0:
            break
        k = tot[t] - tot.get(t + 2, 0)
        assert k >= 0
        if k:
            out[t] = k
    assert sum((t + 1) * k for t, k in out.items()) == dim(rep)
    return out


def new_bit(twoj):
    """1 iff isospin j = twoj/2 contributes to the new SU(2) anomaly"""
    if twoj % 2 == 0:
        return 0
    k = (twoj - 1) // 2
    I = k * (k + 1) * (k + 2) // 3
    assert I % 2 == 0
    bit = (I // 2) % 2
    assert bit == (1 if twoj % 8 == 3 else 0)      # j = 3/2 mod 4
    return bit


def old_bit(twoj):
    """1 iff isospin j contributes to the old (Witten) anomaly: j = 1/2 mod 2"""
    return 1 if twoj % 4 == 1 else 0


def new_parity(rep, h):
    return sum(k * new_bit(t) for t, k in isospins(rep, h).items()) % 2


def old_parity(rep, h):
    return sum(k * old_bit(t) for t, k in isospins(rep, h).items()) % 2


C_HOMS = [h for h in HOMS if hom_class(h) == 'c']

# names of the mod-2 conditions, in bit order
COND_NAMES = (["W_L", "W_R"]
              + [f"new{h}" for h in C_HOMS]
              + [f"old{h}" for h in C_HOMS]
              + [f"oldspin{h}" for h in HOMS if hom_class(h) != 'c'])


@lru_cache(maxsize=None)
def cond_bits(rep):
    d, m, n = rep
    bits = [(su4_dim(d) * n * T(m)) % 2, (su4_dim(d) * m * T(n)) % 2]
    bits += [new_parity(rep, h) for h in C_HOMS]
    bits += [old_parity(rep, h) for h in C_HOMS]
    bits += [old_parity(rep, h) for h in HOMS if hom_class(h) != 'c']
    v = 0
    for i, b in enumerate(bits):
        v |= b << i
    return v


NB_MM = 2                       # bits 0,1: Witten for the two SU(2) factors (MM's conditions)
NB_NEW = 2 + len(C_HOMS)        # + the new anomaly along the c-homomorphisms (protocol N3 minimum)
NB_OLDC = NB_NEW + len(C_HOMS)  # + the old anomaly along the same homomorphisms
NB_ALL = len(COND_NAMES)        # + the old anomaly along every other homomorphism (spin backgrounds)


def search(reps, dmax):
    """all multisets of reps (each given with its conjugate excluded once present) with total dimension <= dmax and
    A = 0; yields (multi, dim, bits). reps must contain no self-conjugate irreducible."""
    reps = sorted(reps, key=lambda r: (dim(r), r))
    dims = [dim(r) for r in reps]
    an = [su4_anom(r[0]) * r[1] * r[2] for r in reps]
    bits = [cond_bits(r) for r in reps]
    index = {r: i for i, r in enumerate(reps)}
    cj = [index.get(conj(r), -1) for r in reps]
    used = [0] * len(reps)
    cur = []
    out = []

    def rec(start, d, A, B):
        for i in range(start, len(reps)):
            di = dims[i]
            if d + di > dmax:
                break
            if cj[i] >= 0 and used[cj[i]]:
                continue
            k = 0
            dd, AA, BB = d, A, B
            used[i] = 1
            while dd + di <= dmax:
                k += 1
                dd += di; AA += an[i]; BB ^= bits[i]
                cur.append((i, k))
                if AA == 0:
                    out.append((tuple((reps[j], kk) for j, kk in cur), dd, BB))
                rec(i + 1, dd, AA, BB)
                cur.pop()
            used[i] = 0

    rec(0, 0, 0, 0)
    return out


def mask(nb):
    return (1 << nb) - 1


def failing(bits, lo, hi):
    return [COND_NAMES[i] for i in range(lo, hi) if (bits >> i) & 1]
