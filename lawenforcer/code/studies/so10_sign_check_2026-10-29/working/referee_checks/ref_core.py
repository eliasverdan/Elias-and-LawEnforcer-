"""ref_core.py -- the referee's own construction for Test SO10S. It imports nothing from the authors' scripts.

Conventions chosen to differ from the authors' where a choice exists:
  - Lambda^5 C^10 basis: 5-subsets as bitmasks, ordered by integer value (not lexicographic tuples).
  - so(10) generators L_ab (a < b): e_a -> e_b, e_b -> -e_a (the authors use the opposite sign).
  - PS blocks of the 126 are built combinatorially (k = |I n {0..5}| and the 4d Hodge star on {6..9}), not from
    Casimir polynomials.
  - Cl(10) is the fermionic Fock space Lambda(C^5) with occupation-number bitmask indices; C is found by solving the
    linear equations C Gamma_a = eps Gamma_a^T C (nullspace), not chosen from a list.
  - Two-index projectors use T = sum_g g (x) g (eigenvalue (C + 50)/2 on 126 (x) 126 and 126 (x) 126bar), not the full
    Casimir.
Exact arithmetic: Gaussian integers as pairs of int64 arrays with explicit overflow guards; Python ints / Fractions for
every inner product that decides a number.
"""
import itertools
from fractions import Fraction as Fr
import numpy as np

NDIM = 10
MASKS = sorted(sum(1 << i for i in c) for c in itertools.combinations(range(NDIM), 5))
POS = {m: k for k, m in enumerate(MASKS)}
D = len(MASKS)
MEM = [[i for i in range(NDIM) if (m >> i) & 1] for m in MASKS]
KSIX = np.array([sum(1 for i in I if i < 6) for I in MEM])          # number of indices in {0..5}


def parity(seq):
    s = 1
    a = list(seq)
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            if a[i] > a[j]:
                s = -s
    return s


# ------------------------------------------------------------------------------------------------ generators
GENS = [(a, b) for a in range(NDIM) for b in range(a + 1, NDIM)]


def _table(a, b):
    tgt = np.full(D, -1, dtype=np.int64)
    sg = np.zeros(D, dtype=np.int64)
    for k, I in enumerate(MEM):
        if (a in I) == (b in I):
            continue
        if a in I:                                   # e_a -> e_b
            newI, c = [b if i == a else i for i in I], 1
        else:                                        # e_b -> -e_a
            newI, c = [a if i == b else i for i in I], -1
        tgt[k] = POS[sum(1 << i for i in newI)]
        sg[k] = c * parity(newI)
    return tgt, sg


TAB = [_table(a, b) for (a, b) in GENS]
SRC = [np.nonzero(t >= 0)[0] for (t, _) in TAB]
DST = [TAB[g][0][SRC[g]] for g in range(len(GENS))]
SGN = [TAB[g][1][SRC[g]] for g in range(len(GENS))]


def act(g, v):
    """generator g on a Lambda^5 vector (any numeric dtype, last axis or 1-d)."""
    out = np.zeros_like(v)
    out[DST[g]] = SGN[g] * v[SRC[g]]
    return out


GUARD = 2 ** 61


def guard(*arrs):
    for x in arrs:
        if x.dtype == np.int64 and x.size and int(np.abs(x).max()) >= GUARD:
            raise OverflowError('int64 guard')


def Tmap(V):
    """T(V) = sum_g g V g^T for an int64 (D x D) array."""
    out = np.zeros_like(V)
    for g in range(len(GENS)):
        s, d, w = SRC[g], DST[g], SGN[g]
        out[np.ix_(d, d)] += (w[:, None] * w[None, :]) * V[np.ix_(s, s)]
    guard(out)
    return out


def Tc(P):
    return Tmap(P[0]), Tmap(P[1])


# ------------------------------------------------------------------------------------------------ Hodge star, D5, 126
STAR_T = np.zeros(D, dtype=np.int64)
STAR_S = np.zeros(D, dtype=np.int64)
for _k, _I in enumerate(MEM):
    _Ic = [i for i in range(NDIM) if i not in _I]
    STAR_T[_k] = POS[sum(1 << i for i in _Ic)]
    STAR_S[_k] = parity(_I + _Ic)


def star(v):
    out = np.zeros_like(v)
    out[STAR_T] = STAR_S * v
    return out


def d5_vector():
    """D5 = (e0+ie1)^(e2+ie3)^...^(e8+ie9) as (re, im) int64."""
    re = np.zeros(D, dtype=np.int64)
    im = np.zeros(D, dtype=np.int64)
    for s in itertools.product((0, 1), repeat=5):
        m = sum(1 << (2 * k + s[k]) for k in range(5))
        ph = sum(s) % 4                               # i^|s|
        val = [(1, 0), (0, 1), (-1, 0), (0, -1)][ph]
        re[POS[m]] += val[0]
        im[POS[m]] += val[1]
    return re, im


D5 = d5_vector()


def cstar(z):
    return star(z[0]), star(z[1])


def cmul_i(z, k=1):
    """multiply (re, im) by i^k."""
    re, im = z
    for _ in range(k % 4):
        re, im = -im, re
    return re, im


# which eigenvalue: star D5 = lam D5 with lam = +-i
_sd = cstar(D5)
if np.array_equal(_sd[0], cmul_i(D5, 1)[0]) and np.array_equal(_sd[1], cmul_i(D5, 1)[1]):
    LAMK = 1                                          # star = +i on the 126
elif np.array_equal(_sd[0], cmul_i(D5, 3)[0]) and np.array_equal(_sd[1], cmul_i(D5, 3)[1]):
    LAMK = 3                                          # star = -i on the 126
else:
    raise RuntimeError('D5 is not a star eigenvector')


def proj126x2(z):
    """2 P_126 z = z + conj(lam) star z (Gaussian integers)."""
    sz = cstar(z)
    t = cmul_i(sz, (4 - LAMK) % 4)                    # conj(lam) = i^(4 - LAMK)
    return z[0] + t[0], z[1] + t[1]


def in126(z):
    sz = cstar(z)
    lz = cmul_i(z, LAMK)
    return np.array_equal(sz[0], lz[0]) and np.array_equal(sz[1], lz[1])


def rand126(rng, k=1):
    re = rng.integers(-k, k + 1, size=D).astype(np.int64)
    im = rng.integers(-k, k + 1, size=D).astype(np.int64)
    return proj126x2((re, im))


# ------------------------------------------------------------------------------------------------ PS blocks
def _star4_table():
    """4d Hodge star on 2-forms of {6,7,8,9} (orientation 6789): e_B -> eps(B, B^c) e_{B^c}."""
    out = {}
    four = [6, 7, 8, 9]
    for B in itertools.combinations(four, 2):
        Bc = [i for i in four if i not in B]
        out[B] = (tuple(Bc), parity(list(B) + Bc))
    return out


STAR4 = _star4_table()


def star4_on_k3(z):
    """apply 1 (x) star4 on the k = 3 sector (zero elsewhere); z (re, im)."""
    re = np.zeros(D, dtype=np.int64)
    im = np.zeros(D, dtype=np.int64)
    for k, I in enumerate(MEM):
        if KSIX[k] != 3:
            continue
        A = [i for i in I if i < 6]
        B = tuple(i for i in I if i >= 6)
        Bc, s = STAR4[B]
        t = POS[sum(1 << i for i in A + list(Bc))]   # e_A ^ e_B with A < B: no reordering sign
        re[t] += s * z[0][k]
        im[t] += s * z[1][k]
    return re, im


def _d5_duality():
    s = star4_on_k3(D5)
    if np.array_equal(s[0], D5[0]) and np.array_equal(s[1], D5[1]):
        return 1
    if np.array_equal(s[0], -D5[0]) and np.array_equal(s[1], -D5[1]):
        return -1
    raise RuntimeError('D5 not 4d-(anti)self-dual')


DSIGN = _d5_duality()


def mask_k(z, ks):
    m = np.isin(KSIX, ks)
    return np.where(m, z[0], 0), np.where(m, z[1], 0)


def PS2(z):
    """2 P_S z: the (6,1,1) block (k = 1, 5), doubled for uniformity."""
    a = mask_k(z, [1, 5])
    return 2 * a[0], 2 * a[1]


def PD2(z):
    """2 P_Delta z: k = 3 and 4d duality = DSIGN (the decuplet containing D5)."""
    a = mask_k(z, [3])
    s = star4_on_k3(a)
    return a[0] + DSIGN * s[0], a[1] + DSIGN * s[1]


def PL2(z):
    a = mask_k(z, [3])
    s = star4_on_k3(a)
    return a[0] - DSIGN * s[0], a[1] - DSIGN * s[1]


def P15x2(z):
    a = mask_k(z, [2, 4])
    return 2 * a[0], 2 * a[1]


# ------------------------------------------------------------------------------------------------ exact helpers
def obj(x):
    return x.astype(object)


def cinner(U, V):
    """<U, V> = sum conj(U) V exactly (Python ints); U, V (re, im) arrays of equal shape."""
    Ur, Ui, Vr, Vi = obj(U[0]), obj(U[1]), obj(V[0]), obj(V[1])
    return int((Ur * Vr + Ui * Vi).sum()), int((Ur * Vi - Ui * Vr).sum())


def Q2(z):
    return int((obj(z[0]) ** 2 + obj(z[1]) ** 2).sum())


def outer(a, b):
    """a (x) b as (re, im) D x D."""
    r = np.outer(a[0], b[0]) - np.outer(a[1], b[1])
    i = np.outer(a[0], b[1]) + np.outer(a[1], b[0])
    guard(r, i)
    return r, i


def outer_cj(a, b):
    """a (x) conj(b)."""
    r = np.outer(a[0], b[0]) + np.outer(a[1], b[1])
    i = np.outer(a[1], b[0]) - np.outer(a[0], b[1])
    guard(r, i)
    return r, i


def cadd(*terms):
    r = sum(c * t[0] for c, t in terms)
    i = sum(c * t[1] for c, t in terms)
    guard(r, i)
    return r, i


# T eigenvalues: t = (C + 50)/2 with C = -<lam, lam + 2 rho>
T_SYM2 = {'54': 15, '1050': 7, '4125': 1, '2772': -5}
T_PH = {'1': 25, '45': 17, '210': 13, '770': 7, '5940': 3, '8910': -3}
DIMS = {'54': 54, '1050': 1050, '4125': 4125, '2772': 2772, '1': 1, '45': 45, '210': 210, '770': 770, '5940': 5940,
        '8910': 8910}


def lagrange(tab):
    out = {}
    for R, t in tab.items():
        poly = [Fr(1)]
        for R2, t2 in tab.items():
            if R2 == R:
                continue
            new = [Fr(0)] * (len(poly) + 1)
            for k, p in enumerate(poly):
                new[k + 1] += p / (t - t2)
                new[k] -= t2 * p / (t - t2)
            poly = new
        out[R] = poly
    return out


LAG_SYM2 = lagrange(T_SYM2)
LAG_PH = lagrange(T_PH)


def Tpowers(V, n):
    pw = [V]
    for _ in range(n):
        pw.append(Tc(pw[-1]))
    return pw


def proj_bilinears(U, pwV, lag):
    """{R: <U, P_R V>} (complex Fractions as (re, im)) from the T-powers of V."""
    ips = [cinner(U, p) for p in pwV]
    out = {}
    for R, poly in lag.items():
        out[R] = (sum(c * ips[k][0] for k, c in enumerate(poly)), sum(c * ips[k][1] for k, c in enumerate(poly)))
    return out


def J_all(sig):
    V = outer(sig, sig)
    pw = Tpowers(V, 3)
    b = proj_bilinears(V, pw, LAG_SYM2)
    for R in b:
        assert b[R][1] == 0
    return {R: b[R][0] for R in b}, Q2(sig)


def K_all(sig):
    W = outer_cj(sig, sig)
    pw = Tpowers(W, 5)
    b = proj_bilinears(W, pw, LAG_PH)
    for R in b:
        assert b[R][1] == 0
    return {R: b[R][0] for R in b}, Q2(sig)


def minpoly_check(V, tab):
    """prod_R (T - t_R) V == 0 exactly."""
    cur = V
    for t in tab.values():
        TV = Tc(cur)
        cur = (TV[0] - t * cur[0], TV[1] - t * cur[1])
    return not np.any(cur[0]) and not np.any(cur[1])


# ------------------------------------------------------------------------------------------------ Clifford algebra
def _fock():
    def cre(k):
        M = np.zeros((32, 32), dtype=complex)
        for n in range(32):
            if not (n >> k) & 1:
                sgn = (-1) ** sum((n >> j) & 1 for j in range(k))
                M[n | (1 << k), n] = sgn
        return M
    ad = [cre(k) for k in range(5)]
    an = [M.T.conj() for M in ad]
    G = []
    for k in range(5):
        G.append(an[k] + ad[k])                       # Gamma_{2k}
        G.append(1j * (ad[k] - an[k]))                # Gamma_{2k+1}
    return G, ad, an


GAM, ADAG, ANN = _fock()


def solve_C(eps):
    rows = []
    I = np.eye(32)
    for a in range(10):
        Gt = GAM[a].T
        rows.append(np.kron(Gt, I) - eps * np.kron(I, Gt))   # column-major vec: vec(C G) - eps vec(G^T C)
    M = np.vstack(rows)
    _, s, vh = np.linalg.svd(M)
    null = vh[np.abs(s) < 1e-9 * s.max()] if (np.abs(s) < 1e-9 * s.max()).any() else vh[-1:]
    nz = (s < 1e-9 * s.max()).sum()
    v = vh[-1].conj()
    C = v.reshape(32, 32).T                           # undo column-major vec
    C = C / C.flat[np.argmax(np.abs(C))]
    Cr = np.round(C.real) + 1j * np.round(C.imag)
    assert np.allclose(C, Cr, atol=1e-9)
    return Cr, int(nz)


def gprod(idx):
    M = np.eye(32, dtype=complex)
    for a in idx:
        M = M @ GAM[a]
    return M


def occ_parity(n, modes):
    return sum((n >> k) & 1 for k in modes) % 2
