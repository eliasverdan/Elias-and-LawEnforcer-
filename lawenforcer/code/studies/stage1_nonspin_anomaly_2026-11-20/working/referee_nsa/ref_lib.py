# ref_lib.py - referee's own routines (Test NSA). Method: SU(4) characters by the Jacobi-Trudi determinant
# s_lambda = det(h_{lambda_i - i + j}) specialised to x_i = t^{w_i} (Laurent polynomials in one variable).
# No tableaux, no weight enumeration. Nothing imported from the authors' code.
from collections import defaultdict


def pmul(p, q):
    r = defaultdict(int)
    for a, x in p.items():
        for b, y in q.items():
            r[a + b] += x * y
    return {k: v for k, v in r.items() if v}


def padd(p, q, s=1):
    r = defaultdict(int)
    for a, x in p.items():
        r[a] += x
    for b, y in q.items():
        r[b] += s * y
    return {k: v for k, v in r.items() if v}


def hlist(ws, K):
    """complete homogeneous h_0..h_K in x_i = t^{w_i}"""
    h = [{0: 1}] + [dict() for _ in range(K)]
    for w in ws:                      # multiply the generating function by 1/(1 - x z)
        for k in range(1, K + 1):
            h[k] = padd(h[k], {e + w: c for e, c in h[k - 1].items()})
    return h


def schur(dyn, ws):
    a, b, c = dyn
    lam = (a + b + c, b + c, c)
    h = hlist(ws, lam[0] + 2)

    def H(k):
        return h[k] if k >= 0 else {}
    M = [[H(lam[i] - i + j) for j in range(3)] for i in range(3)]

    def det2(i0, i1, j0, j1):
        return padd(pmul(M[i0][j0], M[i1][j1]), pmul(M[i0][j1], M[i1][j0]), -1)
    d = pmul(M[0][0], det2(1, 2, 1, 2))
    d = padd(d, pmul(M[0][1], det2(1, 2, 0, 2)), -1)
    d = padd(d, pmul(M[0][2], det2(1, 2, 0, 1)))
    return d


def dim_weyl(dyn):
    a, b, c = dyn
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12


def quad(dyn):
    a, b, c = dyn
    return (a + 2 * b + 3 * c) % 4


_cache = {}


def su4_data(dyn):
    """dim, Dynkin index l (l(4)=1), cubic index A (A(4)=1)"""
    if dyn not in _cache:
        p = schur(dyn, (1, 1, 1, -3))
        dim = sum(p.values())
        assert dim == dim_weyl(dyn), dyn
        l2 = sum(c * e * e for e, c in p.items())
        l3 = sum(c * e ** 3 for e, c in p.items())
        assert l2 % 12 == 0 and l3 % 24 == 0
        _cache[dyn] = (dim, l2 // 12, -l3 // 24)
    return _cache[dyn]


def chi_su2(m):
    return {m - 1 - 2 * i: 1 for i in range(m)}


def isospins(P):
    """P: character in t = exp(i theta/2)-type variable with exponent 2*J3. returns {2j: multiplicity}"""
    out = {}
    for e in sorted(P):
        if e >= 0:
            mlt = P[e] - P.get(e + 2, 0)
            assert mlt >= 0
            if mlt:
                out[e] = mlt
    return out


def T_su2(m):
    return m * (m * m - 1) // 6
