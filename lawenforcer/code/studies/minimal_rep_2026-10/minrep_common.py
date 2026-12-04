"""Shared helpers for the minimal-representation note (NOTE.md in this folder; 8 Oct 2026).

Exact rational arithmetic throughout. A polynomial in m variables is a dict {exponent tuple: Fraction}.

Model: the Kobayashi-Orsted sphere model of the minimal representation of O(p,q). Functions live on
S^{p-1} x S^{q-1}, the slice |x| = |y| = 1 of the null cone of R^{p,q}, with homogeneity d = -(p+q-4)/2 on the cone.
K = O(p) x O(q) rotates the two spheres. A boost X_ij, mixing x_i and y_j, acts on h(x) k(y) by
    pi(X_ij)(h k) = (d_i h)(y_j k) + (x_i h)(d_j k) + (d - a - b)(x_i h)(y_j k),
restricted to the spheres. Here h is harmonic of degree a on R^p and k is harmonic of degree b on R^q.
Derivation: X_ij = y_j d/dx_i + x_i d/dy_j on degree-d homogeneous functions of the cone, and on the sphere
(x.d)h = a h by Euler's identity.
"""
from fractions import Fraction as Fr
from itertools import combinations_with_replacement


def mono_list(deg, m):
    out = []
    for combo in combinations_with_replacement(range(m), deg):
        e = [0] * m
        for c in combo:
            e[c] += 1
        out.append(tuple(e))
    return out


def padd(p, q, s=Fr(1)):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, Fr(0)) + s * v
        if r[k] == 0:
            del r[k]
    return r


def pscale(p, s):
    return {k: v * s for k, v in p.items() if v * s != 0}


def pdiff(p, i):
    r = {}
    for k, v in p.items():
        if k[i]:
            kk = list(k)
            kk[i] -= 1
            kk = tuple(kk)
            r[kk] = r.get(kk, Fr(0)) + v * k[i]
    return {k: v for k, v in r.items() if v}


def pmulvar(p, i):
    r = {}
    for k, v in p.items():
        kk = list(k)
        kk[i] += 1
        r[tuple(kk)] = v
    return r


def _dfact(n):  # (n-1)!! for even n >= 0, with (-1)!! = 1
    r, k = 1, n - 1
    while k > 1:
        r *= k
        k -= 2
    return r


def sphere_avg(alpha):
    """Exact average of x^alpha over the unit sphere S^{m-1}, m = len(alpha)."""
    if any(a % 2 for a in alpha):
        return Fr(0)
    m = len(alpha)
    num = 1
    for a in alpha:
        num *= _dfact(a)
    den = 1
    for t in range(0, sum(alpha), 2):
        den *= m + t
    return Fr(num, den)


def sinner(p, q):
    """Normalised L2 inner product on the unit sphere (polynomials restricted to it)."""
    tot = Fr(0)
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            tot += v1 * v2 * sphere_avg(tuple(a + b for a, b in zip(k1, k2)))
    return tot


def _nullspace(rows, ncols):
    m = [list(r) for r in rows]
    piv, r = [], 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if pr is None:
            continue
        m[r], m[pr] = m[pr], m[r]
        pv = m[r][c]
        m[r] = [x / pv for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        piv.append(c)
        r += 1
        if r == len(m):
            break
    out = []
    for fc in (c for c in range(ncols) if c not in piv):
        v = [Fr(0)] * ncols
        v[fc] = Fr(1)
        for i, pc in enumerate(piv):
            v[pc] = -m[i][fc]
        out.append(v)
    return out


_hcache = {}


def harmonic_basis(deg, m):
    """Basis of the harmonic homogeneous polynomials of degree deg on R^m (exact)."""
    if deg < 0:
        return []
    if (deg, m) in _hcache:
        return _hcache[(deg, m)]
    mons = mono_list(deg, m)
    if deg < 2:
        basis = [{mo: Fr(1)} for mo in mons]
    else:
        tgt = mono_list(deg - 2, m)
        ti = {mo: i for i, mo in enumerate(tgt)}
        cols = []
        for mo in mons:
            lap = {}
            for i in range(m):
                lap = padd(lap, pdiff(pdiff({mo: Fr(1)}, i), i))
            col = [Fr(0)] * len(tgt)
            for k, v in lap.items():
                col[ti[k]] += v
            cols.append(col)
        rows = [[cols[j][i] for j in range(len(mons))] for i in range(len(tgt))]
        basis = [{mons[j]: v[j] for j in range(len(mons)) if v[j]} for v in _nullspace(rows, len(mons))]
    _hcache[(deg, m)] = basis
    return basis


_ocache = {}


def orthogonal_basis(deg, m):
    """Gram-Schmidt (exact, unnormalised) of harmonic_basis(deg, m): list of (poly, squared norm)."""
    if (deg, m) in _ocache:
        return _ocache[(deg, m)]
    out = []
    for p in harmonic_basis(deg, m):
        v = dict(p)
        for g, ng in out:
            c = sinner(g, p) / ng
            if c:
                v = padd(v, g, -c)
        out.append((v, sinner(v, v)))
    _ocache[(deg, m)] = out
    return out


def proj_inner(p, q, deg, m):
    """<P p, P q> on the sphere, where P projects onto the harmonics of degree deg."""
    return sum((sinner(g, p) * sinner(g, q) / ng for g, ng in orthogonal_basis(deg, m)), Fr(0))


def rand_comb(basis, rng):
    out = {}
    while not out:
        for p in basis:
            out = padd(out, p, Fr(rng.randint(-3, 3)))
    return out


def boost_terms(h, a, k, b, i, j, d):
    """pi(X_ij)(h k) as factorised terms (coefficient, x-polynomial, y-polynomial)."""
    return [(Fr(1), pdiff(h, i), pmulvar(k, j)),
            (Fr(1), pmulvar(h, i), pdiff(k, j)),
            (Fr(d - a - b), pmulvar(h, i), pmulvar(k, j))]


def terms_norm2(terms):
    """Squared L2 norm on S^{p-1} x S^{q-1} of a sum of factorised terms."""
    return sum((c1 * c2 * sinner(x1, x2) * sinner(y1, y2)
                for c1, x1, y1 in terms for c2, x2, y2 in terms), Fr(0))


def terms_proj_norm2(terms, degx, degy, p, q):
    """Squared L2 norm of the (degx, degy) K-type component of a sum of factorised terms."""
    return sum((c1 * c2 * proj_inner(x1, x2, degx, p) * proj_inner(y1, y2, degy, q)
                for c1, x1, y1 in terms for c2, x2, y2 in terms), Fr(0))
