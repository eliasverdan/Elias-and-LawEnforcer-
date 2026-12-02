# kindex_lib.py  --  shared routines for the K-equivariant index on Gr_2(V_+).  19 Nov 2026.  Run with py -3.11.
#
# CONVENTIONS
#   G  = Spin(6) = SU(4), acting on V_+ = R^6 through SO(6).  (K = Spin(6) x Spin(4); Spin(4) acts trivially on the space.)
#   T  = maximal torus, angles (t1,t2,t3) in the planes e1^e2, e3^e4, e5^e6.  Weights in the e-basis (a1,a2,a3),
#        all integers (SO(6) modules) or all half-integers (spinorial).  STORED DOUBLED as integer tuples (2a1,2a2,2a3).
#   positive roots of G: e_i +- e_j (i<j).  rho_G = (2,1,0).
#   H0 = SO(2) x SO(4) (stabiliser of the ORIENTED plane e1^e2), roots +-e2 +- e3, rho_H = (0,1,0).
#   Q4 = G/H0 = oriented two-planes = complex quadric = Gr_2(C^4).  Euler number 6.
#   X  = Gr_2(R^6) = G/H^, H^ = S(O(2) x O(4)) (preimage in G), H^/H0 = Z2.  Euler number 3.
#   m  = tangent space at the base point = R^2 (x) R^4; holomorphic tangent weights (Q4): beta = e1 +- e2, e1 +- e3.
#   the outer element g of H^ acts on T by w_g: (a1,a2,a3) -> (-a1,a2,-a3)  (an even element of W_G = W(D3)).
#
# FORMULAS (see REPORT_KINDEX.txt for the tags)
#   Dolbeault(E)(t) = sum_{w in W_G/W_H} w[ chi_E / prod_beta (1 - e^{-beta}) ]            (Atiyah-Bott on Q4)
#   Dirac(E)(t)     = sum_{w in W_G/W_H} w[ chi_E / prod_beta (e^{beta/2} - e^{-beta/2}) ]  = Dolbeault(E (x) K^{1/2})
#   Bott:  Dirac(U_mu) = sgn(w) V_{w(mu+rho_H) - rho_G} if mu+rho_H is G-regular (w makes it dominant), else 0.
#   S+ - S- = prod_beta (e^{beta/2} - e^{-beta/2}),  S+ + S- = prod_beta (e^{beta/2} + e^{-beta/2}).
import itertools, cmath, math
from fractions import Fraction

RHO_G = (4, 2, 0)      # doubled
RHO_H = (0, 2, 0)      # doubled
POS_G = [(2, -2, 0), (2, 2, 0), (2, 0, -2), (2, 0, 2), (0, 2, -2), (0, 2, 2)]   # roots, doubled like all weights
POS_H = [(0, 2, -2), (0, 2, 2)]
POS_M = [(2, -2, 0), (2, 2, 0), (2, 0, -2), (2, 0, 2)]

def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: s = -s
    return s

def weyl_G():
    out = []
    for p in itertools.permutations(range(3)):
        for eps in itertools.product((1, -1), repeat=3):
            if eps[0] * eps[1] * eps[2] == 1:
                out.append((p, eps, perm_sign(p)))
    return out
WG = weyl_G()
def act(w, v):
    p, eps, _ = w
    return tuple(eps[i] * v[p[i]] for i in range(3))
WH = [w for w in WG if act(w, (7, 0, 0)) == (7, 0, 0)]          # fixes e1: swaps / double sign change on e2,e3
assert len(WG) == 24 and len(WH) == 4
def w_g(v): return (-v[0], v[1], -v[2])

def is_regular(v):
    return all(abs(v[i]) != abs(v[j]) for i in range(3) for j in range(i + 1, 3))
def to_dominant(v):
    """return (dominant weight, sign) for G-regular v, else None"""
    if not is_regular(v): return None
    for w in WG:
        u = act(w, v)
        if u[0] > u[1] > abs(u[2]): return u, w[2]
    raise RuntimeError
def h_dominant_strict(v): return v[1] > abs(v[2])

def hf(a): return (a[0] // 2, a[1] // 2, a[2] // 2)   # doubled alpha -> doubled alpha/2
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def neg(a): return tuple(-x for x in a)

# ---------- Laurent polynomials: dict weight(doubled) -> int ----------
def padd(f, g, c=1):
    h = dict(f)
    for k, v in g.items():
        h[k] = h.get(k, 0) + c * v
        if h[k] == 0: del h[k]
    return h
def pmul(f, g):
    h = {}
    for k1, v1 in f.items():
        for k2, v2 in g.items():
            k = add(k1, k2); h[k] = h.get(k, 0) + v1 * v2
    return {k: v for k, v in h.items() if v != 0}
def pscale(f, c): return {k: c * v for k, v in f.items() if c * v != 0}
def pconj(f): return {neg(k): v for k, v in f.items()}
ONE = {(0, 0, 0): 1}
def pprod(fs):
    h = ONE
    for f in fs: h = pmul(h, f)
    return h
def ppow(f, n): return pprod([f] * n)
def pdim(f): return sum(f.values())
def peval(f, t):
    return sum(c * cmath.exp(0.5j * (k[0] * t[0] + k[1] * t[1] + k[2] * t[2])) for k, c in f.items())
def pdiv_root(f, a):
    """divide f by (e^{a} - e^{-a}), a a stored tuple (pass hf(alpha) for e^{alpha/2} - e^{-alpha/2}); exact"""
    if not f: return {}
    bound = max(sum(abs(x) for x in k) for k in f)
    K = bound + 4
    cands = set()
    for v in f:
        for k in range(K):
            u = (v[0] - (2 * k + 1) * a[0], v[1] - (2 * k + 1) * a[1], v[2] - (2 * k + 1) * a[2])
            if sum(abs(x) for x in u) <= bound: cands.add(u)
    g = {}
    for u in cands:
        c = 0
        for k in range(K):
            c += f.get((u[0] + (2 * k + 1) * a[0], u[1] + (2 * k + 1) * a[1], u[2] + (2 * k + 1) * a[2]), 0)
        if c: g[u] = c
    back = padd(pmul(g, {a: 1, neg(a): -1}), f, -1)
    assert not back, 'not divisible'
    return g

def antisym_G(v):
    f = {}
    for w in WG:
        u = act(w, v); f[u] = f.get(u, 0) + w[2]
    return {k: c for k, c in f.items() if c != 0}
_cache = {}
def char_G(lam):
    """weights of the irreducible G-module of highest weight lam (doubled), by division A_{lam+rho}/A_rho"""
    if lam not in _cache:
        f = antisym_G(add(lam, RHO_G))
        for a in POS_G: f = pdiv_root(f, hf(a))
        _cache[lam] = f
    return _cache[lam]
def dim_G(lam):
    v = add(lam, RHO_G); num = Fraction(1);
    for a in POS_G:
        num *= Fraction(sum(x * y for x, y in zip(v, a)), sum(x * y for x, y in zip(RHO_G, a)))
    assert num.denominator == 1
    return int(num)
def a3_label(lam):
    a1, a2, a3 = (Fraction(x, 2) for x in lam)
    return '[%d,%d,%d]' % (a2 - a3, a1 - a2, a2 + a3)
def wstr(lam):
    def h(x): return str(x // 2) if x % 2 == 0 else '%d/2' % x
    return '(' + ','.join(h(x) for x in lam) + ')'
def name(lam): return '%d%s' % (dim_G(lam), a3_label(lam))

# ---------- H0-modules as characters ----------
def char_H(mu):
    """irreducible H0-module of highest weight mu = (m; b2,b3) doubled, b2 >= |b3|"""
    f = {}
    for w in WH:
        u = act(w, add(mu, RHO_H)); f[u] = f.get(u, 0) + w[2]
    f = {k: c for k, c in f.items() if c != 0}
    for a in POS_H: f = pdiv_root(f, hf(a))
    return f
DELTA_H = pprod([{hf(a): 1, neg(hf(a)): -1} for a in POS_H])
def decomp_H(chi):
    """decompose a W_H-invariant character into H0-irreducibles: dict mu -> multiplicity"""
    f = pmul(chi, DELTA_H); out = {}
    for v, c in f.items():
        if h_dominant_strict(v): out[sub(v, RHO_H)] = c
    return out
def bott(mu):
    """Dirac index on Q4 twisted by the irreducible U_mu: (lam, sign) or None"""
    r = to_dominant(add(mu, RHO_H))
    if r is None: return None
    return sub(r[0], RHO_G), r[1]
def dirac_index_Q(chi):
    """Dirac index on Q4 twisted by an H0-character chi: dict lam -> signed multiplicity"""
    out = {}
    for mu, c in decomp_H(chi).items():
        r = bott(mu)
        if r is None: continue
        out[r[0]] = out.get(r[0], 0) + c * r[1]
    return {k: v for k, v in out.items() if v != 0}
def halve(ind):
    assert all(v % 2 == 0 for v in ind.values()), 'index on X not integral: ' + str(ind)
    return {k: v // 2 for k, v in ind.items()}
def idim(ind): return sum(c * dim_G(l) for l, c in ind.items())
def istr(ind):
    if not ind: return '0'
    items = sorted(ind.items(), key=lambda kv: (dim_G(kv[0]), kv[0]))
    return ' '.join(('%+d' % c) + '.' + name(l) for l, c in items)

# ---------- basic characters ----------
GAMMA = {(2, 0, 0): 1, (-2, 0, 0): 1}                                  # tautological plane (complexified)
PERP = {(0, 2, 0): 1, (0, -2, 0): 1, (0, 0, 2): 1, (0, 0, -2): 1}      # its orthogonal complement
TM = pmul(GAMMA, PERP)                                                 # tangent bundle (complexified), dim 8
T10 = {b: 1 for b in POS_M}                                            # holomorphic tangent (Q4), doubled weights of beta
T10 = {(2, 2, 0): 1, (2, -2, 0): 1, (2, 0, 2): 1, (2, 0, -2): 1}
SD = pprod([{(b[0] // 2, b[1] // 2, b[2] // 2): 1, (-b[0] // 2, -b[1] // 2, -b[2] // 2): -1} for b in POS_M])  # S+ - S-
SS = pprod([{(b[0] // 2, b[1] // 2, b[2] // 2): 1, (-b[0] // 2, -b[1] // 2, -b[2] // 2): 1} for b in POS_M])   # S+ + S-
def _half(f):
    assert all(v % 2 == 0 for v in f.values()); return {k: v // 2 for k, v in f.items()}
SP = _half(padd(SS, SD)); SM = _half(padd(SS, SD, -1))
FOUR = {k: 1 for k in itertools.product((1, -1), repeat=3) if k[0] * k[1] * k[2] == 1}       # weights (+-1/2)^3, even
FOURB = {k: 1 for k in itertools.product((1, -1), repeat=3) if k[0] * k[1] * k[2] == -1}
SIX = padd(GAMMA, PERP)
def ext_power(chi, k):
    ws = []
    for w, c in chi.items(): ws += [w] * c
    out = {}
    for comb in itertools.combinations(range(len(ws)), k):
        s = (0, 0, 0)
        for i in comb: s = add(s, ws[i])
        out[s] = out.get(s, 0) + 1
    return out
def sym_power(chi, k):
    ws = []
    for w, c in chi.items(): ws += [w] * c
    out = {}
    for comb in itertools.combinations_with_replacement(range(len(ws)), k):
        s = (0, 0, 0)
        for i in comb: s = add(s, ws[i])
        out[s] = out.get(s, 0) + 1
    return out

# ---------- independent checks ----------
COSETS = []
_seen = set()
for w in WG:
    key = act(w, (7, 0, 0))            # image of e1 labels the coset w W_H
    if key not in _seen: _seen.add(key); COSETS.append(w)
assert len(COSETS) == 6
def inv_act_t(w, t):
    """(w f)(t) = f(w^{-1} t); for evaluating w[chi] at t we evaluate chi at the torus point whose pairing is <w v, t>"""
    p, eps, _ = w
    s = [0.0, 0.0, 0.0]
    for i in range(3): s[p[i]] += eps[i] * t[i]
    return tuple(s)
def fixed_point_dirac(chi, t):
    """Atiyah-Bott fixed-point sum for the twisted Dirac operator on Q4 at the torus point t (numerical)"""
    tot = 0
    for w in COSETS:
        s = inv_act_t(w, t)
        den = 1
        for b in POS_M: den *= 2j * cmath.sin(0.25 * (b[0] * s[0] + b[1] * s[1] + b[2] * s[2]))
        tot += peval(chi, s) / den
    return tot
def weyl_char_num(lam, t):
    num = peval(antisym_G(add(lam, RHO_G)), t); den = 1
    for a in POS_G: den *= 2j * cmath.sin(0.25 * (a[0] * t[0] + a[1] * t[1] + a[2] * t[2]))
    return num / den
def check_fixed_point(chi, ind, pts=((0.37, 1.13, -0.71), (1.9, 0.23, 0.61), (-0.83, 2.2, 1.37))):
    err = 0
    for t in pts:
        a = fixed_point_dirac(chi, t); b = sum(c * weyl_char_num(l, t) for l, c in ind.items())
        err = max(err, abs(a - b))
    return err
def frobenius_mult(lam, chi):
    """multiplicity of V_lam in Ind_H0^G( E (x) (S+ - S-) ), by the constant term (Weyl integration on H0)"""
    f = pprod([pconj(char_G(lam)), chi, SD, DELTA_H, pconj(DELTA_H)])
    c = f.get((0, 0, 0), 0)
    assert c % 4 == 0
    return c // 4
