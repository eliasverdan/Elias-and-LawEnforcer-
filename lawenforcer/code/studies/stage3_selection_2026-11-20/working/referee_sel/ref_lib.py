# Referee library, Test SEL. Independent of sel_lib / s2_lib / nsa_lib (none imported).
# D_n weights in DOUBLED orthogonal coordinates (integers). Freudenthal on dominant weights; branching by the
# Racah/Weyl alternating-sum formula (no highest-weight peeling).
from fractions import Fraction as F
from itertools import permutations, product
from functools import lru_cache


def pos_roots(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            a = [0] * n; a[i] = 2; a[j] = -2; out.append(tuple(a))
            a = [0] * n; a[i] = 2; a[j] = 2; out.append(tuple(a))
    return out


def rho(n):
    return tuple(2 * (n - 1 - i) for i in range(n))


def dom(w):
    a = sorted((abs(x) for x in w), reverse=True)
    neg = sum(1 for x in w if x < 0)
    if neg % 2 == 1 and a[-1] != 0:
        a[-1] = -a[-1]
    return tuple(a)


def ip(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b, k=1):
    return tuple(x + k * y for x, y in zip(a, b))


def is_dom(w):
    n = len(w)
    return all(w[i] >= w[i + 1] for i in range(n - 1)) and w[n - 2] + w[n - 1] >= 0


def dominant_weights(L):
    n = len(L); R = pos_roots(n)
    seen = {L}; stack = [L]
    while stack:
        w = stack.pop()
        for a in R:
            v = add(w, a, -1)
            if is_dom(v) and v not in seen:
                seen.add(v); stack.append(v)
    return seen


def freudenthal(L):
    """multiplicities of dominant weights of the D_n irreducible with highest weight L (doubled coords)."""
    n = len(L); R = pos_roots(n); r = rho(n)
    doms = sorted(dominant_weights(L), key=lambda w: -ip(w, r))
    mult = {L: 1}
    LL = ip(add(L, r), add(L, r))
    for w in doms:
        if w == L:
            continue
        den = LL - ip(add(w, r), add(w, r))
        s = 0
        for a in R:
            k = 1
            while True:
                v = add(w, a, k)
                m = mult.get(dom(v), 0)
                if m == 0:
                    break
                s += m * ip(v, a)
                k += 1
        q, rem = divmod(2 * s, den)
        assert rem == 0 and den > 0
        mult[w] = q
    return {w: m for w, m in mult.items() if m}


def orbit(w):
    n = len(w); out = set()
    for p in set(permutations(w)):
        for sg in product((1, -1), repeat=n):
            if sum(1 for s in sg if s < 0) % 2 == 0:
                out.add(tuple(s * x for s, x in zip(sg, p)))
    return out


def all_weights(L):
    out = {}
    for w, m in freudenthal(L).items():
        for v in orbit(w):
            out[v] = m
    return out


def weyl_dim(L):
    n = len(L); r = rho(n); num = F(1)
    for a in pos_roots(n):
        num *= F(ip(add(L, r), a), ip(r, a))
    assert num.denominator == 1
    return int(num)


# ---- SU(4) = D_3 ----
def su4_to_d3(lab):
    a, b, c = lab          # 4 = [1,0,0] <-> (1/2,1/2,1/2)
    return (2 * b + a + c, a + c, a - c)   # doubled


def d3_to_su4(m):          # doubled dominant D3 weight
    m1, m2, m3 = m
    return ((m2 + m3) // 2, (m1 - m2) // 2, (m2 - m3) // 2)


def su4_dim(lab):
    a, b, c = lab
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12


@lru_cache(maxsize=None)
def su4_data(lab):
    """(dim, T, A, quadrality) from the weight system. T(4)=1/2, A(4)=1."""
    W = all_weights(su4_to_d3(lab))
    d = sum(W.values())
    assert d == su4_dim(lab)
    T = sum(F(m * w[0] * w[0], 4) for w, m in W.items()) / 2
    A = sum(F(m * (w[0] + w[1] + w[2]) ** 3, 8) for w, m in W.items()) / 3
    assert A.denominator == 1
    q = (lab[0] + 2 * lab[1] + 3 * lab[2]) % 4
    return d, T, int(A), q


def t2(m):
    return F(m * (m * m - 1), 12)


def conj(ir):
    (a, b, c), m, n = ir
    return ((c, b, a), m, n)


def irdim(ir):
    return su4_dim(ir[0]) * ir[1] * ir[2]


def indices(ir):
    """(T4, TL, TR, A) of the K-irreducible (R,m,n)."""
    R, m, n = ir
    d, T, A, q = su4_data(R)
    return T * m * n, d * n * t2(m), d * m * t2(n), A * m * n


def is_chiral(ms):
    """ms: dict irrep -> multiplicity. Mass-term notion on K: no self-conjugate irrep (all real on K), no conj pair."""
    for ir in ms:
        cj = conj(ir)
        if cj == ir or cj in ms:
            return False
    return True


def name(ir):
    return "(%s,%d,%d)" % ("".join(map(str, ir[0])), ir[1], ir[2])


# ---- branching D5 -> D3 x D2 by the alternating sum ----
def wk_elements():
    els = []
    for p in permutations(range(3)):
        sgp = 1
        for i in range(3):
            for j in range(i + 1, 3):
                if p[i] > p[j]:
                    sgp = -sgp
        for sg in product((1, -1), repeat=3):
            if sum(1 for s in sg if s < 0) % 2 == 0:
                for sw in (0, 1):
                    for fl in (1, -1):
                        els.append((p, sg, sw, fl, sgp * (-1 if sw else 1)))
    return els


WK = wk_elements()
RHOK = (4, 2, 0, 2, 0)


def act(el, w):
    p, sg, sw, fl, _ = el
    a = [sg[i] * w[p[i]] for i in range(3)]
    b = [w[3], w[4]]
    if sw:
        b = [b[1], b[0]]
    b = [fl * b[0], fl * b[1]]
    return tuple(a + b)


def branch(L):
    """K-content of the D5 irreducible with highest weight L (doubled): dict ((a,b,c),m,n) -> multiplicity."""
    W = all_weights(L)
    out = {}
    for mu in W:
        if not (mu[0] >= mu[1] >= abs(mu[2]) and mu[3] >= abs(mu[4])):
            continue
        s = 0
        x = add(mu, RHOK)
        for el in WK:
            v = add(act(el, x), RHOK, -1)
            s += el[4] * W.get(v, 0)
        assert s >= 0
        if s:
            ir = (d3_to_su4(mu[:3]), (mu[3] + mu[4]) // 2 + 1, (mu[3] - mu[4]) // 2 + 1)
            out[ir] = s
    assert sum(irdim(ir) * k for ir, k in out.items()) == sum(W.values())
    return out, W
