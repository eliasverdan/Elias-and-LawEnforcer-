"""so10s_chars.py -- exact SO(10) character counts for Test SO10S (protocol S2).

Weights are written in the orthogonal basis e_1..e_5 and doubled, so that spinor weights are integers.
W(D5) = signed permutations with an even number of sign changes (1920 elements); sgn(w) = sign of the permutation.
Multiplicity of the irrep lambda in a (virtual) character with weight multiplicities m (Brauer-Racah):
    c_lambda = sum_w sgn(w) m(w(lambda + rho) - rho),   rho = (4,3,2,1,0)  (doubled: (8,6,4,2,0)).
Plethysms from power sums: Sym^2 = (p1^2 + p2)/2, Sym^3 = (p1^3 + 3 p1 p2 + 2 p3)/6,
Sym^4 = (p1^4 + 6 p1^2 p2 + 3 p2^2 + 8 p1 p3 + 6 p4)/24, with p_k the Adams operation mu -> k mu.
"""
import itertools
from collections import defaultdict
from fractions import Fraction as Fr

RHO2 = (8, 6, 4, 2, 0)


def perm_sign(p):
    p = list(p)
    s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s


WEYL = []
for _perm in itertools.permutations(range(5)):
    _sp = perm_sign(_perm)
    for _fl in itertools.product((1, -1), repeat=5):
        if _fl.count(-1) % 2 == 0:
            WEYL.append((_perm, _fl, _sp))
assert len(WEYL) == 1920


def wact(w, mu):
    perm, fl, _ = w
    return tuple(fl[i] * mu[perm[i]] for i in range(5))


def add(a, b, s=1):
    return tuple(x + s * y for x, y in zip(a, b))


# ----------------------------------------------------------------------------------------------- characters (dicts)
def ch_from_list(ws):
    d = defaultdict(int)
    for w in ws:
        d[tuple(w)] += 1
    return dict(d)


def mul(a, b):
    d = defaultdict(int)
    for mu, x in a.items():
        for nu, y in b.items():
            d[add(mu, nu)] += x * y
    return {k: v for k, v in d.items() if v}


def lin(*terms):
    """sum of (Fraction coefficient, character); result must be integral."""
    d = defaultdict(Fr)
    for c, ch in terms:
        for mu, x in ch.items():
            d[mu] += c * x
    out = {}
    for mu, v in d.items():
        if v:
            assert v.denominator == 1, 'non-integral character'
            out[mu] = int(v)
    return out


def adams(a, k):
    return {tuple(k * x for x in mu): m for mu, m in a.items()}


def conj(a):
    return {tuple(-x for x in mu): m for mu, m in a.items()}


def sym2(a):
    return lin((Fr(1, 2), mul(a, a)), (Fr(1, 2), adams(a, 2)))


def sym3(a):
    a2 = mul(a, a)
    return lin((Fr(1, 6), mul(a2, a)), (Fr(1, 2), mul(a, adams(a, 2))), (Fr(1, 3), adams(a, 3)))


def mult_at(a, b, nu):
    """the multiplicity of nu in a * b without forming the product (iterates over the smaller character)."""
    if len(b) < len(a):
        a, b = b, a
    s = 0
    for mu, x in a.items():
        y = b.get(add(nu, mu, -1))
        if y:
            s += x * y
    return s


def c_lambda_prod(a, b, lam):
    lr = add(lam, RHO2)
    return sum(w[2] * mult_at(a, b, add(wact(w, lr), RHO2, -1)) for w in WEYL)


def c_lambda(a, lam):
    lr = add(lam, RHO2)
    return sum(w[2] * a.get(add(wact(w, lr), RHO2, -1), 0) for w in WEYL)


def singlets_sym4(a):
    a2 = mul(a, a)
    p2 = adams(a, 2)
    z = (0, 0, 0, 0, 0)
    tot = (c_lambda_prod(a2, a2, z) + 6 * c_lambda_prod(a2, p2, z) + 3 * c_lambda_prod(p2, p2, z)
           + 8 * c_lambda_prod(a, adams(a, 3), z) + 6 * c_lambda(adams(a, 4), z))
    assert tot % 24 == 0
    return tot // 24


def dim_irrep(lam):
    lr = add(lam, RHO2)
    num = den = 1
    for i in range(5):
        for j in range(i + 1, 5):
            num *= lr[i] ** 2 - lr[j] ** 2
            den *= RHO2[i] ** 2 - RHO2[j] ** 2
    q = Fr(num, den)
    assert q.denominator == 1
    return int(q)


def dominant(mu):
    return mu[0] >= mu[1] >= mu[2] >= mu[3] >= abs(mu[4])


def decompose(a):
    """[(highest weight (undoubled), multiplicity, dimension)] for a character a."""
    out = []
    for mu in sorted(a, reverse=True):
        if dominant(mu):
            c = c_lambda(a, mu)
            if c:
                out.append((tuple(Fr(x, 2) for x in mu), c, dim_irrep(mu)))
    return out


def fmt_dec(dec):
    return ' + '.join((f'{c}x' if c != 1 else '') + f'{d}' for (_, c, d) in sorted(dec, key=lambda t: t[2]))


# ----------------------------------------------------------------------------------------------- the representations
def ch_vec10():
    ws = []
    for k in range(5):
        for s in (2, -2):
            w = [0] * 5
            w[k] = s
            ws.append(w)
    return ch_from_list(ws)


def ch_16():
    return ch_from_list([w for w in itertools.product((1, -1), repeat=5) if w.count(-1) % 2 == 0])


def ch_126():
    ws = [w for w in itertools.product((2, -2), repeat=5) if w.count(-2) % 2 == 0]
    for zeros in itertools.combinations(range(5), 2):
        rest = [k for k in range(5) if k not in zeros]
        for sg in itertools.product((2, -2), repeat=3):
            w = [0] * 5
            for k, s in zip(rest, sg):
                w[k] = s
            ws.append(w)
    for k in range(5):
        for s in (2, -2):
            w = [0] * 5
            w[k] = s
            ws += [w] * 3
    assert len(ws) == 126
    return ch_from_list(ws)


def run_counts(say):
    """prints and returns the S2 counts."""
    out = {}
    c10, c16, c126 = ch_vec10(), ch_16(), ch_126()
    c126b = conj(c126)
    z = (0, 0, 0, 0, 0)
    # highest weight of the 126 must be (1,1,1,1,1) (doubled 2,2,2,2,2) with dimension 126
    dec126 = decompose(c126)
    say('   126 itself:', dec126)
    out['126_is_irrep'] = (len(dec126) == 1 and dec126[0][1] == 1 and dec126[0][2] == 126)
    s2 = sym2(c126)
    out['dec_sym2_126'] = decompose(s2)
    say('   Sym^2(126) =', fmt_dec(out['dec_sym2_126']),
        '  highest weights', [h for h, _, _ in out['dec_sym2_126']])
    t = mul(c126, c126b)
    out['dec_126x126b'] = decompose(t)
    say('   126 x 126bar =', fmt_dec(out['dec_126x126b']),
        '  highest weights', [h for h, _, _ in out['dec_126x126b']])
    lam2 = lin((Fr(1, 2), mul(c126, c126)), (Fr(-1, 2), adams(c126, 2)))
    out['dec_lam2_126'] = decompose(lam2)
    say('   Lambda^2(126) =', fmt_dec(out['dec_lam2_126']))
    s4_16 = lin((Fr(1, 24), mul(mul(c16, c16), mul(c16, c16))), (Fr(1, 4), mul(mul(c16, c16), adams(c16, 2))),
                (Fr(1, 8), mul(adams(c16, 2), adams(c16, 2))), (Fr(1, 3), mul(c16, adams(c16, 3))),
                (Fr(1, 4), adams(c16, 4)))
    out['dec_sym4_16'] = decompose(s4_16)
    say('   Sym^4(16) =', fmt_dec(out['dec_sym4_16']))
    s2b = conj(s2)
    out['n22'] = c_lambda_prod(s2, s2b, z)
    out['n40'] = singlets_sym4(c126)
    s3 = sym3(c126)
    out['n31'] = c_lambda_prod(s3, c126b, z)
    out['n30'] = c_lambda(s3, z)
    out['n21'] = c_lambda_prod(s2, c126b, z)
    say(f"   SO(10) singlets: Sym2(126) x Sym2(126bar) {out['n22']}; Sym4(126) {out['n40']}; "
        f"Sym3(126) x 126bar {out['n31']}; Sym3(126) {out['n30']}; Sym2(126) x 126bar {out['n21']}")
    c1p54 = sym2(c10)                                   # 1 + 54
    s2phi = sym2(c1p54)                                 # Sym^2(1 + 54)
    out['phi_cubic_herm'] = c_lambda_prod(c1p54, t, z)
    out['phi_cubic_hol'] = c_lambda_prod(c1p54, s2, z)
    out['phi_quart_herm'] = c_lambda_prod(s2phi, t, z)
    out['phi_quart_hol'] = c_lambda_prod(s2phi, s2, z)
    say(f"   Phi couplings (Phi in 1 + 54): cubic Hermitian {out['phi_cubic_herm']}, cubic holomorphic "
        f"{out['phi_cubic_hol']}; quartic Hermitian {out['phi_quart_herm']}, quartic holomorphic {out['phi_quart_hol']}")
    c54 = dict(c1p54)
    c54[z] -= 1
    # 54 inside 126 x 126bar and inside Sym^2(126): multiplicity of the irrep (2,0,0,0,0) (doubled (4,0,0,0,0))
    out['mult54_ph'] = c_lambda(t, (4, 0, 0, 0, 0))
    out['mult54_pp'] = c_lambda(s2, (4, 0, 0, 0, 0))
    out['mult770_sym2_54'] = c_lambda(sym2(c54), (4, 4, 0, 0, 0))
    out['mult210_sym2_1p54'] = c_lambda(s2phi, (2, 2, 2, 2, 0))
    say(f"   multiplicity of the 54 in 126 x 126bar {out['mult54_ph']}, in Sym2(126) {out['mult54_pp']}; "
        f"770 in Sym2(54) {out['mult770_sym2_54']}; 210 in Sym2(1 + 54) {out['mult210_sym2_1p54']}")
    out['weights126'] = c126
    return out
