"""kkt_run.py -- the frozen protocol RESULTS_2026-09-27_kk_thresholds.md (frozen 27 Sep 2026): Kaluza-Klein threshold
corrections to the radius ratio R5/R3 and the geometric doublet-triplet question.

K0 controls (zeta machinery: square and rectangular torus, S^3 operators, odd-nu sum, a convergent-region check;
multiplicity engine; Test M's central trajectory); T1 the tree-level flux correction (exact moments, the 2x2 vector
system, the corrected free ratio); T2 UV control; T3 one-loop KK thresholds (recorded estimate: flux-vacuum vector
operator with the metric-form pairs, Casimir scalars, zeta-regularised factorised heat traces, power-law diagnostic);
T4 the label.
"""
import sys, pathlib, hashlib, json, time, math, itertools, traceback
from fractions import Fraction
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
sys.path.append(str(HERE / '_deps'))            # mpmath; numpy stays the runtime's (as in the hybrid test)
import mpmath as mp

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_kk_thresholds.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '4808b06187186092491bb8057bf9d4dd05d59550ec1645047c38065e482c367a'
ENGINE_HASHES = {
    'pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
    'pl_common.py': 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e',
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
    'mp_common.py': '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0',
}
REC = dict(tests={}, status={}, labels={})
T0 = time.time()
mp.mp.dps = 30
TC_MAIN, TC_CHECK = mp.mpf('0.01'), mp.mpf('0.02')
PMAX = 10                                  # asymptotic terms kept: exponents <= PMAX
JMAX = 16                                  # per-sphere expansion depth (integer powers)
KCOSH = 16                                 # cosh-series depth for the paired vector branches
SQ53 = math.sqrt(5.0 / 3.0)
MPLR = 2.435e18


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup():
    data = PROTO.read_bytes()
    h = hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    ok = True
    for name, exp in ENGINE_HASHES.items():
        s = sha_file(HERE / name)
        say('%s sha256 = %s -> %s' % (name, s, 'PASS' if s == exp else 'FAIL'))
        ok = ok and s == exp
    if not ok:
        sys.exit(3)
    say('source_sha256 kkt_run.py =', sha_file(__file__))
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'mpmath', mp.__version__, 'dps', mp.mp.dps)


def guarded(name):
    def deco(fn):
        def run():
            say('\n' + '=' * 100 + '\n' + name + '\n' + '=' * 100)
            try:
                ok = fn()
                REC['status'][name] = ok if isinstance(ok, str) else ('PASS' if ok else 'FAIL')
            except Exception:
                say(traceback.format_exc())
                REC['status'][name] = 'INCONCLUSIVE (crash)'
                ok = None
            say('-> %s: %s' % (name, REC['status'][name]))
            return ok
        run.__name__ = fn.__name__
        return run
    return deco


def check(label, cond, detail=''):
    say('  [%s] %s   %s' % ('PASS' if cond else 'FAIL', label, detail))
    return bool(cond)


def fr(x):
    x = Fraction(x)
    return mp.mpf(x.numerator) / x.denominator


# ================================================================================================================
# 1. group theory: SO(6) ~ SU(4) irreps lam = (l1,l2,l3); SO(4) ~ SU(2)_L x SU(2)_R irreps mu = (m1,m2)
# ================================================================================================================
def dim6(l):
    L = (l[0] + 2, l[1] + 1, l[2])
    return Fraction((L[0] ** 2 - L[1] ** 2) * (L[0] ** 2 - L[2] ** 2) * (L[1] ** 2 - L[2] ** 2), 12)


def C6(l):
    return Fraction(l[0] * (l[0] + 4) + l[1] * (l[1] + 2) + l[2] * l[2])


def Tidx4(l):                               # SU(4) Dynkin index, T(4) = 1/2 (C6(6) = 5, T(6) = 1)
    return dim6(l) * C6(l) / 30


def dim4(m):
    return Fraction((m[0] + m[1] + 1) * (m[0] - m[1] + 1))


def C4(m):
    return Fraction(m[0] * (m[0] + 2) + m[1] * m[1])


def TidxL(m):                               # SU(2)_L index times dim of SU(2)_R
    jl = Fraction(m[0] + m[1], 2); jr = Fraction(m[0] - m[1], 2)
    return (2 * jr + 1) * jl * (jl + 1) * (2 * jl + 1) / 3


def par6(l):
    return (-1) ** (l[0] + l[1] + l[2])


def par4(m):
    return (-1) ** (m[0] + m[1])


# families: key -> (irrep(l), alpha, beta0, parity offset) with C = (l + alpha)^2 - beta0 and (-1)^{|irrep|} = (-1)^{l+off}
FAM5 = {'f0': (lambda l: (l, 0, 0), 2, 4, 0), 'f1': (lambda l: (l, 1, 0), 2, 1, 1),
        'f1p': (lambda l: (l, 1, 1), 2, 0, 0), 'f1m': (lambda l: (l, 1, -1), 2, 0, 0),
        'f2': (lambda l: (l, 2, 0), 2, -4, 0)}
FAM3 = {'g0': (lambda l: (l, 0), 1, 1, 0), 'g1p': (lambda l: (l, 1), 1, 0, 1), 'g1m': (lambda l: (l, -1), 1, 0, 1),
        'g2p': (lambda l: (l, 2), 1, -3, 0), 'g2m': (lambda l: (l, -2), 1, -3, 0)}
FIB5 = {'00': [('f0', 0)], '10': [('f0', 1), ('f1', 1)], '11': [('f1', 1), ('f1p', 1), ('f1m', 1)],
        '20': [('f0', 2), ('f1', 2), ('f2', 2)]}
FIB3 = {'0': [('g0', 0)], '1': [('g0', 1), ('g1p', 1), ('g1m', 1)],
        '2': [('g0', 2), ('g1p', 2), ('g1m', 2), ('g2p', 2), ('g2m', 2)]}
LAM5 = {0: '00', 1: '10', 2: '11', 3: '11', 4: '10', 5: '00'}
LAM3 = {0: '0', 1: '1', 2: '1', 3: '0'}


def branch_so6(lam):
    l1, l2, l3 = lam
    return [(m1, m2) for m1 in range(l2, l1 + 1) for m2 in range(abs(l3), l2 + 1)]


def branch_so4(lam):
    return list(range(abs(lam[1]), lam[0] + 1))


P5 = {0: (0, 0), 1: (1, 0), 2: (1, 1), 3: (1, 1), 4: (1, 0), 5: (0, 0)}
P3 = {0: 0, 1: 1, 2: 1, 3: 0}


def coexact_direct(l6, l4, k):              # the hybrid test's recursion (reference for K0(iv))
    m5 = [sum(1 for m in branch_so6(l6) if m == P5[p]) for p in range(6)]
    m3 = [sum(1 for m in branch_so4(l4) if m == P3[q]) for q in range(4)]
    om = [sum(m5[p] * m3[kk - p] for p in range(6) if 0 <= kk - p <= 3) for kk in range(9)]
    triv = (tuple(l6) == (0, 0, 0) and tuple(l4) == (0, 0))
    H = [1 if triv and kk in (0, 3, 5, 8) else 0 for kk in range(9)]
    co = []
    for kk in range(9):
        co.append(om[kk] - (co[kk - 1] if kk else 0) - H[kk])
    return co[k]


# ---- multiplicity expressions: {(fam5, lmin5, fam3, lmin3, sh5, sh3, cq5, cq3): count} ----
# sh = constant added to that sphere's Casimir; cq > 0 = paired vector branches 2 cosh(t sqrt(cq C)) on that sphere
def expr_add(e, other, c=1):
    for k, v in other.items():
        e[k] = e.get(k, 0) + c * v
        if e[k] == 0:
            del e[k]
    return e


def expr_prod(k5, k3, c=1):
    e = {}
    for (f5, l5) in FIB5[k5]:
        for (f3, l3) in FIB3[k3]:
            key = (f5, l5, f3, l3, 0, 0, 0, 0)
            e[key] = e.get(key, 0) + c
    return e


def omega_expr(k):
    e = {}
    for p in range(6):
        q = k - p
        if 0 <= q <= 3:
            expr_add(e, expr_prod(LAM5[p], LAM3[q]))
    return e


def coexact_expr(k):
    e = {}
    for j in range(k + 1):
        expr_add(e, omega_expr(j), (-1) ** (k - j))
    return e


def in_family(side, fam, lmin, irrep):
    F = FAM5 if side == 5 else FAM3
    l = irrep[0]
    return l >= lmin and tuple(F[fam][0](l)) == tuple(irrep)


def expr_eval(e, l6, l4):
    return sum(v for k, v in e.items() if in_family(5, k[0], k[1], l6) and in_family(3, k[2], k[3], l4))


# ================================================================================================================
# 2. the spectrum model: components (spin class, parity, multiplicity expression, explicit single modes)
#    explicit single modes: (l6, l4, A, B, mult) with m^2 a^2 = A + B rho^2
# ================================================================================================================
KILL = [((1, 1, 0), (0, 0)), ((0, 0, 0), (1, 1)), ((0, 0, 0), (1, -1))]
A5_PAIR = {('f1', 1, 'g0', 0, 0, 0, 8, 0): 1}                                  # metric (S^5 co-closed) + C4 partner
A3_PAIR = {('f0', 0, 'g1p', 1, 0, 0, 0, 4): 1, ('f0', 0, 'g1m', 1, 0, 0, 0, 4): 1}   # metric (S^3 co-closed) + C2 partner
A5_PART = {('f1', 1, 'g0', 0, 0, 0, 0, 0): 1}                                  # the C4 partners (in co_3), Casimir
A3_PART = {('f0', 0, 'g1p', 1, 0, 0, 0, 0): 1, ('f0', 0, 'g1m', 1, 0, 0, 0, 0): 1}   # the C2 partners (in co_1)


def build_components():
    comps = {}
    comps['G2'] = dict(spin=2, par=1, expr=expr_prod('00', '0'), extra=[])
    # paired vector branches (flux vacuum): zero branches at the Killing level removed
    comps['VA5'] = dict(spin=1, par=1, expr=dict(A5_PAIR), extra=[((1, 1, 0), (0, 0), 0, 0, -1)])
    comps['VA3'] = dict(spin=1, par=1, expr=dict(A3_PAIR),
                        extra=[((0, 0, 0), (1, 1), 0, 0, -1), ((0, 0, 0), (1, -1), 0, 0, -1)])
    comps['VB'] = dict(spin=1, par=1, expr={('f0', 1, 'g0', 1, 0, 0, 0, 0): 1}, extra=[])
    sym2 = {}
    expr_add(sym2, expr_prod('00', '0'), 2)
    expr_add(sym2, expr_prod('20', '0'))
    expr_add(sym2, expr_prod('00', '2'))
    expr_add(sym2, expr_prod('10', '1'))
    g0 = expr_add(dict(sym2), omega_expr(1), -1)
    comps['G0'] = dict(spin=0, par=1, expr=g0,
                       extra=[(l6, l4, C6(l6), C4(l4), 1) for (l6, l4) in KILL])
    co = {k: coexact_expr(k) for k in range(5)}
    comps['F4s0'] = dict(spin=0, par=1, expr=expr_add(dict(co[4]), co[1]), extra=[])
    comps['F4s1'] = dict(spin=1, par=1, expr=expr_add(expr_add(dict(co[3]), co[2]), A5_PART, -1), extra=[])
    comps['F2s0'] = dict(spin=0, par=1, expr=dict(co[2]), extra=[])
    comps['F2s1'] = dict(spin=1, par=1, expr=expr_add(expr_add(dict(co[1]), co[0]), A3_PART, -1), extra=[])
    comps['C3s0'] = dict(spin=0, par=-1, expr=expr_add(dict(co[3]), co[0]), extra=[])
    comps['C3s1'] = dict(spin=1, par=-1, expr=expr_add(dict(co[2]), co[1]), extra=[])
    return comps


def beta_spin(s, g):
    return (-1) ** (2 * s) * (2 * s + 1) * (1 - g * g * s * (s + 1)) / 6.0


# ================================================================================================================
# 3. heat traces
# ================================================================================================================
WEIGHTS = {('SU4', 5): lambda l: Tidx4(l), ('SU4', 3): lambda m: dim4(m),
           ('SU2L', 5): lambda l: dim6(l), ('SU2L', 3): lambda m: TidxL(m)}
_poly_cache = {}


def poly_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def fam_poly(side, fam, gauge):
    """Exact polynomial P(nu) = w(irrep(l = nu - alpha)) (Fraction coefficients, low to high)."""
    key = (side, fam, gauge)
    if key in _poly_cache:
        return _poly_cache[key]
    F = FAM5 if side == 5 else FAM3
    irr, alpha = F[fam][0], F[fam][1]
    w = WEIGHTS[(gauge, side)]
    N = 11
    nus = [alpha + 3 + i for i in range(N)]
    vals = [w(irr(nu - alpha)) for nu in nus]
    dd = list(vals); newton = [dd[0]]
    for j in range(1, N):
        dd = [(dd[i + 1] - dd[i]) / (nus[i + j] - nus[i]) for i in range(len(dd) - 1)]
        newton.append(dd[0])
    poly = [Fraction(0)]; basis = [Fraction(1)]
    for j in range(N):
        poly = [(poly[i] if i < len(poly) else 0) + (basis[i] if i < len(basis) else 0) * newton[j]
                for i in range(max(len(poly), len(basis)))]
        nb = [Fraction(0)] * (len(basis) + 1)
        for i, b in enumerate(basis):
            nb[i + 1] += b; nb[i] -= b * nus[j]
        basis = nb
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    _poly_cache[key] = poly
    return poly


def ser_add(a, b, c=1):
    for k, v in b.items():
        a[k] = a.get(k, 0) + c * v
    return a


def ser_mul(a, b, pmax):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = ka + kb
            if k <= pmax:
                out[k] = out.get(k, 0) + va * vb
    return out


def ser_exp(c, jmax):
    c = fr(c) if not isinstance(c, mp.mpf) else c
    return {Fraction(i): c ** i / mp.factorial(i) for i in range(jmax + 1)}


_zeta_cache = {}


def zeta_neg(m):
    if m not in _zeta_cache:
        _zeta_cache[m] = mp.zeta(-m)
    return _zeta_cache[m]


def eta_neg(m):
    return (1 - mp.mpf(2) ** (1 + m)) * zeta_neg(m)


def poly_series(P, nu0, alt, sg, jmax):
    """Asymptotic series of sum_{nu >= nu0} s(nu) P(nu) e^{-t nu^2}; s = sg (-1)^nu if alt else 1."""
    base = {}
    for k, pk in enumerate(P):
        if pk == 0:
            continue
        pk = fr(pk)
        if not alt:
            ser_add(base, {Fraction(-(k + 1), 2): pk * mp.gamma(mp.mpf(k + 1) / 2) / 2})
            for j in range(jmax + 1):
                ser_add(base, {Fraction(j): pk * zeta_neg(k + 2 * j) * (-1) ** j / mp.factorial(j)})
            for nu in range(1, nu0):
                for j in range(jmax + 1):
                    ser_add(base, {Fraction(j): -pk * mp.mpf(nu) ** k * (-(nu * nu)) ** j / mp.factorial(j)})
        else:
            for j in range(jmax + 1):
                ser_add(base, {Fraction(j): sg * pk * (-eta_neg(k + 2 * j)) * (-1) ** j / mp.factorial(j)})
            for nu in range(1, nu0):
                for j in range(jmax + 1):
                    ser_add(base, {Fraction(j): -sg * pk * (-1) ** nu * mp.mpf(nu) ** k * (-(nu * nu)) ** j
                                   / mp.factorial(j)})
    return base


_fs_cache = {}


def fam_series(side, fam, lmin, gauge, alt, shift, cq):
    """Asymptotic series (t -> 0) of sum_{l >= lmin} s(l) w(l) exp(-t (C(l) + shift)) [x 2 cosh(t sqrt(cq C)) if cq]."""
    key = (side, fam, lmin, gauge, alt, shift, cq)
    if key in _fs_cache:
        return _fs_cache[key]
    F = FAM5 if side == 5 else FAM3
    irr, alpha, beta0, off = F[fam]
    nu0 = lmin + alpha
    P = fam_poly(side, fam, gauge)
    sg = (-1) ** ((off - alpha) % 2)
    if not cq:
        base = poly_series(P, nu0, alt, sg, JMAX)
    else:
        # 2 cosh(t sqrt(cq C)) = 2 sum_k (cq C)^k t^{2k}/(2k)!,  C = nu^2 - beta0 (the shift is outside the cosh)
        Cpoly = [Fraction(-beta0), Fraction(0), Fraction(1)]
        base = {}
        Pk = list(P)
        for k in range(KCOSH + 1):
            if k > 0:
                Pk = poly_mul(Pk, Cpoly)
            sk = poly_series(Pk, nu0, alt, sg, JMAX)
            fac = 2 * mp.mpf(cq) ** k / mp.factorial(2 * k)
            ser_add(base, {e + 2 * k: v for e, v in sk.items() if e + 2 * k <= JMAX}, fac)
    out = ser_mul(base, ser_exp(beta0 - shift, JMAX), Fraction(JMAX))
    _fs_cache[key] = out
    return out


SUMCACHE = {}


def fam_sum(side, fam, lmin, gauge, alt, shift, cq, t):
    key = (side, fam, lmin, gauge, alt, shift, cq, t)
    if key in SUMCACHE:
        return SUMCACHE[key]
    F = FAM5 if side == 5 else FAM3
    irr, alpha, beta0, off = F[fam]
    w = WEIGHTS[(gauge, side)]
    L = int(math.sqrt((mp.mp.dps + 15) * 2.3026 / float(t))) + 12 + (int(3 * math.sqrt(cq)) if cq else 0)
    s = mp.mpf(0)
    for l in range(lmin, lmin + L):
        irrep = irr(l)
        C = C6(irrep) if side == 5 else C4(irrep)
        term = fr(w(irrep)) * mp.exp(-t * fr(C + shift))
        if cq:
            term *= 2 * mp.cosh(t * mp.sqrt(cq * fr(C)))
        if alt:
            term *= (-1) ** ((l + off) % 2)
        s += term
    SUMCACHE[key] = s
    return s


class HeatTrace:
    """K(t) = sum_components coef * [parity-projected factorised sums] for one gauge factor at fixed rho."""

    def __init__(self, parts, gauge, rho):
        self.parts, self.gauge, self.rho = parts, gauge, mp.mpf(rho)

    def _weight(self, l6, l4):
        return fr(WEIGHTS[(self.gauge, 5)](l6) * WEIGHTS[(self.gauge, 3)](l4))

    def K(self, t):
        t = mp.mpf(t)
        r2 = self.rho ** 2
        tot = mp.mpf(0)
        for coef, comp in self.parts:
            par = comp['par']
            acc = mp.mpf(0)
            for (f5, a5, f3, a3, s5, s3, c5, c3), v in comp['expr'].items():
                u = fam_sum(5, f5, a5, self.gauge, False, s5, c5, t) * fam_sum(3, f3, a3, self.gauge, False, s3, c3, t * r2)
                w = fam_sum(5, f5, a5, self.gauge, True, s5, c5, t) * fam_sum(3, f3, a3, self.gauge, True, s3, c3, t * r2)
                acc += v * (u + par * w) / 2
            for (l6, l4, A, B, mult) in comp['extra']:
                if par6(l6) * par4(l4) != par:
                    continue
                acc += mult * self._weight(l6, l4) * mp.exp(-t * (fr(A) + fr(B) * r2))
            tot += coef * acc
        return tot

    def series(self):
        r2 = self.rho ** 2
        tot = {}
        for coef, comp in self.parts:
            par = comp['par']
            for (f5, a5, f3, a3, s5, s3, c5, c3), v in comp['expr'].items():
                for alt, pf in ((False, mp.mpf(1) / 2), (True, mp.mpf(par) / 2)):
                    A = fam_series(5, f5, a5, self.gauge, alt, s5, c5)
                    B = fam_series(3, f3, a3, self.gauge, alt, s3, c3)
                    B = {k: val * mp.power(r2, fr(k)) for k, val in B.items()}
                    ser_add(tot, ser_mul(A, B, Fraction(PMAX)), coef * v * pf)
            for (l6, l4, A0, B0, mult) in comp['extra']:
                if par6(l6) * par4(l4) != par:
                    continue
                ser_add(tot, ser_exp(-(fr(A0) + fr(B0) * r2), PMAX), coef * mult * self._weight(l6, l4))
        return {k: v for k, v in tot.items() if k <= PMAX}

    def min_mass2(self, lmax=6):
        """Smallest m^2 a^2 among weighted modes (l <= lmax) in the expression terms (assertion)."""
        r2 = float(self.rho ** 2)
        mins = []
        for coef, comp in self.parts:
            for (f5, a5, f3, a3, s5, s3, c5, c3), v in comp['expr'].items():
                for l5 in range(a5, lmax):
                    for l3 in range(a3, lmax):
                        i6, i4 = FAM5[f5][0](l5), FAM3[f3][0](l3)
                        if par6(i6) * par4(i4) != comp['par']:
                            continue
                        if float(self._weight(i6, i4)) == 0.0:
                            continue
                        c6, c4 = float(C6(i6)), float(C4(i4))
                        e5 = [c6 + s5] if not c5 else [c6 + s5 + math.sqrt(c5 * c6), c6 + s5 - math.sqrt(c5 * c6)]
                        e3 = [c4 + s3] if not c3 else [c4 + s3 + math.sqrt(c3 * c4), c4 + s3 - math.sqrt(c3 * c4)]
                        for x5 in e5:
                            for x3 in e3:
                                m2 = x5 + r2 * x3
                                zero = any((i6, i4) == (l6, l4) and abs(A + B * r2) < 1e-12 for (l6, l4, A, B, mult)
                                           in comp['extra'] if mult < 0)
                                if not (zero and abs(m2) < 1e-9):
                                    mins.append(m2)
        return min(mins) if mins else float('inf')


def zeta_data(ht, tc=TC_MAIN, s=None):
    """zeta(0), zeta'(0) (s None) or zeta(s) from the heat trace ht, split at tc (protocol rule 4)."""
    ser = ht.series()
    if s is None:
        c0 = ser.get(Fraction(0), mp.mpf(0))
        tail = mp.mpf(0)
        for p, c in ser.items():
            if p != 0:
                pf = fr(p)
                tail += c * tc ** pf / pf
        integ = mp.quad(lambda t: ht.K(t) / t, [tc, mp.mpf('0.1'), mp.mpf('0.5'), 2, 8, 32, 128, mp.inf])
        return c0, tail + c0 * (mp.log(tc) + mp.euler) + integ
    s = mp.mpf(s)
    tail = mp.mpf(0)
    for p, c in ser.items():
        pf = fr(p)
        tail += c * tc ** (s + pf) / (s + pf)
    integ = mp.quad(lambda t: ht.K(t) * t ** (s - 1), [tc, mp.mpf('0.1'), mp.mpf('0.5'), 2, 8, 32, 128, mp.inf])
    return (tail + integ) / mp.gamma(s)


def power_part(ht, La):
    """(1/16pi^2) sum_{p<0} c_p (La)^{-2p}/(-p): the power-law terms the zeta scheme drops (proper-time cutoff)."""
    ser = ht.series()
    return sum(c * mp.power(mp.mpf(La), -2 * fr(p)) / (-fr(p)) for p, c in ser.items() if p < 0) / (16 * mp.pi ** 2)


class Simple:
    """Generic heat trace for the analytic controls: K(t) = f(t), series given."""

    def __init__(self, K, series):
        self._K, self._s = K, series

    def K(self, t):
        return self._K(mp.mpf(t))

    def series(self):
        return {k: v for k, v in self._s.items() if k <= PMAX}


# ================================================================================================================
# 4. engine trajectories (as in the null-direction and hybrid tests)
# ================================================================================================================
TRAJ = {}


def solve_traj(content, n, kw):
    import mp_common as M
    E, J = M.E, M.J
    u0, Mt0 = M.content_guess(content, say)
    state = dict(u=np.array(u0, float), Mt=Mt0, s=None)
    with J.swap_content(M.CONTENTS[content]):
        s = M.q_at(n, kw, state, (np.array(u0, float), Mt0))
    return s, E


def solve_scale(tr, E, which, c):
    from scipy.optimize import brentq
    idx = {'g4': 0, 'gL': 1}[which]
    lo, hi = tr.tm + 1e-6, tr.t_start - 1e-6
    f = lambda t: E.ps_state(tr, t)[0][idx] - c * math.exp(t) / MPLR
    if f(lo) * f(hi) > 0:
        return None
    return math.exp(brentq(f, lo, hi, xtol=1e-12))


def gcoup(tr, E, mu):
    y = E.ps_state(tr, math.log(mu))[0]
    return float(y[0]), float(y[1])


RUNS = [('central (LRT, Test M)', 'LRT', 1.5583386, {}), ('composite (sibling)', 'composite', 1.46204, {}),
        ('LRT, one-loop PS gauge (W2)', 'LRT', 1.5500, dict(ps_gl=1))]
W_EXP = (16.117, 17.774)


@guarded('K0 controls: zeta machinery, multiplicity engine, Test M trajectory')
def test_K0():
    ok = True
    Ltop = lambda t: int(math.sqrt(50 * 2.3026 / float(t))) + 12
    # (i) square torus
    S = lambda t: sum(mp.exp(-t * n * n) for n in range(1, Ltop(t)))
    Sser = {Fraction(-1, 2): mp.sqrt(mp.pi) / 2, Fraction(0): mp.mpf(-1) / 2}
    tor = Simple(lambda t: 4 * S(t) + 4 * S(t) ** 2, ser_add(ser_add({}, Sser, 4), ser_mul(Sser, Sser, Fraction(PMAX)), 4))
    z0, zp = zeta_data(tor)
    bp = mp.log(mp.gamma(mp.mpf(1) / 4) ** 2 / (2 * mp.pi * mp.sqrt(2)))
    ex = -mp.log(2 * mp.pi) - 2 * bp
    ok &= check('(i) square torus: Z(0) = -1, Z\'(0) = %s' % mp.nstr(ex, 15), abs(z0 + 1) < 1e-10 and abs(zp - ex) < 1e-10,
                'Z(0) %s, Z\'(0) %s' % (mp.nstr(z0, 12), mp.nstr(zp, 15)))
    # (vi) rectangular torus at rho = 1.32: K = theta(t) theta(rho^2 t) - 1
    rho = mp.mpf('1.32'); r2 = rho ** 2
    th = lambda t: 1 + 2 * S(t)
    thser = {Fraction(-1, 2): mp.sqrt(mp.pi), Fraction(0): mp.mpf(0)}
    th2ser = {k: v * mp.power(r2, fr(k)) for k, v in thser.items()}
    rser = ser_add(ser_mul(thser, th2ser, Fraction(PMAX)), {Fraction(0): mp.mpf(-1)})
    rect = Simple(lambda t: th(t) * th(t * r2) - 1, rser)
    z0, zp = zeta_data(rect)
    q = mp.exp(-2 * mp.pi * rho)
    eta = mp.power(q, mp.mpf(1) / 24) * mp.nprod(lambda k: 1 - q ** k, [1, mp.inf])
    ex = -2 * mp.log(2 * mp.pi * eta ** 2)
    ok &= check('(vi) rectangular torus rho = 1.32: Z(0) = -1, Z\'(0) = -2 ln(2 pi eta(i rho)^2) = %s' % mp.nstr(ex, 15),
                abs(z0 + 1) < 1e-10 and abs(zp - ex) < 1e-10, 'Z(0) %s, Z\'(0) %s' % (mp.nstr(z0, 12), mp.nstr(zp, 15)))
    # (ii) eigenvalues nu^2, multiplicity nu^2 (nu >= 1)
    s2 = Simple(lambda t: sum(n * n * mp.exp(-t * n * n) for n in range(1, Ltop(t))),
                poly_series([Fraction(0), Fraction(0), Fraction(1)], 1, False, 1, JMAX))
    z0, zp = zeta_data(s2)
    ex = -mp.zeta(3) / (2 * mp.pi ** 2)
    ok &= check('(ii) nu^2 with multiplicity nu^2: zeta(0) = 0, zeta\'(0) = -zeta(3)/2pi^2', abs(z0) < 1e-10
                and abs(zp - ex) < 1e-10, 'zeta(0) %s, zeta\'(0) %s vs %s' % (mp.nstr(z0, 12), mp.nstr(zp, 15), mp.nstr(ex, 15)))
    # (vii) S^3 Laplacian: nu^2 - 1, nu >= 2, multiplicity nu^2
    s3 = Simple(lambda t: sum(n * n * mp.exp(-t * (n * n - 1)) for n in range(2, Ltop(t))),
                ser_mul(poly_series([Fraction(0), Fraction(0), Fraction(1)], 2, False, 1, JMAX), ser_exp(1, JMAX),
                        Fraction(JMAX)))
    z0, zp = zeta_data(s3)
    ex = -mp.zeta(3) / (2 * mp.pi ** 2) - mp.log(mp.pi)
    ok &= check('(vii) S^3 Laplacian: zeta(0) = -1, zeta\'(0) = -zeta(3)/2pi^2 - ln pi', abs(z0 + 1) < 1e-10
                and abs(zp - ex) < 1e-10, 'zeta(0) %s, zeta\'(0) %s vs %s' % (mp.nstr(z0, 12), mp.nstr(zp, 15), mp.nstr(ex, 15)))
    # (viii) odd nu only: (1/2)(1 - (-1)^nu) nu^2 e^{-t nu^2}
    ser_u = poly_series([Fraction(0), Fraction(0), Fraction(1)], 1, False, 1, JMAX)
    ser_a = poly_series([Fraction(0), Fraction(0), Fraction(1)], 1, True, 1, JMAX)
    oddser = ser_add(ser_add({}, ser_u, mp.mpf(1) / 2), ser_a, -mp.mpf(1) / 2)
    s4 = Simple(lambda t: sum(n * n * mp.exp(-t * n * n) for n in range(1, Ltop(t), 2)), oddser)
    z0, zp = zeta_data(s4)
    ex = 3 * mp.zeta(3) / (2 * mp.pi ** 2)
    ok &= check('(viii) odd nu: zeta(0) = 0, zeta\'(0) = 3 zeta(3)/2pi^2', abs(z0) < 1e-10 and abs(zp - ex) < 1e-10,
                'zeta(0) %s, zeta\'(0) %s vs %s' % (mp.nstr(z0, 12), mp.nstr(zp, 15), mp.nstr(ex, 15)))
    # (iii) convergent region: spin-2 tower, SU(4), rho = 1.3, s = 9, Mellin vs direct sum (L = 260)
    comps = build_components()
    ht = HeatTrace([(1.0, comps['G2'])], 'SU4', 1.3)
    zm = zeta_data(ht, s=9)
    direct = mp.mpf(0); r2 = mp.mpf('1.3') ** 2
    for l5 in range(0, 260):
        for l3 in range(0, 260):
            if (l5 + l3) % 2 or (l5 == 0 and l3 == 0):
                continue
            l6, l4 = (l5, 0, 0), (l3, 0)
            direct += fr(Tidx4(l6) * dim4(l4)) * mp.power(fr(C6(l6)) + fr(C4(l4)) * r2, -9)
    rel = abs(zm / direct - 1)
    ok &= check('(iii) Mellin vs direct sum, PS-weighted spin-2 tower at s = 9', rel < 1e-8,
                'Mellin %s, direct %s, rel %.1e' % (mp.nstr(zm, 15), mp.nstr(direct, 15), float(rel)))
    # (iv) multiplicity engine; spin-0 non-negativity; dof counts
    bad = tested = 0
    irr6 = [(l1, l2, l3) for l1 in range(0, 5) for l2 in range(0, l1 + 1) for l3 in range(-l2, l2 + 1)]
    irr4 = [(m1, m2) for m1 in range(0, 5) for m2 in range(-m1, m1 + 1)]
    for l6 in irr6:
        for l4 in irr4:
            if l6 == (0, 0, 0) and l4 == (0, 0):
                continue
            for k in range(5):
                tested += 1
                if expr_eval(coexact_expr(k), l6, l4) != coexact_direct(l6, l4, k):
                    bad += 1
    g0n = min(expr_eval(comps['G0']['expr'], l6, l4) + sum(1 for (a, b) in KILL if a == l6 and b == l4)
              for l6 in irr6 for l4 in irr4 if not (l6 == (0, 0, 0) and l4 == (0, 0)))
    negF = min(expr_eval(comps[c]['expr'], l6, l4) for c in ('F4s1', 'F2s1') for l6 in irr6 for l4 in irr4
               if not (l6 == (0, 0, 0) and l4 == (0, 0)))
    dof_forms = [sum(math.comb(7, j) * math.comb(3, p - j) for j in range(0, p + 1) if 0 <= p - j <= 3) for p in (2, 3, 4)]
    ok &= check('(iv) co-exact multiplicities = hybrid recursion (%d cases); spin-0 and partner-subtracted form counts >= 0; '
                'dof 54 and C(10,p)' % tested, bad == 0 and g0n >= 0 and negF >= 0 and 5 + 21 + 28 == 54
                and dof_forms == [45, 120, 210], 'mismatches %d, min spin-0 %d, min form-vector %d' % (bad, g0n, negF))
    # (v) Test M central trajectory
    s, E = solve_traj('LRT', 1.5583386, {})
    pt = s['point']; tr = pt['tr']
    TRAJ[RUNS[0][0]] = (tr, E, pt)
    yk = pt['y_ktr']
    ok &= check('(v) Test M central reproduced', abs(pt['Mt'] - 173.527657) < 1e-5 and abs(yk[0] - 0.471958) < 1e-5
                and abs(yk[1] - 0.521331) < 1e-5, 'M_t %.6f, (g4, gL)(k_tr) = (%.6f, %.6f)' % (pt['Mt'], yk[0], yk[1]))
    REC['tests']['K0'] = dict(mult_mismatch=bad, min_spin0=g0n, min_form_vector=negF)
    return ok


# ================================================================================================================
# 5. T1 tree flux correction and T2 control
# ================================================================================================================
RAD = {}


@guarded('T1 tree-level flux correction: exact moments, the 2x2 vector system, the corrected free ratio')
def test_T1():
    global MPLR
    ok = True
    ids = {}
    for n in (5, 3):
        m2 = mp.mpf(1) / (n + 1)                              # <y_i^2> on the unit S^n
        K2 = 2 * m2                                            # |K|^2 = y1^2 + y2^2
        dK2 = 4 * (1 - 2 * m2)                                 # form norm |dK|^2 = 4 |P e1 ^ P e2|^2 = 4(1 - y1^2 - y2^2)
        ids[n] = dK2 / K2
    ok &= check('exact moments: int|dK|^2 / int|K|^2 = 2(n-1) (8 on S^5, 4 on S^3; form norm)',
                abs(ids[5] - 8) < 1e-25 and abs(ids[3] - 4) < 1e-25, 'S^5 %s, S^3 %s' % (ids[5], ids[3]))
    sysok = True
    for lamK in (8.0, 4.0):
        q = math.sqrt(lamK)
        Zinv_M = np.array([[q * q, -q], [-q * lamK, lamK]])
        ev = np.sort(np.linalg.eigvals(Zinv_M).real)
        w, V = np.linalg.eig(Zinv_M)
        v0 = V[:, np.argmin(np.abs(w))].real; v0 = v0 / v0[0]
        ZA, ZB = 1.0, 1.0 / lamK
        kin = ZA + q * q * ZB
        sysok &= abs(ev[0]) < 1e-12 and abs(ev[1] - 2 * lamK) < 1e-12 and abs(v0[1] - q) < 1e-12 and abs(kin - 2) < 1e-12
    ok &= check('2x2 (A, B) system: eigenvalues {0, 2 lambda_K}, massless eigenvector B = qA, kinetic factor 2', sysok)
    import mp_common as M
    MPLR = M.E.MPL_RED
    rows = {}
    for lab, content, n, kw in RUNS:
        if lab not in TRAJ:
            s2, E = solve_traj(content, n, kw)
            TRAJ[lab] = (s2['point']['tr'], E, s2['point'])
        tr, E, pt = TRAJ[lab]
        old = (solve_scale(tr, E, 'g4', math.sqrt(12.0)), solve_scale(tr, E, 'gL', math.sqrt(8.0)))
        new = (solve_scale(tr, E, 'g4', math.sqrt(6.0)), solve_scale(tr, E, 'gL', 2.0))
        mu0 = new[0]
        g4, gL = gcoup(tr, E, mu0)
        a = math.sqrt(6.0) / (g4 * MPLR); b = 2.0 / (gL * MPLR)
        rows[lab] = dict(old_mu5=old[0], old_mu3=old[1], old_ratio=old[1] / old[0], new_mu5=new[0], new_mu3=new[1],
                         new_ratio=new[1] / new[0], common_ratio=a / b, a=a, b=b,
                         window=[W_EXP[0] <= math.log10(x) <= W_EXP[1] for x in (new[0], new[1])])
        RAD[lab] = dict(a=a, b=b)
        say('    %-30s old: 1/R5 %.4e 1/R3 %.4e ratio %.5f | corrected: 1/R5 %.4e (10^%.3f) 1/R3 %.4e (10^%.3f) ratio %.5f '
            '(%+.3f %%) | common mu0: ratio %.5f | in W_exp: %s'
            % (lab, old[0], old[1], old[1] / old[0], new[0], math.log10(new[0]), new[1], math.log10(new[1]),
               new[1] / new[0], 100 * (new[1] / new[0] / (old[1] / old[0]) - 1), a / b, rows[lab]['window']))
    REC['labels']['flux doubling'] = 'CONFIRMED' if ok else 'NOT CONFIRMED'
    REC['tests']['T1'] = dict(ratios=rows, killing_identity={str(k): float(v) for k, v in ids.items()})
    return ok


def control(a, b, Ns=309.0):
    vol = math.pi ** 5 * a ** 5 * b ** 3
    M12 = (MPLR ** 2 / vol) ** 0.1
    fac = lambda N: ((4 * math.pi) ** 6 * math.gamma(6) / N) ** 0.1
    Ls, Ls0 = M12 * fac(Ns), M12 * fac(1.0)
    U = lambda L: 0.5 * ((L * a) ** -2 + (L * b) ** -2)
    return dict(M12=M12, M12a=M12 * a, M12b=M12 * b, Ls=Ls, Lsa=Ls * a, Lsb=Ls * b, Ls0a=Ls0 * a, Ls0b=Ls0 * b,
                U_Ls=U(Ls), U_Ls0=U(Ls0), U_M12=U(M12))


@guarded('T2 UV control at the flux-corrected radii')
def test_T2():
    rows = {}
    for lab in RAD:
        c = control(RAD[lab]['a'], RAD[lab]['b'])
        rows[lab] = c
        say('    %-30s M12 %.3e GeV: M12 a %.3f, M12 b %.3f; Lambda_s a %.2f b %.2f; Lambda_s0 a %.2f b %.2f; '
            'U(Ls) %.1f %%, U(Ls0) %.1f %%, U(M12) %.0f %%' % (lab, c['M12'], c['M12a'], c['M12b'], c['Lsa'], c['Lsb'],
                                                             c['Ls0a'], c['Ls0b'], 100 * c['U_Ls'], 100 * c['U_Ls0'],
                                                             100 * c['U_M12']))
    cen = rows[RUNS[0][0]]
    sub = cen['M12a'] < 1 or cen['M12b'] < 1
    REC['labels']['CONTROL'] = 'SUB-PLANCKIAN' if sub else 'CONTROLLED'
    REC['tests']['T2'] = rows
    return True


# ================================================================================================================
# 6. T3 one-loop thresholds (recorded estimate)
# ================================================================================================================
COMPONENT_NAMES = ['G2', 'VA5', 'VA3', 'VB', 'G0', 'F4s0', 'F4s1', 'F2s0', 'F2s1', 'C3s0', 'C3s1']
RHO_GRID = [round(1.00 + 0.05 * i, 4) for i in range(13)]          # 1.00 .. 1.60
ZT = {}


def model_parts(comps, g, fields):
    names = ['G2', 'VA5', 'VA3', 'VB', 'G0', 'F4s0', 'F4s1', 'F2s0', 'F2s1']
    if fields == 'core+C3':
        names += ['C3s0', 'C3s1']
    return [(beta_spin(comps[nm]['spin'], g), nm) for nm in names]


def zeta_model(parts, gauge, rho, interp):
    z0 = zp = 0.0
    for coef, nm in parts:
        a0, ap = interp[(nm, gauge)](rho)
        z0 += coef * a0; zp += coef * ap
    return z0, zp


@guarded('T3 one-loop Kaluza-Klein thresholds (recorded estimate)')
def test_T3():
    import mp_common as M
    E = M.E
    comps = build_components()
    t_start = time.time()
    asserts = []
    for rho in RHO_GRID:
        SUMCACHE.clear()
        for nm in COMPONENT_NAMES:
            for gauge in ('SU4', 'SU2L'):
                ht = HeatTrace([(1.0, comps[nm])], gauge, rho)
                z0, zp = zeta_data(ht)
                ZT[(nm, gauge, rho)] = (float(z0), float(zp))
                if rho in (RHO_GRID[0], RHO_GRID[-1]):
                    asserts.append((nm, gauge, rho, ht.min_mass2(), float(abs(ht.K(64)))))
        say('    rho %.2f done (%.0f s)' % (rho, time.time() - t_start))
    amin = min(x[3] for x in asserts); kmax = max(x[4] for x in asserts)
    say('    assertions: smallest weighted m^2 a^2 (l <= 5, rho = 1.00/1.60) = %.4f; max |K(64)| = %.1e' % (amin, kmax))
    tcdev = 0.0
    for rho in (1.30, RHO_GRID[-1]):
        SUMCACHE.clear()
        for nm in COMPONENT_NAMES:
            for gauge in ('SU4', 'SU2L'):
                ht = HeatTrace([(1.0, comps[nm])], gauge, rho)
                _, zpb = zeta_data(ht, tc=TC_CHECK)
                zpa = ZT[(nm, gauge, rho)][1]
                tcdev = max(tcdev, abs(float(zpb) - zpa) / max(1.0, abs(zpa)))
    say('    t_c check (0.01 vs 0.02) at rho = 1.30 and 1.60: max deviation of zeta\'(0) %.1e' % tcdev)
    from scipy.interpolate import CubicSpline
    interp = {}
    for nm in COMPONENT_NAMES:
        for gauge in ('SU4', 'SU2L'):
            xs = np.array(RHO_GRID)
            s0 = CubicSpline(xs, [ZT[(nm, gauge, r)][0] for r in RHO_GRID])
            sp = CubicSpline(xs, [ZT[(nm, gauge, r)][1] for r in RHO_GRID])
            interp[(nm, gauge)] = (lambda s0, sp: (lambda r: (float(s0(r)), float(sp(r)))))(s0, sp)
    icheck = 0.0
    SUMCACHE.clear()
    for nm in ('G2', 'VA5', 'G0', 'F4s1'):
        for gauge in ('SU4', 'SU2L'):
            ht = HeatTrace([(1.0, comps[nm])], gauge, 1.325)
            z0, zp = zeta_data(ht)
            a0, ap = interp[(nm, gauge)](1.325)
            icheck = max(icheck, abs(float(zp) - ap) / max(1.0, abs(float(zp))), abs(float(z0) - a0) / max(1.0, abs(float(z0))))
    say('    interpolation check at rho = 1.325: max deviation %.1e' % icheck)
    say('    component zeta data at rho = 1.30 (unit beta), (zeta(0), zeta\'(0)):')
    for nm in COMPONENT_NAMES:
        say('      %-5s SU4 (%11.5g, %11.5g)   SU2L (%11.5g, %11.5g)' % (nm, *ZT[(nm, 'SU4', 1.3)], *ZT[(nm, 'SU2L', 1.3)]))
    blight = {'LRT': E.ps_gauge_coeffs(E.FERMIONS_PS, M.CONTENTS['LRT'])[0],
              'composite': E.ps_gauge_coeffs(E.FERMIONS_PS, M.CONTENTS['composite'])[0]}
    say('    b_light (SU4, SU2L, SU2R): LRT %s, composite %s' % (np.round(blight['LRT'], 5), np.round(blight['composite'], 5)))
    results = []
    for lab, content, n, kw in RUNS:
        tr, Etr, pt = TRAJ[lab]
        bl = blight[content]
        for g in (1, 2):
            for fields in ('core', 'core+C3'):
                parts = model_parts(comps, g, fields)
                for scheme in ('1/a', 'Lambda_s'):
                    a, b = RAD[lab]['a'], RAD[lab]['b']
                    conv = False; err = None; z4 = zL = None
                    for it in range(400):
                        g4, gL = gcoup(tr, Etr, 1.0 / a)
                        rho = a / b
                        if not (RHO_GRID[0] <= rho <= RHO_GRID[-1]):
                            err = 'rho %.4f outside the grid' % rho
                            break
                        z4 = zeta_model(parts, 'SU4', rho, interp)
                        zL = zeta_model(parts, 'SU2L', rho, interp)
                        c = control(a, b, 429.0 if fields == 'core+C3' else 309.0)
                        La = 1.0 if scheme == '1/a' else c['Lsa']
                        K4 = 1 / g4 ** 2 - ((bl[0] + z4[0]) * math.log(La) + 0.5 * z4[1]) / (8 * math.pi ** 2)
                        KL = 1 / gL ** 2 - ((bl[1] + zL[0]) * math.log(La) + 0.5 * zL[1]) / (8 * math.pi ** 2)
                        if K4 <= 0 or KL <= 0:
                            err = 'K <= 0 (K4 %.3g, KL %.3g)' % (K4, KL)
                            break
                        an = math.sqrt(6 * K4) / MPLR; bn = math.sqrt(4 * KL) / MPLR
                        if abs(an / a - 1) < 1e-12 and abs(bn / b - 1) < 1e-12:
                            a, b, conv = an, bn, True
                            break
                        a = 0.5 * a + 0.5 * an; b = 0.5 * b + 0.5 * bn
                    tree = RAD[lab]['a'] / RAD[lab]['b']
                    results.append(dict(traj=lab, g=g, fields=fields, scheme=scheme, converged=conv, error=err, a=a, b=b,
                                        ratio=a / b, dlnR=math.log((a / b) / tree), z4=z4, zL=zL))
    say('    one-loop ratio a/b (self-consistent), central model g = 1 core first:')
    for r in results:
        say('      %-30s g=%d %-8s %-9s %s' % (r['traj'], r['g'], r['fields'], r['scheme'],
                                            ('ratio %.5f (d ln R %+.4f; zeta4 (%.3f, %.3f), zetaL (%.3f, %.3f))'
                                             % (r['ratio'], r['dlnR'], *r['z4'], *r['zL'])) if r['converged']
                                            else 'NOT CONVERGED: %s' % r['error']))
    # power-law diagnostic at Lambda_s (central trajectory, tree radii, central model)
    lab0 = RUNS[0][0]
    a, b = RAD[lab0]['a'], RAD[lab0]['b']
    rho0 = a / b
    c = control(a, b)
    SUMCACHE.clear()
    P = {}
    for gauge in ('SU4', 'SU2L'):
        ht = HeatTrace([(beta_spin(comps[nm]['spin'], 1), comps[nm]) for nm in
                        ('G2', 'VA5', 'VA3', 'VB', 'G0', 'F4s0', 'F4s1', 'F2s0', 'F2s1')], gauge, rho0)
        P[gauge] = float(power_part(ht, c['Lsa']))
    K4t, KLt = (MPLR * a) ** 2 / 6, (MPLR * b) ** 2 / 4
    nonuni = (P['SU4'] - (K4t / KLt) * P['SU2L']) / K4t
    say('    power-law diagnostic at Lambda_s a = %.2f: P_4 = %.4g, P_L = %.4g (in 1/g^2); non-universal part / K4 = %.3g'
        % (c['Lsa'], P['SU4'], P['SU2L'], nonuni))
    REC['tests']['T3'] = dict(zeta_grid={'%s|%s|%.2f' % k: v for k, v in ZT.items()}, tc_check=tcdev,
                              interp_check=icheck, assert_min_m2=amin, assert_K64=kmax,
                              blight={k: list(v) for k, v in blight.items()}, variants=results,
                              power=dict(P=P, nonuniversal=nonuni, Lsa=c['Lsa']))
    return tcdev < 1e-8 and icheck < 1e-4 and amin > 0 and kmax < 1e-20


@guarded('T4 the label')
def test_T4():
    ctl = REC['labels'].get('CONTROL')
    t3 = REC['tests'].get('T3', {})
    rows = [r for r in t3.get('variants', []) if r['converged'] and r['g'] == 1 and r['fields'] == 'core']
    cen = REC['tests']['T2'][RUNS[0][0]]
    U = cen['U_Ls']
    t1 = REC['tests']['T1']['ratios']
    margins = [t1[l]['new_ratio'] / SQ53 - 1 for l in t1]
    maxd = max(abs(r['dlnR']) for r in rows) if rows else float('inf')
    nonuni = abs(t3.get('power', {}).get('nonuniversal', float('inf')))
    say('    CONTROL %s; central one-loop max |d ln R| = %.4f; U(Lambda_s) = %.4f; non-universal power part %.3g; '
        'smallest margin %.4f' % (ctl, maxd, U, nonuni, min(margins)))
    if ctl == 'SUB-PLANCKIAN' or maxd > U or nonuni > min(margins):
        dt = 'OUTSIDE CONTROL'
    else:
        ratios = [r['ratio'] for r in rows] + [t1[l]['new_ratio'] for l in t1]
        Rm, Rp = min(ratios), max(ratios)
        if Rp * (1 + U) < SQ53 * (1 - U):
            dt = 'PASS'
        elif Rm * (1 - U) > SQ53 * (1 + U):
            dt = 'FAIL'
        else:
            dt = 'UNDECIDABLE'
    say('    -> DT %s' % dt)
    REC['labels']['DT'] = dt
    REC['tests']['T4'] = dict(U=U, max_dlnR=maxd, nonuniversal=nonuni, margins=margins)
    return True


if __name__ == '__main__':
    startup()
    for part in (test_K0, test_T1, test_T2, test_T3, test_T4):
        part()
    say('\n' + '=' * 100 + '\nVERDICT\n' + '=' * 100)
    for k, v in REC['status'].items():
        say('  %-100s %s' % (k, v))
    for k, v in REC['labels'].items():
        say('  label %-16s %s' % (k, v))
    REC['seconds'] = round(time.time() - T0, 1)
    (RESULTS / 'kkt_run.json').write_text(json.dumps(REC, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist')
                                                     else (float(o) if isinstance(o, (np.floating, mp.mpf)) else str(o))),
                                          encoding='utf-8')
    say('record written: kkt_run.json; %.0f s' % (time.time() - T0))
