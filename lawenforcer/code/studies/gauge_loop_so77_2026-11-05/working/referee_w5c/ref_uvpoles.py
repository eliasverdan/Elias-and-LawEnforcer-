"""Referee W5C, item 1: independent one-loop UV poles of the U(1) background two-point function from one complex
massive spin-1 field of unit charge and gyromagnetic ratio g_m, by a method different from w5/w5c_vacpol.py.

Own engine (no W5C code used):
- Feynman rules are not written by hand. Each Lagrangian is evaluated on plane waves (fluctuation in: u e^{-iqx},
  fluctuation out: w e^{+iq'x}, background A = a e^{-ipx} + b e^{-ip'x}); derivatives act on each plane-wave term by its
  own momentum; the bilinear coefficient of w_i u_j at background order (n_a, n_b) gives O_0, O_1^a, O_1^b, O_2^{ab}.
- Gamma = i Tr log O (complex bosons; Grassmann complex ghosts -i Tr log each). The a-b part is
  i tr[G O_2] - i tr[G(q) O_1^b(q <- q+p) G(q+p) O_1^a(q+p <- q)], G = O_0^{-1}.
- UV poles: Taylor expansion in p (all lines massive, so analytic at p = 0) to O(p^8); symmetric integration with the
  d = 4 rule; tadpole poles Int (k^2)^a/(k^2-M^2)^b from Int 1/(k^2-M^2) -> M^2, Int 1/(k^2-M^2)^2 -> 1 (units of
  i/(16 pi^2 eps)). At one loop every pole is simple, so 4-dimensional numerator algebra changes only finite parts:
  the pole coefficients are exact. (W5C instead reduces to A0, B0 exactly in d with abstract-index code.)
- p^mu = (0,0,0,P) (spacelike, p^2 = -P^2). Projections: Pi^{11} = P^2 Pi_T, Pi^{00} = -P^2 Pi_T (covariance check),
  Pi^{33} = P^2 Pi_L (transversality check).
- Normalisation: complex scalar of unit charge = -1/6 per unit real Dynkin index (W1 convention), computed by the same
  engine. Pole of Pi_T = A_s e^2 [c + c6 x + c8 x^2] * (-6) ... reported as c, c6, c8 per unit T_real, x = p^2/M^2,
  in the same convention as W5C's output (c6 multiplies x = pp/M^2 with pp the Minkowski p^2).

Models (D = d + i e A, mostly minus, e = M = 1):
  SCALAR : |D phi|^2 - M^2 |phi|^2.
  UNITARY: L_P[W] = -(1/2)|D_m W_n - D_n W_m|^2 + M^2 |W|^2 + i e (g_m - 1) F^{mn} W^dag_m W_n   (W only).
           (g_m = 2 is the SU(2) Yang-Mills magnetic term, see ref_ymsign.py; = W5C's kappa = 1 - g_m.)
  STUECK : L_P[W = V - D phi/M] - |D.V + M phi|^2 + two complex ghosts with -(D^2 + M^2)  (Feynman-'t Hooft gauge of
           the Stueckelberg symmetry V -> V + D lam, phi -> phi + M lam; includes all F-dependent phi and V-phi terms).
  NH     : -|D_m V_n|^2 + M^2|V|^2 + i e g_m F^{mn} V^dag_m V_n + minimal phi + ghosts (the Nielsen-Hughes model: STUECK with
           its F-dependent phi and V-phi couplings dropped; at g_m = 2 it is the SM background-field Feynman gauge)."""
import sys, json, time, math, pathlib
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
T0 = time.time()
def log(*a): print(f'[{time.time() - T0:6.1f} s]', *a, flush=True)

I = sp.I
ETA = [1, -1, -1, -1]
q = sp.symbols('q0:4'); qo = sp.symbols('o0:4'); P = sp.Symbol('P')
pL = [0, 0, 0, -P]          # lower components of p (p^3 = P)
ppL = [0, 0, 0, P]          # p' = -p
KMAX = 8                    # P order kept

# ---------------------------------------------------------------- plane-wave algebra
class PW:
    """sum over background orders (na, nb) of terms; kind in {'in','out','bg','L'}"""
    def __init__(self, kind, t): self.kind, self.t = kind, {k: v for k, v in t.items() if v != 0}
    def __add__(self, o):
        assert self.kind == o.kind, (self.kind, o.kind)
        t = dict(self.t)
        for k, v in o.t.items(): t[k] = t.get(k, 0) + v
        return PW(self.kind, t)
    def __sub__(self, o): return self + o.sc(-1)
    def sc(self, c): return PW(self.kind, {k: c * v for k, v in self.t.items()})
def mul(x, y):
    kinds = {x.kind, y.kind}
    if 'bg' in kinds and len(kinds) == 2: kind = (kinds - {'bg'}).pop()
    elif kinds == {'bg'}: kind = 'bg'
    elif kinds == {'in', 'out'}: kind = 'L'
    else: raise ValueError(kinds)
    t = {}
    for (a1, b1), v1 in x.t.items():
        for (a2, b2), v2 in y.t.items():
            k = (a1 + a2, b1 + b2)
            if k[0] > 1 or k[1] > 1: continue
            t[k] = t.get(k, 0) + v1 * v2
    return PW(kind, t)
def deriv(x, m):
    """d_m (lower index) of a single-kind expression: each term is one plane wave with momentum fixed by its key"""
    t = {}
    for (na, nb), v in x.t.items():
        if x.kind == 'in':  K, f = q[m] + na * pL[m] + nb * ppL[m], -I
        elif x.kind == 'out': K, f = qo[m] - na * pL[m] - nb * ppL[m], I
        elif x.kind == 'bg': K, f = na * pL[m] + nb * ppL[m], -I
        else: raise ValueError(x.kind)
        t[(na, nb)] = f * K * v
    return PW(x.kind, t)
def zero(kind): return PW(kind, {})
def ssum(lst):
    out = lst[0]
    for z in lst[1:]: out = out + z
    return out

def build(model, gm, a, b):
    """returns dict key -> O matrix (sympy) with rows = out components, cols = in components (qo still symbolic)"""
    e = sp.Integer(1); M = sp.Integer(1)
    A = [PW('bg', {(1, 0): a[m], (0, 1): b[m]}) for m in range(4)]
    def Din(X, m): return deriv(X, m) + mul(A[m], X).sc(I * e)
    def Dout(X, m): return deriv(X, m) + mul(A[m], X).sc(-I * e)
    F = [[deriv(A[n], m) - deriv(A[m], n) for n in range(4)] for m in range(4)]       # F_{mn}, lower
    nv = 4 if model in ('UNITARY',) else (5 if model in ('STUECK', 'NH') else 1)
    u = sp.symbols(f'u0:{nv}'); w = sp.symbols(f'w0:{nv}')
    if model == 'SCALAR':
        ph, phd = PW('in', {(0, 0): u[0]}), PW('out', {(0, 0): w[0]})
        L = ssum([mul(Dout(phd, m), Din(ph, m)).sc(ETA[m]) for m in range(4)]) - mul(phd, ph).sc(M**2)
    else:
        V = [PW('in', {(0, 0): u[m]}) for m in range(4)]; Vd = [PW('out', {(0, 0): w[m]}) for m in range(4)]
        if model in ('STUECK', 'NH'):
            ph, phd = PW('in', {(0, 0): u[4]}), PW('out', {(0, 0): w[4]})
        if model == 'NH':
            L = ssum([mul(Dout(Vd[n], m), Din(V[n], m)).sc(-ETA[m] * ETA[n]) for m in range(4) for n in range(4)])
            L = L + ssum([mul(Vd[m], V[m]).sc(M**2 * ETA[m]) for m in range(4)])
            L = L + ssum([mul(F[m][n], mul(Vd[m], V[n])).sc(I * e * gm * ETA[m] * ETA[n]) for m in range(4) for n in range(4)])
            L = L + ssum([mul(Dout(phd, m), Din(ph, m)).sc(ETA[m]) for m in range(4)]) - mul(phd, ph).sc(M**2)
        else:
            if model == 'STUECK':
                W = [V[m] - Din(ph, m).sc(1 / M) for m in range(4)]
                Wd = [Vd[m] - Dout(phd, m).sc(1 / M) for m in range(4)]
            else:
                W, Wd = V, Vd
            Wmn = [[Din(W[n], m) - Din(W[m], n) for n in range(4)] for m in range(4)]
            Wdmn = [[Dout(Wd[n], m) - Dout(Wd[m], n) for n in range(4)] for m in range(4)]
            L = ssum([mul(Wdmn[m][n], Wmn[m][n]).sc(-sp.Rational(1, 2) * ETA[m] * ETA[n]) for m in range(4) for n in range(4)])
            L = L + ssum([mul(Wd[m], W[m]).sc(M**2 * ETA[m]) for m in range(4)])
            L = L + ssum([mul(F[m][n], mul(Wd[m], W[n])).sc(I * e * (gm - 1) * ETA[m] * ETA[n]) for m in range(4) for n in range(4)])
            if model == 'STUECK':
                G = ssum([Din(V[m], m).sc(ETA[m]) for m in range(4)]) + ph.sc(M)
                Gd = ssum([Dout(Vd[m], m).sc(ETA[m]) for m in range(4)]) + phd.sc(M)
                L = L - mul(Gd, G)
    assert L.kind == 'L'
    Os = {}
    for key, val in L.t.items():
        val = sp.expand(val)
        Os[key] = sp.Matrix(nv, nv, lambda i, j: sp.diff(val, w[i], u[j]))
    return Os

def qsub(expr, shift):
    return expr.subs({qo[m]: q[m] + shift[m] for m in range(4)}, simultaneous=True)

# ---------------------------------------------------------------- ring arithmetic with P truncation
R, r_q0, r_q1, r_q2, r_q3, r_P, r_X = ring('q0,q1,q2,q3,P,X', QQ_I)
RQ = [r_q0, r_q1, r_q2, r_q3]
def trunc(f):
    return R({mon: c for mon, c in f.items() if mon[4] <= KMAX})
def to_ring(expr):
    expr = sp.expand(expr)
    if expr == 0: return R.zero
    return R.from_expr(expr)
def rmat(Ms):
    return [[to_ring(Ms[i, j]) for j in range(Ms.shape[1])] for i in range(Ms.shape[0])]
def matmul(A, B):
    n, m, k = len(A), len(B), len(B[0])
    return [[trunc(sum((A[i][l] * B[l][j] for l in range(m)), R.zero)) for j in range(k)] for i in range(n)]
def scal(A, s): return [[trunc(x * s) for x in row] for row in A]
def tr(A): return sum((A[i][i] for i in range(len(A))), R.zero)

def dfact(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def pole(f):
    """pole coefficients (units i/(16 pi^2 eps), M = 1) per power of P of Int f d^dq, f in R"""
    out = {}
    for (n0, n1, n2, n3, k, m), c in f.items():
        if n0 % 2 or n1 % 2 or n2 % 2 or n3 % 2: continue
        n = (n0 + n1 + n2 + n3) // 2
        fac = sp.Integer(1)
        for j in range(n): fac /= (4 + 2 * j)
        for ni, et in zip((n0, n1, n2, n3), ETA):
            fac *= dfact(ni - 1) * et**(ni // 2)
        # (q^2)^n X^m = sum_j C(n,j) X^{m-j} (M = 1, q^2 = 1/X + 1)
        tot = 0
        for j in range(n + 1):
            r = m - j
            if r in (1, 2): tot += math.comb(n, j)
        if tot == 0: continue
        cc = QQ_I.to_sympy(c) * fac * tot
        out[k] = out.get(k, 0) + cc
    return {k: sp.nsimplify(sp.expand(v)) for k, v in out.items() if sp.expand(v) != 0}

def two_point(model, gm, a, b):
    Os = build(model, gm, a, b)
    zero_shift = [0, 0, 0, 0]
    O0 = Os[(0, 0)].applyfunc(lambda z: qsub(z, zero_shift))
    q2 = sum(ETA[m] * q[m]**2 for m in range(4)); D0 = q2 - 1
    G = sp.simplify(O0.inv())
    N = (G * D0).applyfunc(sp.cancel)
    assert all(sp.denom(sp.together(z)) .free_symbols == set() for z in N), 'propagator numerator not polynomial'
    # G(q) = N(q) X ; G(q+p) = N(q+p) Y,  Y = sum_n (-(2 q.p + p^2))^n X^{n+1}, q.p = q3 P, p^2 = -P^2
    Nq = rmat(N)
    # shift q -> q + p with p^mu = (0,0,0,P): lower components q_3 -> q_3 - P
    Nqp = rmat(N.applyfunc(lambda z: z.subs({q[m]: q[m] + pL[m] for m in range(4)}, simultaneous=True)))
    # (q+p)^2 - M^2 = D0 + 2 q.p + p^2, q.p = eta^{33} q_3 p_3 = q_3 P, p^2 = -P^2
    dD = 2 * r_q3 * r_P - r_P**2
    Y = R.zero; term = r_X
    for n in range(KMAX + 1):
        Y = trunc(Y + term); term = trunc(term * (-dD) * r_X)
    Gq = scal(Nq, r_X); Gqp = scal(Nqp, Y)
    out = {}
    # seagull-type: i tr[G O2], O2 at q' = q + p + p' = q
    O2 = Os.get((1, 1), sp.zeros(*O0.shape)).applyfunc(lambda z: qsub(z, zero_shift))
    T1 = tr(matmul(Gq, rmat(O2)))
    # bubble: O1a(q+p <- q): q' = q + p ; O1b(q <- q+p): built with q' = q_in + p', then q_in -> q + p
    O1a = Os.get((1, 0), sp.zeros(*O0.shape)).applyfunc(lambda z: qsub(z, pL))
    O1b = Os.get((0, 1), sp.zeros(*O0.shape)).applyfunc(lambda z: qsub(z, ppL))
    O1b = O1b.applyfunc(lambda z: z.subs({q[m]: q[m] + pL[m] for m in range(4)}, simultaneous=True))
    T2 = tr(matmul(matmul(matmul(Gq, rmat(O1b)), Gqp), rmat(O1a)))
    pT1, pT2 = pole(T1), pole(T2)
    keys = set(pT1) | set(pT2)
    res = {k: sp.expand(pT1.get(k, 0) - pT2.get(k, 0)) for k in keys}     # Gamma_ab pole / (i * i/16pi^2 eps)
    return {k: v for k, v in res.items() if v != 0}

E = {'0': [1, 0, 0, 0], '1': [0, 1, 0, 0], '3': [0, 0, 0, 1]}
def projections(model, gm):
    res = {}
    for nm in ('1', '0', '3'):
        r = two_point(model, gm, E[nm], E[nm])
        if model in ('STUECK', 'NH'):                     # two complex ghosts of mass M: -2 x scalar
            s = two_point('SCALAR', 0, E[nm], E[nm])
            r = {k: sp.expand(r.get(k, 0) - 2 * s.get(k, 0)) for k in set(r) | set(s)}
            r = {k: v for k, v in r.items() if v != 0}
        res[nm] = r
    return res

OUT = {}
log('scalar (normalisation)')
sc = projections('SCALAR', 0)
log('  Pi^11:', sc['1'], ' Pi^00:', sc['0'], ' Pi^33:', sc['3'])
assert set(sc['1']) == {2} and sc['3'] == {} and sp.simplify(sc['0'][2] + sc['1'][2]) == 0
AS = sc['1'][2]                  # P^2 coefficient of Pi^11 for the scalar  (-> -1/6 per unit T_real)
OUT['scalar'] = {k: str(v) for k, v in sc['1'].items()}

def coeffs(res11):
    """Pi^11 = const * P^2 (c - c6 P^2 + c8 P^4 - c10 P^6 ...) in units where the scalar gives c = -1/6."""
    c = {}
    for k, v in res11.items():
        assert k % 2 == 0 and k >= 2, k
        n = (k - 2) // 2
        c[n] = sp.nsimplify(sp.Rational(-1, 6) * v / AS * (-1)**n)
    return c
gms = [sp.Integer(0), sp.Rational(1, 2), sp.Integer(1), sp.Integer(2), sp.Integer(3)]
g = sp.Symbol('g_m')
for model in ('NH', 'UNITARY', 'STUECK'):
    tab = {}
    for gv in gms:
        r = projections(model, gv)
        ok_T = (r['3'] == {})
        ok_cov = all(sp.simplify(r['0'].get(k, 0) + r['1'].get(k, 0)) == 0 for k in set(r['0']) | set(r['1']))
        cc = coeffs(r['1'])
        tab[gv] = cc
        log(f'{model:8s} g_m = {str(gv):4s}: transverse (Pi^33 = 0) {ok_T}; Pi^00 = -Pi^11 {ok_cov}; '
            f'c = {cc.get(0, 0)}, c6 = {cc.get(1, 0)}, c8 = {cc.get(2, 0)}, higher = {[cc[n] for n in sorted(cc) if n > 2]}')
        assert ok_T and ok_cov
    # polynomial fit in g_m (degree <= 2 through 3 points, checked on the other two)
    fits = {}
    for n in (0, 1, 2):
        pts = [(gv, tab[gv].get(n, 0)) for gv in gms]
        poly = sp.expand(sp.interpolate(pts[:3], g))
        chk = all(sp.simplify(poly.subs(g, gv) - val) == 0 for gv, val in pts[3:])
        fits[n] = (poly, chk)
    log(f'{model:8s} fit: c(g_m) = {fits[0][0]} [{fits[0][1]}]; c6(g_m) = {sp.factor(fits[1][0])} [{fits[1][1]}]; '
        f'c8(g_m) = {sp.factor(fits[2][0])} [{fits[2][1]}]')
    OUT[model] = dict(points={str(gv): {str(n): str(v) for n, v in tab[gv].items()} for gv in gms},
                      c=str(fits[0][0]), c6=str(fits[1][0]), c8=str(fits[2][0]),
                      fits_checked=[bool(fits[n][1]) for n in (0, 1, 2)])
# comparison with W5C (w5/w5c_vacpol_run2_output.txt, transcribed): c = -(6k-1)/2, c6 = (k^2+6k-2)/12, c8 = -k^2/24, k = 1 - g_m
k = 1 - g
w5c = dict(c=sp.expand(-(6 * k - 1) / 2), c6=sp.expand((k**2 + 6 * k - 2) / 12), c8=sp.expand(-k**2 / 24))
for model in ('UNITARY', 'STUECK'):
    d = {nm: sp.simplify(sp.sympify(OUT[model][nm]) - w5c[nm]) for nm in ('c', 'c6', 'c8')}
    log(f'{model:8s} minus W5C (k = 1 - g_m): {d}')
    OUT[model]['minus_W5C'] = {nm: str(v) for nm, v in d.items()}
nh = sp.sympify(OUT['NH']['c']); st = sp.sympify(OUT['STUECK']['c'])
log(f'NH model c(g_m) = {nh} (Nielsen-Hughes g_m^2 - 1/2: {sp.simplify(nh - (g**2 - sp.Rational(1, 2))) == 0}); '
    f'STUECK - NH = {sp.factor(st - nh)}')
log(f'class N (g_m = 0): c = {st.subs(g, 0)}  -> Delta b = c (4, 6, 6) = {[st.subs(g, 0) * t for t in (4, 6, 6)]}; '
    f'g_m = 1: {st.subs(g, 1)}; g_m = 2: {st.subs(g, 2)}')
json.dump(OUT, open(HERE / 'ref_uvpoles_output.json', 'w'), indent=1)
log('done')
