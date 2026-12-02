"""W5C O1/O2 (protocol working/W5C_PROTOCOL.txt, frozen 7378c04c...7d22): one-loop background-field vacuum
polarisation of a U(1) Cartan field from (a) a complex scalar (normalisation control) and (b) a complex Proca field of
unit charge with magnetic parameter kappa, in unitary gauge, exact in d = 4 - 2 eps before the expansion.

Lagrangian (mostly minus, D = d + i e A):
  L = -(1/2)|D_mu W_nu - D_nu W_mu|^2 + M^2 |W|^2 - i e kappa F^{mu nu} W_mu^dag W_nu,
  O = Q + A.V + (1/2) A A S,  Q^{ab}(k) = -(k^2 - M^2) g^{ab} + k^a k^b,  D = Q^-1 = (-g + k k/M^2)/(k^2 - M^2),
  V^{rho a b}(q_out, q_in) = e[(q_in + q_out)^rho g^{ab} - q_out^b g^{rho a} - q_in^a g^{rho b} - kappa p^a g^{rho b}
                               + kappa p^b g^{rho a}],  p = q_out - q_in (a: outgoing W^dag index, b: incoming W index),
  S^{rho sigma a b} = -e^2 [2 g^{rho sigma} g^{ab} - g^{rho b} g^{sigma a} - g^{sigma b} g^{rho a}].
  Gamma = i Tr log O, so Pi^{rho sigma} = i Int[ S D - V^rho D V^sigma D ] (same formula for the scalar, with
  Q = k^2 - M^2, V = -e (q_in + q_out), S = 2 e^2 g).
Integrals: Int 1/(k^2-M^2) = (i/16pi^2) A0, Int 1/(D1 D2) = (i/16pi^2) B0, MS-bar, spacelike p."""
import sys, json, hashlib, pathlib, math
import sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'W5C_PROTOCOL.txt'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest() == \
    '7378c04c83371ec1c6696a8e340f6ce922a051c232016f93b99a725112c27d22', 'W5C protocol prefix changed'

d, M, e, kap, eps, L = sp.symbols('d M e kappa epsilon L')   # L = log(M^2/mu^2)
kk, kp, pp = sp.symbols('kk kp pp')
D1, D2 = sp.symbols('D1 D2')
DOT = {('k', 'k'): kk, ('k', 'p'): kp, ('p', 'k'): kp, ('p', 'p'): pp}

# ---------------------------------------------------------------- tiny tensor algebra (abstract indices)
def g(i, j): return [(sp.Integer(1), (('g', i, j),))]
def v(lin, i): return [(sp.sympify(c), (('v', n, i),)) for n, c in lin.items() if c != 0]
def mul(*E):
    out = [(sp.Integer(1), ())]
    for X in E:
        out = [(c1 * c2, f1 + f2) for c1, f1 in out for c2, f2 in X]
    return out
def add(*E): return [t for X in E for t in X]
def scale(E, c): return [(c * c0, f) for c0, f in E]
def lin_add(a, b, sb=1):
    out = dict(a)
    for n, c in b.items():
        out[n] = out.get(n, 0) + sb * c
    return out

def contract_term(coef, factors):
    f = list(factors)
    while True:
        done = True
        for idx, fac in enumerate(f):                        # g(i,i) -> d
            if fac[0] == 'g' and fac[1] == fac[2]:
                coef = coef * d; f.pop(idx); done = False; break
        if not done:
            continue
        pos = {}
        for idx, fac in enumerate(f):
            for ind in ((fac[1], fac[2]) if fac[0] == 'g' else (fac[2],)):
                pos.setdefault(ind, []).append(idx)
        hit = None
        for ind, lst in pos.items():
            if len(lst) == 2 and lst[0] != lst[1]:
                hit = (ind, lst); break
            if len(lst) > 2:
                raise ValueError(f'index {ind} appears {len(lst)} times')
        if hit is None:
            break
        ind, (a, b) = hit
        A, B = f[a], f[b]
        other = lambda F: F[2] if F[1] == ind else F[1]
        if A[0] == 'g' and B[0] == 'g':
            new = ('g', other(A), other(B))
        elif A[0] == 'g':
            new = ('v', B[1], other(A))
        elif B[0] == 'g':
            new = ('v', A[1], other(B))
        else:
            coef = coef * DOT[(A[1], B[1])]; new = None
        for idx in sorted((a, b), reverse=True):
            f.pop(idx)
        if new is not None:
            f.append(new)
    return coef, tuple(f)

def contract(E):
    tot = sp.Integer(0)
    for c, f in E:
        c2, f2 = contract_term(c, f)
        if f2:
            raise ValueError(f'free indices left: {f2}')
        tot += c2
    return sp.expand(tot)

# ---------------------------------------------------------------- Feynman rules
K = {'k': 1}; P = {'p': 1}; KP = {'k': 1, 'p': 1}
def V_proca(r, a, b, qout, qin):
    pv = lin_add(qout, qin, -1)
    return scale(add(mul(v(lin_add(qin, qout), r), g(a, b)),
                     scale(mul(v(qout, b), g(r, a)), -1),
                     scale(mul(v(qin, a), g(r, b)), -1),
                     scale(mul(v(pv, a), g(r, b)), -kap),
                     scale(mul(v(pv, b), g(r, a)), kap)), e)
def S_proca(r, s, a, b):
    return scale(add(scale(mul(g(r, s), g(a, b)), 2), scale(mul(g(r, b), g(s, a)), -1),
                     scale(mul(g(s, b), g(r, a)), -1)), -e**2)
def N_proca(a, b, q):     # numerator of D = (-g + q q/M^2)/(q^2 - M^2)
    return add(scale(g(a, b), -1), scale(mul(v(q, a), v(q, b)), 1 / M**2))

def projections(kind):
    """returns (trace, pp-projection) integrands: dict {'bubble': expr over D1 D2, 'seagull': expr over D1}"""
    out = {}
    for name, proj in (('trace', lambda r, s: g(r, s)), ('pp', lambda r, s: mul(v(P, r), v(P, s)))):
        if kind == 'scalar':
            bub = mul(scale(v(lin_add(K, KP), 'r'), -e), scale(v(lin_add(KP, K), 's'), -e), proj('r', 's'))
            sea = mul(scale(g('r', 's'), 2 * e**2), proj('r', 's'))
        else:
            bub = mul(V_proca('r', 'al', 'be', KP, K), N_proca('be', 'ga', K), V_proca('s', 'ga', 'de', K, KP),
                      N_proca('de', 'al', KP), proj('r', 's'))
            sea = mul(S_proca('r', 's', 'al', 'be'), N_proca('be', 'al', K), proj('r', 's'))
        out[name] = {'bubble': contract(bub), 'seagull': contract(sea)}
    return out

# ---------------------------------------------------------------- reduction to A0, B0
def dfact2(n):  # (n)!! for odd n >= -1
    r = 1
    while n > 1:
        r *= n; n -= 2
    return r
def symint(r):   # Int kp^r f(kk) = pp^(r/2) (r-1)!!/(d(d+2)...(d+r-2)) Int kk^(r/2) f(kk), r even
    den = sp.Integer(1)
    for j in range(r // 2):
        den *= (d + 2 * j)
    return pp**(r // 2) * dfact2(r - 1) / den
def tadpole_poly(expr_in_kp):
    """Int expr(kp, D)/D with D = k^2 - M^2: keep D^0 terms, symmetric-integrate kp^r, kk^n -> M^2n. Returns coeff of
    Int 1/D."""
    ex = sp.expand(expr_in_kp)
    tot = sp.Integer(0)
    poly = sp.Poly(ex, kp, D1)
    for (rk, rd), c in poly.terms():
        if rd > 0:
            continue
        if rk % 2:
            continue
        tot += c * symint(rk) * M**rk
    return sp.expand(tot)
def reduce_bubble(num):
    """Int num(kk,kp,pp)/(D1 D2) -> cA * Int 1/D + cB * Int 1/(D1 D2)"""
    ex = sp.expand(num.subs({kk: D1 + M**2}).subs({kp: (D2 - D1 - pp) / 2}))
    poly = sp.Poly(ex, D1, D2)
    cA = sp.Integer(0); cB = sp.Integer(0)
    for (i, j), c in poly.terms():
        if i >= 1 and j >= 1:
            continue
        if i == 0 and j == 0:
            cB += c
        elif j == 0:            # D1^(i-1)/D2 -> shift: Int (D - 2 kp + pp)^(i-1)/D
            cA += c * tadpole_poly((D1 - 2 * kp + pp)**(i - 1))
        else:                   # D2^(j-1)/D1 = Int (D + 2 kp + pp)^(j-1)/D
            cA += c * tadpole_poly((D1 + 2 * kp + pp)**(j - 1))
    return sp.expand(cA), sp.expand(cB)
def reduce_seagull(num):
    ex = sp.expand(num.subs({kk: D1 + M**2}))
    poly = sp.Poly(ex, D1, kp)
    tot = sp.Integer(0)
    for (i, r), c in poly.terms():
        if i >= 1:                      # D1^(i-1): polynomial
            continue
        if r % 2:
            continue
        tot += c * symint(r) * M**r
    return sp.expand(tot)

def vacpol(kind):
    pr = projections(kind)
    res = {}
    for name in ('trace', 'pp'):
        cA_b, cB_b = reduce_bubble(pr[name]['bubble'])
        cA_s = reduce_seagull(pr[name]['seagull'])
        # Pi = i * [seagull - bubble] integrals; Int = (i/16pi^2)(A0 or B0): overall -1/16pi^2 dropped (common)
        res[name] = (sp.simplify(cA_s - cA_b), sp.simplify(-cB_b))
    return res

def expand_eps(cA, cB):
    """cA * A0 + cB * B0 with A0 = M^2(1/eps + 1 - L), B0 = 1/eps + B0f; cA, cB rational in d -> (pole, finite)"""
    B0f = sp.Symbol('B0f')
    cA4 = sp.simplify(cA.subs(d, 4)); cB4 = sp.simplify(cB.subs(d, 4))
    dA = sp.simplify(sp.diff(cA, d).subs(d, 4)); dB = sp.simplify(sp.diff(cB, d).subs(d, 4))
    pole = sp.simplify(cA4 * M**2 + cB4)
    fin = sp.simplify(cA4 * M**2 * (1 - L) - 2 * dA * M**2 + cB4 * B0f - 2 * dB)
    return pole, fin

def transverse_parts(res):
    (aT, bT), (aP, bP) = res['trace'], res['pp']
    # Pi^{rs} = (pp g - p p) Pi_T + p p Pi_L: trace = (d-1) pp Pi_T + pp Pi_L, pp-proj = pp^2 Pi_L
    aL, bL = sp.simplify(aP / pp**2), sp.simplify(bP / pp**2)
    aTT = sp.simplify((aT - pp * aL) / ((d - 1) * pp)); bTT = sp.simplify((bT - pp * bL) / ((d - 1) * pp))
    return (aTT, bTT), (aL, bL)

out = {}
print('== scalar (control K1, K2)')
rs = vacpol('scalar')
(sTA, sTB), (sLA, sLB) = transverse_parts(rs)
print('  Pi_L coefficients (must vanish):', sp.simplify(sLA), sp.simplify(sLB))
spole, sfin = expand_eps(sTA, sTB)
print('  Pi_T pole:', sp.factor(spole), '; finite:', sp.simplify(sfin))
K1s = sp.simplify(sLA) == 0 and sp.simplify(sLB) == 0
As = sp.simplify(spole / e**2)
print('  A_s = pole/e^2 =', As)
out['scalar'] = dict(Pi_T_pole=str(spole), Pi_T_finite=str(sfin), transverse=bool(K1s))

print('== Proca, general kappa')
rp = vacpol('proca')
(pTA, pTB), (pLA, pLB) = transverse_parts(rp)
K1p = sp.simplify(pLA) == 0 and sp.simplify(pLB) == 0
print('  Pi_L coefficients (must vanish):', sp.simplify(pLA), ';', sp.simplify(pLB))
ppole, pfin = expand_eps(pTA, pTB)
ppole = sp.expand(sp.simplify(ppole))
print('  Pi_T pole:', sp.factor(ppole))
# pole as polynomial in pp/M^2
x = sp.Symbol('x')
polx = sp.expand(sp.simplify(ppole.subs(pp, x * M**2) / e**2))
coeffs = sp.Poly(polx, x).all_coeffs()[::-1]
print('  pole/e^2 as polynomial in x = pp/M^2: coefficients', [sp.factor(c) for c in coeffs])
cfun = [sp.factor(sp.Rational(-1, 6) * c / As) for c in coeffs]   # per unit T_real, W1 convention
print('  per unit T_real (W1 convention, scalar = -1/6): c(kappa) =', cfun[0], '; c6(kappa) =',
      cfun[1] if len(cfun) > 1 else 0, '; higher:', cfun[2:])
kroots = sp.solve(sp.Eq(cfun[1], 0), kap) if len(cfun) > 1 else []
print('  unitary-gauge dimension-6 pole vanishes at kappa =', kroots, '(neither is a theory of interest; D1(ii))')
out['proca'] = dict(Pi_T_pole=str(ppole), Pi_T_finite=str(pfin), transverse=bool(K1p),
                    c_kappa=str(cfun[0]), c6_kappa=str(cfun[1]) if len(cfun) > 1 else '0',
                    higher=[str(c) for c in cfun[2:]], dim6_zero_at=[str(r) for r in kroots])
# control K3 at the Yang-Mills point, fixed independently by w5c_ym_check.py (deviation D1): kappa_YM = -1
kYM = sp.Integer(-1)
c_YM = sp.simplify(cfun[0].subs(kap, kYM)); c_min = sp.simplify(cfun[0].subs(kap, 0))
c6_YM = sp.simplify(cfun[1].subs(kap, kYM)); c8_YM = sp.simplify(cfun[2].subs(kap, kYM)) if len(cfun) > 2 else 0
print(f'  K3: Yang-Mills point kappa_YM = {kYM}: c = {c_YM} (expected 7/2); minimal Proca kappa = 0: c = {c_min} '
      f'(Nielsen-Hughes 1/2); unitary-gauge artefacts at YM: c6 = {c6_YM}, c8 = {c8_YM}')
kN = -kYM
cN = sp.simplify(cfun[0].subs(kap, kN)); c6N = sp.simplify(cfun[1].subs(kap, kN)) if len(cfun) > 1 else 0
print(f'  class N (kappa = -kappa_YM = {kN}, gyromagnetic ratio 0): c = {cN} = {float(cN):.6f}; '
      f'unitary-gauge c6 = {c6N} = {float(c6N):.6f}')
gm = sp.Symbol('g_m')
print('  c as a function of the gyromagnetic ratio g_m = 1 - kappa:', sp.expand(cfun[0].subs(kap, 1 - gm)))
out['K'] = dict(K1=bool(K1s and K1p), K2_As=str(As), K3_kappa_YM=str(kYM), K3_c=str(c_YM), K3_c_minimal=str(c_min),
                K3_pass=bool(sp.simplify(c_YM - sp.Rational(7, 2)) == 0 and sp.simplify(c_min - sp.Rational(1, 2)) == 0),
                unitary_gauge_artefacts_at_YM=dict(c6=str(c6_YM), c8=str(c8_YM)))
out['classN'] = dict(kappa=str(kN), c=str(cN), c6_unitary_gauge=str(c6N), c_float=float(cN), c6_float=float(c6N),
                     c_of_gm=str(sp.expand(cfun[0].subs(kap, 1 - gm))))
# O2: constant-field (low-energy) coefficient: L-dependence of Pi_T at p -> 0, normalised like the pole.
# Small-p expansion of the finite part of B0(p^2; M, M): -L + sum_n (p^2/M^2)^n/n * (n!)^2/(2n+1)!
B0f_series = -L + sum((pp / M**2)**n / n * sp.factorial(n)**2 / sp.factorial(2 * n + 1) for n in range(1, 8))
p0 = sp.limit(sp.cancel(sp.expand(pfin.subs(sp.Symbol('B0f'), B0f_series) / e**2)), pp, 0)
s0 = sp.limit(sp.cancel(sp.expand(sfin.subs(sp.Symbol('B0f'), B0f_series) / e**2)), pp, 0)
cEH = sp.factor(sp.Rational(-1, 6) * sp.diff(p0, L) / sp.diff(s0, L))
print('  O2: low-energy (constant-field) coefficient per unit T_real: c_EH(kappa) =', cEH,
      '; at YM:', sp.simplify(cEH.subs(kap, kYM)), '; class N:', sp.simplify(cEH.subs(kap, kN)))
print('  Nielsen-Hughes count (g_m^2 - 1/2) with g_m = 1 - kappa:', sp.expand((1 - kap)**2 - sp.Rational(1, 2)),
      '; exact minus NH:', sp.factor(sp.expand(cfun[0] - ((1 - kap)**2 - sp.Rational(1, 2)))))
out['O2'] = dict(c_EH=str(cEH), c_EH_YM=str(sp.simplify(cEH.subs(kap, kYM))), c_EH_classN=str(sp.simplify(cEH.subs(kap, kN))))
json.dump(out, open(HERE / 'w5c_vacpol_output.json', 'w'), indent=1)
print('done')
