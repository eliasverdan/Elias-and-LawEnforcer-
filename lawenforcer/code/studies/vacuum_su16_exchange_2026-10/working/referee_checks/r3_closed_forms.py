"""Referee r3: closed forms (sympy) for the su(16) slice, the (alpha, beta) family, Q9's normalisation, the light-mass
refinement and the exchange classes used for claim (b). No numerics from the test; the plane coefficients of the
invariants used in section 4 are checked against the matrices in r7.
Usage: python r3_closed_forms.py > r3_closed_forms_run<k>_output.txt
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402  (numpy, scipy and sympy from scripts/_deps)
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
OUT = {}


def show(name, expr):
    print(f'{name}: {expr}', flush=True)


k, b = sp.symbols('kappa b', positive=True)
g2 = 1/(8*b)
# ---------------------------------------------------------------- 1. the su(16) slice
Q = (16 - 15*k)/(16*b)
ku = (4 - 3*k)/(8*b)
kd = k/(8*b)
d1 = g2/16*(4 - 2*k)
dU = g2/8
ratio = sp.simplify(ku**2/(16*Q*d1))
show('1. ratio k_u^2/(16 Q d)', sp.factor(ratio))
show('   ratio - 1', sp.factor(sp.simplify(ratio - 1)))
show('   d ratio/d kappa', sp.factor(sp.diff(ratio, k)))
deff = sp.simplify(d1 - ku**2/(16*Q))
show('   d_eff = d - k_u^2/(16Q)', sp.factor(deff))
show('   d_eff/d = 1 - ratio', sp.simplify(deff/d1 - (1 - ratio)))
show('   -d_eff/d (the rescue delta in units of d)', sp.factor(sp.simplify(-deff/d1)))
show('   k_d - k_u', sp.factor(kd - ku))
show('   phi_vev/(sqrt2 rho*) = sqrt(k_u/(8 d))', sp.factor(sp.sqrt(ku/(8*d1))))
show('   R(D5) = Q/4', sp.factor(Q/4))
S_, T_ = sp.symbols('S T', positive=True)
VH = ((1 - k)*S_ + k*T_**2/16)/b
show('   R(spread) (S = T^2/8, T = 1, |x|^4 = 4)', sp.factor(VH.subs({S_: sp.Rational(1, 8), T_: 1})/4))
show('   80-sphere bound b(1 - 15k/16)(4 g^2)^2 = R(D5)', sp.simplify(b*(1 - sp.Rational(15, 16)*k)*(4*g2)**2 - Q/4))
grid = [1.0, 1.01, 1.02, 1.03, 1.05, 1.06]
tab = []
for kv in grid:
    tab.append(dict(kappa=kv, ratio=float(ratio.subs(k, kv)), d_eff_over_d=float((deff/d1).subs(k, kv)),
                    delta_star=float((-deff).subs({k: kv, b: R.B})), delta_over_d=float((-deff/d1).subs(k, kv)),
                    ku_kd=float((kd/ku).subs(k, kv)), vev=float(sp.sqrt(ku/(8*d1)).subs(k, kv))))
for t_ in tab:
    print('   ' + ', '.join(f'{kk} {v:.6g}' for kk, v in t_.items()))
OUT['slice'] = tab

# ---------------------------------------------------------------- 2. the (alpha, beta) family
a, be = sp.symbols('alpha beta', real=True)
g4 = 1/(64*b**2)
Qf = (a + be)/b**2
kuf = (4*a + 16*be)/(8*b**2)
kdf = 16*be/(8*b**2)
d1f = g4*(2*a + 16*be)
dUf = g4*(a + 16*be)
rf = sp.simplify(kuf**2/(16*Qf*d1f))
show('2. family ratio', sp.factor(rf))
show('   family ratio - 1', sp.factor(sp.simplify(rf - 1)))
show('   check against (a + 4b)^2/((a + b)(2a + 16b))', sp.simplify(rf - (a + 4*be)**2/((a + be)*(2*a + 16*be))))
s = sp.symbols('s', positive=True)
show('   homogeneous of degree 0', sp.simplify(rf.subs({a: s*a, be: s*be}, simultaneous=True) - rf))
sl = {a: b*(1 - k), be: b*k/16}
show('   on the su(16) slice equals the slice ratio', sp.simplify(rf.subs(sl) - ratio))
show('   slice: beta/alpha = ', sp.simplify((be/a).subs(sl)))
show('   beta/alpha at kappa -> 1+ and 16/15', [sp.limit((be/a).subs(sl), k, 1, '+'),
                                               sp.simplify((be/a).subs(sl).subs(k, sp.Rational(16, 15)))])
# sign analysis on the cone alpha < 0 < alpha + beta: write alpha = -u, beta = u + v with u, v > 0
u, v = sp.symbols('u v', positive=True)
num = sp.expand(-a*(a + 10*be)).subs({a: -u, be: u + v})
den = sp.expand((a + be)*(2*a + 16*be)).subs({a: -u, be: u + v})
show('   on the cone: numerator -alpha(alpha + 10 beta)', sp.factor(sp.expand(num)))
show('   on the cone: denominator (alpha + beta)(2 alpha + 16 beta)', sp.factor(sp.expand(den)))
show('   ordering k_d - k_u', sp.factor(kdf - kuf))
show('   one doublet minus unitary', sp.factor(d1f - dUf))
show('   rank one (S coefficient) and bound on rank one', ['alpha < 0', 'alpha + beta > 0'])
# outside the cone: alpha > 0 (spread favoured): the lighter doublet is the down one; its tuned ratio with d_min
rd_out = sp.simplify(kdf**2/(16*Qf*dUf))
show('   alpha > 0: lighter doublet = down; its tuned ratio k_d^2/(16 Q d_unitary)', sp.factor(rd_out))

# ---------------------------------------------------------------- 3. Q9's normalisation and the record's numbers
c1, c2, n = sp.symbols('c1 c2 n', positive=True)
q9 = {a: -n*c1, be: n**2*c2}
show('3. Q9 -c1 Tr D^4 + c2 (Tr D^2)^2 with Tr D^4 = n Tr P^2, Tr D^2 = n Tr P: alpha, beta', [-n*c1, n**2*c2])
show('   rank-one boundedness alpha + beta > 0  <=>  c2 > c1/n', sp.simplify((a + be).subs(q9)))
show("   Q9's stated c2 > c1  <=>  beta > n|alpha|; on the slice with n = 2: kappa <",
     sp.solve(sp.Eq((be/(-a)).subs(sl), 2), k))
for nn, lab in ((1, 'P2 (16-dim trace)'), (2, 'P4 R1-5 (32-dim, D_E)')):
    sub = {a: -nn*1, be: nn**2*sp.Rational(3, 2)}
    print(f'   {lab}, c2/c1 = 3/2: k_u/k_d = {sp.nsimplify((kuf/kdf).subs(sub))}, '
          f'd_one/d_unitary = {sp.nsimplify((d1f/dUf).subs(sub))}', flush=True)
print('   record: P2 "up 5 < down 6", "5.5 < 5.75" (= 22/23); P4 R1-5 "up 22 vs down 24", "23.0 vs 23.5" (= 46/47)')

# ---------------------------------------------------------------- 4. light rather than massless (the valley)
eps, rho, P_ = sp.symbols('epsilon rho P', real=True)
Qs, kus, ds = sp.symbols('Q k d', positive=True)
Rv = rho**2 - kus*P_/(4*Qs)
mH2 = -2*Qs*rho**2
mu2 = -kus*rho**2 + eps
Vpl = mH2*Rv + mu2*P_/2 + Qs*Rv**2 + kus*Rv*P_/2 + ds*P_**2
show('4. valley (R minimised at fixed P) with m_phys^2 = eps at D5', sp.collect(sp.expand(Vpl), P_))
show('   doublet-only depth', sp.factor(-(mu2)**2/(16*ds)))
kv = 1.03
num4 = {Qs: float(Q.subs({k: kv, b: R.B})), kus: float(ku.subs({k: kv, b: R.B})),
        ds: float(d1.subs({k: kv, b: R.B})), rho: R.RHO}
deffv = num4[ds] - num4[kus]**2/(16*num4[Qs])
scale = num4[kus]*R.RHO**2
for fr in (1e-4, 1e-2):
    e_ = fr*scale
    Pb = e_/(4*abs(deffv))
    hb = e_**2/(16*abs(deffv))
    dD5 = num4[Qs]*R.RHO**4
    ddb = (num4[kus]*R.RHO**2 - e_)**2/(16*num4[ds])
    print(f'   kappa 1.03, eps = {fr:g} k_u rho*^2: barrier at phi^2 = {Pb:.3e} ({Pb/R.RHO**2:.2e} rho*^2), height '
          f'{hb:.3e} = {hb/dD5:.1e} |V(D5)|; doublet-only/D5 depth ratio {ddb/dD5:.6f} (massless: '
          f'{float(ratio.subs(k, kv)):.6f})', flush=True)
print('   eps < 0 (the SM-like sign at D5): dV/dP = eps/2 + 2 d_eff P < 0 for every P > 0 when d_eff < 0: no stationary '
      'point with a small doublet vev; the valley runs to R = 0')

# ---------------------------------------------------------------- 5. the exchange classes for claim (b)
# plane coefficients per invariant, units: R^2 in c_M^4 (S-type, T^2-type), RP in c_M^2 c_D^2 (up, down),
# P^2 in c_D^4 (one doublet, unitary). Derived by hand; verified against the matrices in r7.
INV = {'TrP2': (1, 0, 4, 0, 8, 4), '(TrP)^2': (0, 1, 16, 16, 64, 64), 'TrJ2': (1, 0, 2, 0, 4, 2),
       '(TrJ)^2': (0, 1, 8, 8, 16, 16), 'TrJL2': (0, 0, 0, 0, 4, 2), '(TrJL)^2': (0, 0, 0, 0, 16, 16),
       'TrG2': (1, 0, 0, 0, 0, 0), '(TrG)^2': (0, 1, 0, 0, 0, 0), 'TrO2': (0, 0, 2, 0, 0, 0)}
OUT['INV'] = INV


def plane(coef):
    """coef: invariant -> coefficient in units of b. Returns A_S, A_T, K_u, K_d, D_one, D_unitary."""
    tot = np.zeros(6)
    for nm, cc in coef.items():
        tot += cc*np.array(INV[nm], float)
    return tot


def ratio_of(coef):
    """(ratio_u, ratio_min, plane): ratio_u uses d along the up-type doublet (an up-only tuned mass, as in the
    full-density test); ratio_min uses the phi-sphere minimum (a common mass, as in this test's E5)."""
    AS, AT, Ku, Kd, D1, DU = plane(coef)
    Dm = min(D1, DU)
    return Ku*Ku/(4*(AS + AT)*D1), Ku*Ku/(4*(AS + AT)*Dm), dict(AS=AS, AT=AT, Ku=Ku, Kd=Kd, D1=D1, DU=DU)


# checks: spectral, su(16), su(8) on J (FD), su(8) on G (record's H-only)
for nm, coef, closed in (('spectral', {'TrP2': 1}, 0.5),
                         ('su(16), kappa 1.03', {'TrP2': 1 - 1.03, '(TrP)^2': 1.03/16},
                          float(ratio.subs(k, 1.03))),
                         ('su(8) on J, kappa 1.07', {'TrP2': 1, 'TrJ2': -1.07, '(TrJ)^2': 1.07/8}, (4 - 1.07)/(8 - 7*1.07)),
                         ('su(8) on G, kappa 1.07', {'TrP2': 1, 'TrG2': -1.07, '(TrG)^2': 1.07/8}, 4/(8 - 7*1.07))):
    ru, rm, p_ = ratio_of(coef)
    print(f'5. {nm}: ratio_u {ru:.12f} (closed {closed:.12f}); ratio with the phi-sphere minimum {rm:.12f}; '
          f'plane {dict((kk, round(float(vv), 6)) for kk, vv in p_.items())}', flush=True)


def coef_class(kP, kJ, kL, kG, wP, wJ, wL, wG):
    return {'TrP2': 1 - kP, '(TrP)^2': kP*wP/16, 'TrJ2': -kJ, '(TrJ)^2': kJ*wJ/8, 'TrJL2': -kL,
            '(TrJL)^2': kL*wL/8, 'TrG2': -kG, '(TrG)^2': kG*wG/8}


def feas(z):
    ru, rm, p_ = ratio_of(coef_class(*z))
    ok = (p_['AS'] < 0 and p_['AS'] + p_['AT'] > 0 and min(p_['D1'], p_['DU']) > 0)
    return ok, ru, rm, p_


rng = np.random.default_rng(77)
best = dict(u_all=None, u_right=None, min_right=None)
nfeas = 0
nright = 0
for _ in range(400000):
    z = np.concatenate([rng.uniform(0, 1.3, 4)*(rng.uniform(size=4) < 0.7), rng.uniform(0, 1, 4)])
    ok, ru, rm, p_ = feas(z)
    if not ok:
        continue
    nfeas += 1
    right = p_['Ku'] < p_['Kd']
    nright += right
    for key, val, cond in (('u_all', ru, True), ('u_right', ru, right), ('min_right', rm, right)):
        if cond and (best[key] is None or val < best[key][0]):
            best[key] = (val, z)
print(f'5. uniform u(N) exchanges on P, J, J_L, G (couplings kappa_X in [0, 1.3], singlet weights w_X in [0, 1]): '
      f'{nfeas} feasible samples (rank one favoured, bounded on rank one, d > 0), {nright} with k_u < k_d', flush=True)
for key in best:
    print(f'   sampled min of {key}: {best[key][0]:.6f} at {np.round(best[key][1], 4).tolist()}', flush=True)


def pen(z, key):
    zc = np.clip(z, 0, None)
    zc[4:] = np.clip(zc[4:], 0, 1)
    ok, ru, rm, p_ = feas(zc)
    right = p_['Ku'] < p_['Kd']
    if not ok or (key != 'u_all' and not right):
        return 1e3 + max(p_['AS'], 0) - min(p_['AS'] + p_['AT'], 0) + max(p_['Ku'] - p_['Kd'], 0)
    return ru if key in ('u_all', 'u_right') else rm


OUT['class'] = dict(n_feasible=int(nfeas), n_ordering_right=int(nright))
for key in best:
    loc = []
    for _ in range(25):
        z0 = best[key][1] + rng.normal(size=8)*0.05
        r = minimize(pen, z0, args=(key,), method='Nelder-Mead', options=dict(maxiter=20000, xatol=1e-12, fatol=1e-14))
        loc.append((r.fun, np.clip(r.x, 0, None)))
    loc.sort(key=lambda t: t[0])
    print(f'   local refinement of {key}: min {loc[0][0]:.9f} at {np.round(loc[0][1], 6).tolist()}', flush=True)
    OUT['class'][key] = dict(sampled=float(best[key][0]), local=float(loc[0][0]), argmin=loc[0][1].tolist())
# the edge kappa_tot = 1 with traceless exchanges only (w = 1): ratio = 2(4 - 3p - j)^2/((2 - p)(4 - 2p - j)), p, j >= 0
p, j = sp.symbols('p j', nonnegative=True)
edge = 2*(4 - 3*p - j)**2/((2 - p)*(4 - 2*p - j))
show('   traceless edge (kP = p, kJ = j, kG = 1 - p - j, kL = 0), ratio_u', edge)
show('   along j = 1 - p (kG = 0)', sp.factor(edge.subs(j, 1 - p)))
show('   its derivative in p', sp.factor(sp.diff(edge.subs(j, 1 - p), p)))

# ---------------------------------------------------------------- 6. the LR-block exchange (beyond the uniform class)
cO = sp.symbols('c', nonnegative=True)
rLR = sp.simplify(2*(4 - 3*k - 2*cO)**2/((16 - 15*k)*(4 - 2*k)))
show('6. su(16) + (-c b) 2 Tr(P_LR P_LR^dag): ratio', rLR)
for kv in (1.01, 1.03, 1.06):
    sol = sp.solve(sp.Eq(rLR.subs(k, kv), 1), cO)
    print(f'   kappa {kv}: ratio < 1 for c in ({min(sol):.4f}, {max(sol):.4f}); ratio at c = 0.3: '
          f'{float(rLR.subs({k: kv, cO: 0.3})):.6f}; ordering k_u < k_d holds for every c >= 0', flush=True)
ru, rm, p_ = ratio_of({'TrP2': 1 - 1.03, '(TrP)^2': 1.03/16, 'TrO2': -0.3})
print(f'   check by the invariant table: ratio_u {ru:.6f}, ratio_min {rm:.6f}, plane {p_}', flush=True)
(HERE/'r3_closed_forms.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
print('done')
