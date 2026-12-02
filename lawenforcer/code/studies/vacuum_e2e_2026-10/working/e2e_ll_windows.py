"""End-to-end vacuum test, addition A4 (E2E_FROZEN.txt; reported, not deciding): one-step leading-log windows.

For R, M1, M2 and W (A coincides with R at leading log): lam(t) = lam0(kappa) + t beta(lam0(kappa))/16pi^2 with
beta = P + kappa Q + kappa^2 R (three engine beta calls, as in e2e_q5_ll.py), block masses (1 + t B/16pi^2) m0^2,
t = ln(w/mu0). D7 as in Q5: radial tuning of m0^2 at r_w on the D5 ray, then the same 34 starts with the polynomial
V_LL plus the EFT wall. Grid {1.000, 1.005, 1.01, 1.02, 1.03, 1.05, 1.07, 1.08, 1.09, 1.10, 1.11, 1.13}; every grid
transition bisected to |dkappa| <= 2e-3.

Usage: python e2e_ll_windows.py <run_id>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import e2e_common as EC  # noqa: E402
import e2e_run as ER  # noqa: E402
from ro_common import Engine, invariance_residual, PI16, mass_beta_matrix  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
JS = HERE/f'e2e_ll_windows_run{RUN}.json'
GRID = [1.000, 1.005, 1.01, 1.02, 1.03, 1.05, 1.07, 1.08, 1.09, 1.10, 1.11, 1.13]
TOL = 2e-3
OUT = {'protocol': 'E2E_FROZEN.txt A4', 'grid': GRID, 'tol': TOL, 'configs': {}}


def dump():
    JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')


T0 = time.time()
rng = np.random.default_rng(20261021)
m80 = EC.MODEL
choice = None
for cpj in (False, True):
    for ch in (False, True):
        r_ = invariance_residual(m80.build_Y(EC.G_COUP, EC.YM, cpj, ch), m80.theta, m80.tauF, rng)
        if r_ < 1e-9 and choice is None:
            choice = (cpj, ch)
Y0 = m80.build_Y(EC.G_COUP, EC.YM, *choice)
eng = Engine(m80.theta, m80.tauF, m80.grp, 3, 3, [4, 2, 2])
g3 = np.array([EC.G_COUP]*3)
lam_spec = Engine.three_channels(eng.fermion_tensor(Y0))/EC.GSQ
dd = np.eye(72)
lam_X = np.zeros_like(lam_spec)
lam_X[:72, :72, :72, :72] = (-lam_spec[:72, :72, :72, :72]
                             + 2*(np.einsum('ab,cd->abcd', dd, dd) + np.einsum('ac,bd->abcd', dd, dd)
                                  + np.einsum('ad,bc->abcd', dd, dd))/(8*EC.B))


def beta_of(lam):
    dl, _, _ = eng.beta(lam, Y0, g3)
    return dl


P = beta_of(lam_spec)
bp = beta_of(lam_spec + lam_X)
bm = beta_of(lam_spec - lam_X)
Qb = (bp - bm)/2
Rb = (bp + bm)/2 - P
del bp, bm
PH = {k: np.ascontiguousarray(v[:72, :72, :72, :72]).reshape(5184, 5184) for k, v in
      (('spec', lam_spec), ('X', lam_X), ('P', P), ('Q', Qb), ('R', Rb))}
print(f'beta decomposition built ({round(time.time() - T0)} s)', flush=True)
P10 = m80.P10[:72, :72]
P6 = m80.P6[:72, :72]
BM_CACHE = {}


def mass_factors(kap, t):
    if kap not in BM_CACHE:
        Bm, offd = mass_beta_matrix(eng, m80, lam_spec + kap*lam_X, Y0, g3)
        BM_CACHE[kap] = (Bm, offd)
    Bm, offd = BM_CACHE[kap]
    return (np.eye(3) + t*Bm/PI16) @ np.ones(3), offd


def V_LL(q, LH, u, m0sq):
    qq = np.kron(q, q)
    Lq = LH @ qq
    V4 = float(qq @ Lq)/24
    g4 = Lq.reshape(72, 72) @ q/6
    Mq = u[0]*(P10 @ q) + u[1]*(P6 @ q)
    return 0.5*m0sq*float(q @ Mq) + V4, m0sq*Mq + g4


def decide_ll(kap, cp, t):
    from scipy.optimize import minimize
    LH = PH['spec'] + kap*PH['X'] + t*(PH['P'] + kap*PH['Q'] + kap*kap*PH['R'])/PI16
    u, offd = mass_factors(kap, t)
    r = cp['r_w']
    qd = r*EC.QD5
    Q = float(np.kron(qd, qd) @ (LH @ np.kron(qd, qd)))/24/r**4
    m0sq = -2*Q*r*r/u[0]
    VD, _ = V_LL(qd, LH, u, m0sq)
    vacuum = Q > 0
    scale = abs(VD) if VD != 0 else 1.0
    rows = []
    for name, rad, uu in ER.STARTS:
        def fun(q):
            V, g = V_LL(q, LH, u, m0sq)
            Vw, gw = EC.wall_part(q, cp['mu2'])
            return (V + Vw)/scale, (g + gw)/scale
        res = minimize(fun, rad*r*uu, jac=True, method='L-BFGS-B',
                       options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50))
        cl = EC.classify(res.x, cp)
        rows.append(dict(start=name, V=float(res.fun*scale), dV_rel=float(res.fun - VD/scale), cls=cl))
    tol = 1e-9*scale
    bad = [x for x in rows if x['V'] < VD - tol and ((not x['cls']['D5_orbit']) or x['cls']['wall'])]
    nonD5 = [x for x in rows if not x['cls']['D5_orbit']]
    bn = min(nonD5, key=lambda x: x['V']) if nonD5 else None
    return dict(kappa=kap, Q_D5=Q, m0sq=m0sq, u=u.tolist(), V_D5=VD, vacuum=bool(vacuum), D7=bool(vacuum and not bad),
                n_bad=len(bad), n_D5_orbit=sum(1 for x in rows if x['cls']['D5_orbit']), best_nonD5=bn)


def line(cfg, rr):
    bn = rr['best_nonD5']
    bns = 'none' if bn is None else (f"{bn['start']} dV/|V|={bn['dV_rel']:+.3e} rank1={bn['cls']['rank_one']} "
                                     f"sigma={bn['cls']['sigma_ratios'][:4]} colour={bn['cls']['colour_marg']} "
                                     f"weak={bn['cls']['weak_marg']} wall={bn['cls']['wall']}")
    return (f"A4 {cfg} k={rr['kappa']:.5f}: D7={rr['D7']} vacuum={rr['vacuum']} Q_D5={rr['Q_D5']:.5e} "
            f"V_D5={rr['V_D5']:.5e} D5-orbit ends {rr['n_D5_orbit']}/34 bad={rr['n_bad']} | best non-D5: {bns}")


for cfg in ('R', 'M1', 'M2', 'W'):
    cp = EC.cfg_params(cfg)
    t = float(np.log(cp['w']/cp['mu0']))
    res = {}
    for kap in GRID:
        rr = decide_ll(kap, cp, t)
        res[kap] = rr
        print(line(cfg, rr) + f'  [{round(time.time() - T0)} s]', flush=True)
    for rnd in range(10):
        ks = sorted(res)
        pend = [round((ks[i] + ks[i + 1])/2, 6) for i in range(len(ks) - 1)
                if res[ks[i]]['D7'] != res[ks[i + 1]]['D7'] and ks[i + 1] - ks[i] > TOL]
        if not pend:
            break
        for kap in pend:
            rr = decide_ll(kap, cp, t)
            res[kap] = rr
            print(line(cfg, rr) + f'  [bisect {rnd + 1}; {round(time.time() - T0)} s]', flush=True)
    ks = sorted(res)
    isl = []
    i = 0
    while i < len(ks):
        if res[ks[i]]['D7']:
            j = i
            while j + 1 < len(ks) and res[ks[j + 1]]['D7']:
                j += 1
            isl.append(dict(kappa_low=ks[i], kappa_high=ks[j], width=ks[j] - ks[i],
                            fails_below=ks[i - 1] if i > 0 else None, fails_above=ks[j + 1] if j + 1 < len(ks) else None,
                            competitor_below=res[ks[i - 1]]['best_nonD5'] if i > 0 else None,
                            competitor_above=res[ks[j + 1]]['best_nonD5'] if j + 1 < len(ks) else None,
                            vacuum_above=res[ks[j + 1]]['vacuum'] if j + 1 < len(ks) else None))
            i = j + 1
        else:
            i += 1
    OUT['configs'][cfg] = dict(t=t, islands=isl, points={str(k): v for k, v in res.items()})
    dump()
    for it in isl:
        print(f"A4 {cfg} (t = {t:.4f}): D7 on [{it['kappa_low']:.5f}, {it['kappa_high']:.5f}] (width {it['width']:.5f}); "
              f"fails at {it['fails_below']} and {it['fails_above']} (D5 vacuum above: {it['vacuum_above']})", flush=True)
    if not isl:
        print(f'A4 {cfg} (t = {t:.4f}): no D7 on the grid', flush=True)
print(f'done ({round(time.time() - T0)} s)', flush=True)
dump()
