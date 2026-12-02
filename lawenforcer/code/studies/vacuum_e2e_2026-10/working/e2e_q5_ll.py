"""End-to-end vacuum test, Q5 (secondary, E2E_FROZEN.txt): leading-log cross-check at configuration R.

One RG step with the 80-field engine (complex bidoublet, yD = g):
  lam(t) = lam0(kappa) + t beta_lam(lam0(kappa))/16pi^2,  m_R^2(t) = (1 + t B/16pi^2) m0^2 (blocks 10, 6, phi),
  t = ln(w/mu0), mu0 = Lambda, w = M_N.
lam0(kappa) = lam_spec + kappa lam_X with lam_X = -lam_spec|_H + lam_T/(8b) (the exchange -(1/b)(S - T^2/8); Q1a of
e2e_run checked lam_spec|_H = (1/b) S). beta is quadratic in kappa: P + kappa Q + kappa^2 R from three beta calls.
D7 is decided with the polynomial V_LL on the 72-dim H space at kappa in {k_low - 0.01, k_low + 0.01, 1.07,
k_high - 0.01, k_high + 0.01}, taking R's fixed-order edges from e2e_run<id>.json.

Usage: python e2e_q5_ll.py <run_id> <e2e_run_json>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e2e_common as EC  # noqa: E402
from ro_common import Engine, invariance_residual, quartic_value, quartic_grad, PI16, mass_beta_matrix  # noqa: E402
import numpy as np  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
SRC = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE/'e2e_run1.json'
OUT = {'checks': [], 'protocol': 'E2E_FROZEN.txt Q5', 'source': str(SRC)}
JS = HERE/f'e2e_q5_run{RUN}.json'


def dump():
    JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')


def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    print(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + str(detail), flush=True)
    dump()


T0 = time.time()
src = json.loads(SRC.read_text(encoding='utf-8'))
wR = src['windows'].get('R|main')
if wR is None:
    print('R has no fixed-order window; Q5 evaluates kappa_ref only', flush=True)
    KAPS = [1.07]
else:
    KAPS = [round(wR['kappa_low'] - 0.01, 6), round(wR['kappa_low'] + 0.01, 6), 1.07,
            round(wR['kappa_high'] - 0.01, 6), round(wR['kappa_high'] + 0.01, 6)]
FROZEN_KAPS = list(KAPS)
for arg in sys.argv[3:]:
    if arg.startswith('--extra='):
        for k_ in arg.split('=', 1)[1].split(','):
            if float(k_) not in KAPS:
                KAPS.append(float(k_))
KAPS = sorted(KAPS)
OUT['kappas'] = KAPS
OUT['frozen_kappas'] = FROZEN_KAPS
OUT['added_kappas (A3)'] = [k_ for k_ in KAPS if k_ not in FROZEN_KAPS]
cp = EC.cfg_params('R')
t_log = float(np.log(cp['w']/cp['mu0']))
rng = np.random.default_rng(20261021)
m80 = EC.MODEL
choice = None
for cpj in (False, True):
    for ch in (False, True):
        r = invariance_residual(m80.build_Y(EC.G_COUP, EC.YM, cpj, ch), m80.theta, m80.tauF, rng)
        if r < 1e-9 and choice is None:
            choice = (cpj, ch)
Y0 = m80.build_Y(EC.G_COUP, EC.YM, *choice)
eng = Engine(m80.theta, m80.tauF, m80.grp, 3, 3, [4, 2, 2])
g3 = np.array([EC.G_COUP]*3)
lam_spec = Engine.three_channels(eng.fermion_tensor(Y0))/EC.GSQ
nS = 80
lam_T = np.zeros((nS,)*4)
idx = np.arange(72)
dd = np.zeros((72, 72))
dd[idx, idx] = 1.0
lam_T[:72, :72, :72, :72] = 2*(np.einsum('ab,cd->abcd', dd, dd) + np.einsum('ac,bd->abcd', dd, dd)
                              + np.einsum('ad,bc->abcd', dd, dd))
lam_X = np.zeros_like(lam_spec)
lam_X[:72, :72, :72, :72] = -lam_spec[:72, :72, :72, :72] + lam_T[:72, :72, :72, :72]/(8*EC.B)
del lam_T
# check: lam_X reproduces -(1/b)(S - T^2/8) on H
errs = []
for _ in range(3):
    qH = rng.normal(size=72)*0.1
    _, G, T, S = EC.tree_parts(qH)
    q80 = np.concatenate([qH, np.zeros(8)])
    errs.append(abs(quartic_value(lam_X, q80) + (S - T*T/8)/EC.B)/abs((S - T*T/8)/EC.B))
check('Q5 exchange tensor = -(1/b)(S - T^2/8) on H (3 random q)', max(errs) < 1e-10, f'max rel {max(errs):.1e}')
print(f'tensors built ({round(time.time() - T0)} s)', flush=True)


def beta_of(lam):
    dl, _, _ = eng.beta(lam, Y0, g3)
    return dl


P = beta_of(lam_spec)
print(f'beta(spec) ({round(time.time() - T0)} s)', flush=True)
bp = beta_of(lam_spec + lam_X)
print(f'beta(spec + X) ({round(time.time() - T0)} s)', flush=True)
bm = beta_of(lam_spec - lam_X)
print(f'beta(spec - X) ({round(time.time() - T0)} s)', flush=True)
Qb = (bp - bm)/2
Rb = (bp + bm)/2 - P
del bp, bm
# check the quadratic decomposition at kappa = 0.5
b05 = beta_of(lam_spec + 0.5*lam_X)
dq = np.max(np.abs(b05 - (P + 0.5*Qb + 0.25*Rb)))/np.max(np.abs(b05))
del b05
check('Q5 beta quadratic in kappa (direct beta at kappa = 0.5 vs P + kQ + k^2 R)', dq < 1e-10, f'max rel {dq:.1e}')
print(f'beta decomposition checked ({round(time.time() - T0)} s)', flush=True)


def ll_tensor_H(kap):
    lam = lam_spec + kap*lam_X + t_log*(P + kap*Qb + kap*kap*Rb)/PI16
    LH = np.ascontiguousarray(lam[:72, :72, :72, :72]).reshape(72*72, 72*72)
    Bm, offd = mass_beta_matrix(eng, m80, lam_spec + kap*lam_X, Y0, g3)
    U = np.eye(3) + t_log*Bm/PI16
    u = U @ np.ones(3)          # m_R^2(t) = u_R m0^2 for universal m0^2 at mu0
    return LH, u, offd


P10 = m80.P10[:72, :72]
P6 = m80.P6[:72, :72]


def V_LL(q, LH, u, m0sq):
    qq = np.kron(q, q)
    Lq = LH @ qq
    V4 = float(qq @ Lq)/24
    g4 = Lq.reshape(72, 72) @ q/6
    Mq = u[0]*(P10 @ q) + u[1]*(P6 @ q)
    V2 = 0.5*m0sq*float(q @ Mq)
    return V2 + V4, m0sq*Mq + g4


def decide_ll(kap):
    from scipy.optimize import minimize
    import e2e_run as ER
    LH, u, offd = ll_tensor_H(kap)
    r = cp['r_w']
    qd = r*EC.QD5
    Q = float(np.kron(qd, qd) @ (LH @ np.kron(qd, qd)))/24/r**4
    m0sq = -2*Q*r*r/u[0]
    VD, _ = V_LL(qd, LH, u, m0sq)
    d2 = 2*u[0]*m0sq + 12*Q*r*r         # d^2/dr^2 of u10 m0 r^2 + Q r^4 (|q|^2 = 2 r^2 along D5)
    vacuum = d2 > 0
    scale = abs(VD)
    rows = []
    for name, rad, uu in ER.STARTS:
        q0 = rad*r*uu

        def fun(q):
            V, g = V_LL(q, LH, u, m0sq)
            Vw, gw = EC.wall_part(q, cp['mu2'])
            return (V + Vw)/scale, (g + gw)/scale
        res = minimize(fun, q0, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50))
        cl = EC.classify(res.x, cp)
        rows.append(dict(start=name, V=float(res.fun*scale), dV_rel=float(res.fun - VD/scale), cls=cl, nit=int(res.nit)))
    tol = 1e-9*scale
    bad = [x for x in rows if x['V'] < VD - tol and ((not x['cls']['D5_orbit']) or x['cls']['wall'])]
    nonD5 = [x for x in rows if not x['cls']['D5_orbit']]
    bn = min(nonD5, key=lambda x: x['V']) if nonD5 else None
    return dict(kappa=kap, m0sq=m0sq, u=u.tolist(), mass_offd=offd, V_D5=VD, d2=d2, vacuum=bool(vacuum),
                D7=bool(vacuum and not bad), n_bad=len(bad), best_nonD5=bn)


res_all = {}
for kap in KAPS:
    t1 = time.time()
    rr = decide_ll(kap)
    res_all[str(kap)] = rr
    bn = rr['best_nonD5']
    print(f"Q5 LL k={kap:.5f}: D7={rr['D7']} vacuum={rr['vacuum']} V_D5={rr['V_D5']:.6e} m0^2={rr['m0sq']:.6e} "
          f"u={np.round(rr['u'], 6).tolist()} bad={rr['n_bad']} | best non-D5: "
          f"{'none' if bn is None else (bn['start'] + ' dV/|V|=' + format(bn['dV_rel'], '+.3e') + ' rank1=' + str(bn['cls']['rank_one']) + ' sigma=' + str(bn['cls']['sigma_ratios'][:4]) + ' wall=' + str(bn['cls']['wall']))}"
          f" | {round(time.time() - t1)} s", flush=True)
    OUT['results'] = res_all
    dump()
agree = {}
scanR = src.get('scan', {}).get('R|main', {})
for kap in KAPS:
    k_ = str(kap)
    if wR is not None:
        fo_D7 = bool(wR['kappa_low'] <= kap <= wR['kappa_high'])
    else:
        fo_D7 = scanR[k_]['D7'] if k_ in scanR else None     # R has no window: compare point by point with the scan
    agree[k_] = dict(LL=res_all[k_]['D7'], fixed_order=fo_D7, agree=(fo_D7 is None or fo_D7 == res_all[k_]['D7']))
OUT['agreement'] = agree
check('Q5 LL D7 agrees with the fixed-order D7 at the same kappa (reported, not deciding)',
      all(v['agree'] for v in agree.values()), agree)
print(f'done ({round(time.time() - T0)} s)', flush=True)
dump()
