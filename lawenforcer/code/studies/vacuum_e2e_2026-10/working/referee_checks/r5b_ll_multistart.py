"""Referee r5b: search coverage and mass-split robustness of the one-step LL D7 at R (kappa = 1.05, 1.07, 1.075).
Potential: V = (m10^2/2)[q.P10 q + rho q.P6 q] + lambda_LL q^4/24 + the record's EFT wall, with lambda_LL the one-step
H block saved by r4 (engine) and m10^2 = -2 Q_D5 r_w^2 (D5 stationary at r_w).  rho = m6^2/m10^2 at mu = w:
  record convention (u6/u10 from the A4 JSON), the bidoublet mass a = 0 (r3), the exponentiated ratio (r3), rho = 1,
  and configuration A done consistently (bidoublet mass a = sigma enters the H-mass running additively; r3).
Starts: the record's 34 (e2e_run.STARTS) for every variant, plus r5a's 145 new starts for the record convention.
The classification and the wall are the record's (e2e_common): this checks the search and the mass convention.
Usage: python r5b_ll_multistart.py <scratch_dir>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

SCR = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None
T_R = float(np.log(1.479/9.766))
B_ = 1/(8*0.53513**2)
P16 = 16*np.pi**2


def rho_variants(kap):
    ll = json.loads((HERE.parent/'e2e_ll_windows_run1.json').read_text(encoding='utf-8'))['configs']['R']['points'][str(kap)]
    r3 = json.loads((HERE/'r3_ll_rg_identity_run1.json').read_text(encoding='utf-8'))
    u10, u6 = ll['u'][0], ll['u'][1]
    phi = (T_R*(2/B_)/P16)                          # the bidoublet-mass term in u10 and u6 (record convention)
    u10a, u6a = u10 - phi, u6 - phi                 # a = 0
    Q = ll['Q_D5']
    r_w = (1.479/9.766)*np.sqrt(B_)
    m10 = -2*Q*r_w**2
    sigma = (1.479/9.766)**2/2
    dA = T_R*(2/B_)*sigma/P16                       # additive H-mass running from the bidoublet mass sigma (config A)
    m6A = u6a*(m10 - dA)/u10a + dA
    return dict(record=u6/u10, a0=u6a/u10a, exponentiated=np.exp(u6a - 1)/np.exp(u10a - 1), equal=1.0, A_consistent=m6A/m10), Q, m10


def run(task):
    kap, variant, which_starts = task
    import e2e_common as EC
    import e2e_run as ER
    from scipy.optimize import minimize
    import r5a_fo_multistart as R5A
    LH = np.load(SCR/f'LH_R_{kap}.npy')
    rhos, Q, m10 = rho_variants(kap)
    rho = rhos[variant]
    cp = EC.cfg_params('R')
    r = cp['r_w']
    P10, P6 = EC.MODEL.P10[:72, :72], EC.MODEL.P6[:72, :72]
    qd = r*EC.QD5
    Qchk = float(np.kron(qd, qd) @ (LH @ np.kron(qd, qd)))/24/r**4

    def V_LL(q):
        qq = np.kron(q, q)
        Lq = LH @ qq
        Mq = P10 @ q + rho*(P6 @ q)
        return 0.5*m10*float(q @ Mq) + float(qq @ Lq)/24, m10*Mq + Lq.reshape(72, 72) @ q/6
    VD = V_LL(qd)[0]
    scale = abs(VD)
    starts = list(ER.STARTS) if which_starts == 'record' else R5A.make_starts()
    rows = []
    for name, rad, u in starts:
        def fun(q):
            V, g = V_LL(q)
            Vw, gw = EC.wall_part(q, cp['mu2'])
            return (V + Vw)/scale, (g + gw)/scale
        res = minimize(fun, rad*r*u, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50))
        cl = EC.classify(res.x, cp)
        rows.append(dict(start=name, dV_rel=float(res.fun - VD/scale), D5_orbit=cl['D5_orbit'], wall=cl['wall'],
                         sig=cl['sigma_ratios'][:4], colour=cl['colour_marg'], weak=cl['weak_marg'], sextet=cl['sextet_frac']))
    bad = [x for x in rows if x['dV_rel'] < -1e-9 and ((not x['D5_orbit']) or x['wall'])]
    nonD5 = [x for x in rows if not x['D5_orbit']]
    best = min(nonD5, key=lambda x: x['dV_rel']) if nonD5 else None
    return dict(kappa=kap, variant=variant, rho=rho, starts=which_starts, Q_D5=Qchk, Q_D5_json=Q, n=len(rows),
                n_D5=sum(x['D5_orbit'] for x in rows), n_bad=len(bad), D7=(Q > 0 and not bad), best_nonD5=best)


if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    T0 = time.time()
    tasks = [(k, 'record', 'new') for k in (1.05, 1.07)]
    tasks += [(k, v, 'record') for k in (1.05, 1.07, 1.075) for v in ('a0', 'exponentiated', 'equal', 'A_consistent')]
    for k in (1.05, 1.07, 1.075):
        print(f'rho variants at kappa {k}: ' + ', '.join(f'{a} {b:.4f}' for a, b in rho_variants(k)[0].items()), flush=True)
    out = {}
    with ProcessPoolExecutor(max_workers=3) as ex:
        for res in ex.map(run, tasks):
            out[f"{res['kappa']}|{res['variant']}|{res['starts']}"] = res
            b = res['best_nonD5']
            print(f"k={res['kappa']} rho={res['rho']:.4f} ({res['variant']}, {res['starts']} starts, n={res['n']}): Q_D5 {res['Q_D5']:.6f} "
                  f"(JSON {res['Q_D5_json']:.6f}); D5-orbit ends {res['n_D5']}; bad {res['n_bad']}; D7 {res['D7']} | best non-D5: "
                  + ('none' if b is None else f"{b['start']} dV/|V| {b['dV_rel']:+.3e} sigma {b['sig']} sextet {b['sextet']:.3f}")
                  + f"  [{round(time.time() - T0)} s]", flush=True)
            (HERE/'r5b_ll_multistart_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
