"""Referee r5a: search-coverage check of the fixed-order D7 islands (uses the code under review for V and its gradient:
this tests the SEARCH, not the formulas, which r1b checked independently).
New starts (seed 777), different radii and structured families, at points where run 1 / A1 found D7:
R 1.02, 1.025, 1.03; M1 1.04; A 1.03.  A start 'fails D7' if it ends below V_D5 - 1e-9|V_D5| off D5's orbit or at the wall.
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np  # noqa: E402

N_RANDOM = 100
RADII = [0.3, 0.6, 0.9, 1.2, 1.6, 2.2, 3.0]


def make_starts():
    import e2e_common as EC
    rng = np.random.default_rng(777)
    out = []
    for i in range(N_RANDOM):                       # Gaussian, new seed, seven radii
        z = rng.normal(size=72)
        out.append((f'gauss{i:03d}', RADII[i % 7], z*np.sqrt(2)/np.linalg.norm(z)))
    for k in range(2, 9):                           # random rank-k complex symmetric
        for j in range(3):
            V = rng.normal(size=(8, k)) + 1j*rng.normal(size=(8, k))
            s = rng.uniform(0.2, 1.0, size=k)
            H = EC.unitT((V*s) @ V.T)
            out.append((f'rank{k}_{j}', [0.7, 1.0, 1.4][j], EC.q_of_H(H)))
    P10, P6 = EC.MODEL.P10[:72, :72], EC.MODEL.P6[:72, :72]
    for j in range(6):                              # pure 10 / pure 6 random
        z = rng.normal(size=72)
        for nm, P in (('pure10', P10), ('pure6', P6)):
            v = P @ z
            out.append((f'{nm}_{j}', [0.6, 1.0, 1.5][j % 3], v*np.sqrt(2)/np.linalg.norm(v)))
    named = EC.named_points()
    for nm in ('C4_decuplet', 'E_decuplet', 'E', 'S_decuplet', 'T_colour2', 'sextet'):
        for j, eps in enumerate((0.05, 0.2)):        # larger perturbations than run 1's 1e-3
            u = EC.q_of_H(named[nm])
            p = rng.normal(size=72)
            out.append((f'{nm}_p{eps}', 1.0, u + eps*np.sqrt(2)*p/np.linalg.norm(p)))
    return out


def run_point(task):
    cfg, kap = task
    import e2e_common as EC
    import e2e_run as ER
    from scipy.optimize import minimize
    cp = EC.cfg_params(cfg)
    tu = ER.tune_m0(cp, kap)
    V_D5 = tu['V_D5']
    scale = abs(V_D5)
    rows = []
    for name, rad, u in make_starts():
        q0 = rad*cp['r_w']*u

        def fun(q):
            V, g = EC.V_and_grad(q, tu['m0sq'], kap, cp, True, True, wall=True)
            return V/scale, g/scale
        res = minimize(fun, q0, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50))
        cl = EC.classify(res.x, cp)
        Vf = float(res.fun*scale)
        rows.append(dict(start=name, dV_rel=(Vf - V_D5)/scale, D5_orbit=cl['D5_orbit'], wall=cl['wall'],
                         rank_one=cl['rank_one'], sig=cl['sigma_ratios'][:4], colour=cl['colour_marg'], weak=cl['weak_marg'],
                         sextet=cl['sextet_frac'], nit=int(res.nit)))
    bad = [r for r in rows if r['dV_rel'] < -1e-9 and ((not r['D5_orbit']) or r['wall'])]
    nonD5 = [r for r in rows if not r['D5_orbit']]
    best = min(nonD5, key=lambda r: r['dV_rel']) if nonD5 else None
    return dict(cfg=cfg, kappa=kap, m0sq=tu['m0sq'], V_D5=V_D5, vacuum=tu['vacuum'], n=len(rows), n_bad=len(bad),
                n_D5=sum(r['D5_orbit'] for r in rows), best_nonD5=best, bad=bad[:5])


if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    T0 = time.time()
    tasks = [('R', 1.02), ('R', 1.025), ('R', 1.03), ('M1', 1.04), ('A', 1.03)]
    out = {}
    with ProcessPoolExecutor(max_workers=5) as ex:
        for res in ex.map(run_point, tasks):
            out[f"{res['cfg']}|{res['kappa']}"] = res
            b = res['best_nonD5']
            print(f"{res['cfg']} k={res['kappa']}: vacuum {res['vacuum']}, {res['n']} new starts, {res['n_D5']} end on D5's orbit, "
                  f"{res['n_bad']} below V_D5 off the orbit | best non-D5: "
                  + ('none' if b is None else f"{b['start']} dV/|V| {b['dV_rel']:+.3e} sigma {b['sig']} colour {b['colour']} "
                     f"weak {b['weak']} sextet {b['sextet']:.3f}") + f"  [{round(time.time() - T0)} s]", flush=True)
            (HERE/'r5a_fo_multistart_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
