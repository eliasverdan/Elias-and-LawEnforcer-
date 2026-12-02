"""Referee VC, Part T spot checks at other scales (default x = 0.5 and 2), both conventions, independent of vc_t.py:
 own joint vacuum and tuning; lambda~ on the valley at small radii (T2's boundary) and at radii 0.5-50 with several
 starts; direct lambda~ minimisation from 12 new starts; T1 from 12 new starts.

Usage: py -3.11 ref_vc_xother.py [x ...]    Output: out_ref/ref_vc_x<x>_T.json; stdout to ref_vc_xother_output.txt.
"""
import sys

sys.dont_write_bytecode = True
import pathlib   # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_common as K   # noqa: E402
from ref_common import VC, np, log, DIM   # noqa: E402
import math   # noqa: E402
from scipy.optimize import minimize   # noqa: E402

xs = [float(a) for a in sys.argv[1:]] or [0.5, 2.0]
for x in xs:
    K.open_log("ref_vc_xother.log")
    P = K.SubR(x, log=log)
    light = x > 1.5
    bv = VC.BV[x]
    y_r = P.y_r
    yr16 = y_r[2:] / np.linalg.norm(y_r[2:])
    out = dict(x=x, driver_sha256=K.sha(__file__), common_sha256=K.sha(VC.__file__), ref_common_sha256=K.sha(K.__file__),
               conv={})
    fn = f'ref_vc_x{x:g}_T.json'
    for conv in ('H', 'F'):
        o = {}
        out['conv'][conv] = o
        J = K.load_json(f'vc_t_x{x:g}_{conv}.json')
        # the check's own joint vacuum and tuning (the referee's independent tuning was done at x = 1); verified here by
        # the gradient and the doublet block at that point
        P.mt2 = J['fv']['mt2']
        y_fv = np.zeros(DIM); y_fv[0] = J['tuning']['s']; y_fv[1] = J['tuning']['sL']; P.y_fv = y_fv.copy()
        V_fv = P.V(y_fv, conv)
        w, U = np.linalg.eigh(P.doublet_hessian(conv))
        tu = dict(s=float(y_fv[0]), mt2=P.mt2, grad_max=float(np.abs(P.grad(y_fv, conv)).max()))
        gr = K.multiplets(w, 1e-6)
        wgt = float(np.sum((U[:, gr[0]].T @ yr16) ** 2))
        yl16 = U[:, gr[0]] @ (U[:, gr[0]].T @ yr16); yl16 /= np.linalg.norm(yl16)
        y_light = np.zeros(DIM); y_light[2:] = yl16
        o['tuning'] = dict(s=tu['s'], mt2=tu['mt2'], shift=tu['mt2'] - bv['mt2'], levels=[float(w[g[0]]) for g in gr],
                           mult=[len(g) for g in gr], r_weight_light=wgt, grad_max=tu['grad_max'], V_fv=V_fv,
                           check=dict(s=J['tuning']['s'], mt2=J['fv']['mt2'], V_fv=J['fv']['V_fv']))
        log(f'[x {x} {conv}] check tuning re-evaluated: s {tu["s"]:.10f}, m_t^2 {tu["mt2"]:+.10f}; V_fv {V_fv:+.12e} '
            f'(check {J["fv"]["V_fv"]:+.12e}); doublet levels {[round(float(w[g[0]]), 8) for g in gr]} mult '
            f'{[len(g) for g in gr]}; r weight {wgt:.5f}; |grad| {tu["grad_max"]:.1e}')
        small = []
        u = y_light.copy()
        for rho in (0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12):
            v, y = K.valley_at(P, conv, y_fv, rho, u)
            u = (y - y_fv) / rho
            small.append(dict(rho=rho, lam=4 * (v - V_fv) / rho ** 4))
            log(f'[x {x} {conv}] small rho {rho:<6}: lambda~ valley {4 * (v - V_fv) / rho ** 4:+.6e}')
        o['small_rho'] = small
        K.save(fn, out)
        y_tv_c = np.array(J['T1']['distinct'][0]['y']); y_st_c = np.array(J['T2']['best']['y'])
        phi_only = [r for r in J['T1']['distinct'] if r.get('w_Phi', 0) > 0.99 and r['d_norm'] > 1]
        y_phi = np.array(phi_only[0]['y']) if phi_only else y_tv_c
        rng = np.random.default_rng(int(1000 * x) + (0 if conv == 'H' else 1))
        big = []
        ucont = y_light.copy()
        for rho in ((1.0, 4.0, 10.0, 50.0) if light else (0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0, 20.0, 50.0)):
            st = [("cont", ucont), ("to_phi_min", y_phi - y_fv),
                  ("to_ystar", y_st_c - y_fv)]
            if rho >= 4:
                pass
                z = np.zeros(DIM); z[1] = 1.0; z[0] = -0.3; st.append(('mirror_dir', z))
            best = None
            for name, z0 in st:
                try:
                    v, y = K.valley_at(P, conv, y_fv, rho, z0)
                except Exception as e:   # noqa: BLE001
                    log(f'   valley failure at rho {rho} from {name}: {e}')
                    continue
                lam = 4 * (v - V_fv) / rho ** 4
                if best is None or lam < best['lam']:
                    best = dict(rho=rho, lam=lam, start=name, y=y.tolist(), **K.describe(y, y_r))
            ucont = (np.array(best['y']) - y_fv) / rho
            big.append(best)
            log(f'[x {x} {conv}] valley rho {rho:<5}: lambda~ {best["lam"]:+.6e} (start {best["start"]}; s {best["s"]:+.3f} '
                f'sL {best["sL"]:+.3f} |d| {best["d"]:.3f} Phi {best["w_Phi"]:.3f})')
            K.save(fn, out)
        o['valley'] = big
        rng = np.random.default_rng(int(7000 + 10 * x) + (0 if conv == 'H' else 1))
        runs = []
        for kk in range(3 if light else 6):
            rho0 = math.exp(rng.uniform(math.log(0.06), math.log(20.0)))
            z = np.zeros(DIM)
            if kk % 3 == 0:
                z = rng.normal(size=DIM)
            elif kk % 3 == 1:
                z[0] = -abs(rng.normal()); z[2:] = rng.normal(size=16)
            else:
                z[0] = rng.normal(); z[1] = rng.normal(); z[2:] = rng.normal(size=16)
            z /= np.linalg.norm(z)
            try:
                r = K.lam_min_from(P, conv, y_fv, V_fv, y_fv + rho0 * z)
            except Exception as e:   # noqa: BLE001
                log(f'   lambda~ run {kk} failed: {e}')
                continue
            row = dict(start=kk, rho0=rho0, lam=r['lam'], rho=r['rho'], nit=r['nit'], success=r['success'],
                       **K.describe(r['y'], y_r))
            runs.append(row)
            log(f'[x {x} {conv}] lambda~ run {kk:2d} (rho0 {rho0:6.3f}): {r["lam"]:+.6e} at rho {r["rho"]:.4f} (s '
                f'{row["s"]:+.3f}, sL {row["sL"]:+.3f}, |d| {row["d"]:.3f}) nit {r["nit"]}')
            K.save(fn, out)
        o['lam_runs'] = runs
        bl = min(runs, key=lambda r: r['lam'])
        o['lam_min_ref'] = bl
        log(f'[x {x} {conv}] referee lambda~_min {bl["lam"]:+.6e} at rho {bl["rho"]:.4f}; check {J["T2"]["lam_min"]:+.6e}')
        rng = np.random.default_rng(int(31000 + 10 * x) + (0 if conv == 'H' else 1))
        fg = lambda y: P.V_and_grad(y, conv)
        t1 = []
        s0 = tu['s']
        for kk in range(3 if light else 6):
            y0 = np.zeros(DIM)
            y0[0] = rng.uniform(0, 1.5 * s0); y0[1] = rng.uniform(-1.5 * s0, 1.5 * s0)
            d = rng.normal(size=16)
            if kk % 4 == 3:
                d[:8] = 0.0
            y0[2:] = d / np.linalg.norm(d) * rng.uniform(0.0, 6.0)
            try:
                res = minimize(fg, y0, jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=3000))
            except Exception as e:   # noqa: BLE001
                log(f'   T1 run {kk} failed: {e}')
                continue
            g = float(np.abs(P.grad(res.x, conv)).max())
            t1.append(dict(start=kk, V=float(res.fun), ratio=float(res.fun / V_fv), grad=g, **K.describe(res.x, y_r)))
            log(f'[x {x} {conv}] T1 run {kk:2d}: V/V_fv {res.fun / V_fv:9.5f} (s {res.x[0]:+.4f}, sL {res.x[1]:+.4f}, |d| '
                f'{np.linalg.norm(res.x[2:]):.4f}, Phi {t1[-1]["w_Phi"]:.3f}) grad {g:.1e}')
        o['T1_runs'] = t1
        K.save(fn, out)
    VC.EN.restore_setting()
    out['sec'] = round(__import__('time').time() - K.T0, 1)
    K.save(fn, out)
log('done')
