"""Referee VC, Part T at x = 1, convention F only (the F pass of ref_vc_x1_T.py, lighter; run after that script's H
pass): own joint vacuum and tuning; lambda~ on the valley at radii 0.002-50 with several starts; direct lambda~
minimisation from 6 new starts; T1 from 6 new starts; T4 at one loop (V_F in the full 248-field space) at the check's
F deepest point and F y*, along the two softest tree directions off X and one random off-X direction.

Usage: py -3.11 ref_vc_x1_F.py    Output: out_ref/ref_vc_x1_F.json; stdout to ref_vc_x1_F_output.txt.
"""
import sys

sys.dont_write_bytecode = True
import pathlib   # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_common as K   # noqa: E402
from ref_common import VC, np, log, DIM   # noqa: E402
import math   # noqa: E402
from scipy.optimize import minimize   # noqa: E402

x = 1.0; conv = 'F'
K.open_log('ref_vc_x1_F.log')
P = K.SubR(x, log=log)
bv = VC.BV[x]
y_r = P.y_r
yr16 = y_r[2:] / np.linalg.norm(y_r[2:])
o = dict(x=x, conv=conv, driver_sha256=K.sha(__file__), common_sha256=K.sha(VC.__file__),
         ref_common_sha256=K.sha(K.__file__))
fn = 'ref_vc_x1_F.json'
J = K.load_json('vc_t_x1_F.json')
# the check's F joint vacuum and tuning; the referee's own F tuning (ref_vc_x1_H_output.txt, second differences of V)
# reproduced it (s 2.9833755171, m_t^2 -0.2428280892), so it is reused here to save time
P.mt2 = J['fv']['mt2']
y_fv = np.zeros(DIM); y_fv[0] = J['tuning']['s']; y_fv[1] = J['tuning']['sL']; P.y_fv = y_fv.copy()
V_fv = P.V(y_fv, conv)
w, U = np.linalg.eigh(P.doublet_hessian(conv))
tu = dict(s=float(y_fv[0]), mt2=P.mt2, grad_max=float(np.abs(P.grad(y_fv, conv)).max()), hist=[])
gr = K.multiplets(w, 1e-6)
wgt = float(np.sum((U[:, gr[0]].T @ yr16) ** 2))
yl16 = U[:, gr[0]] @ (U[:, gr[0]].T @ yr16); yl16 /= np.linalg.norm(yl16)
y_light = np.zeros(DIM); y_light[2:] = yl16
o['tuning'] = dict(s=tu['s'], mt2=tu['mt2'], shift=tu['mt2'] - bv['mt2'], levels=[float(w[g[0]]) for g in gr],
                   mult=[len(g) for g in gr], r_weight_light=wgt, grad_max=tu['grad_max'], V_fv=V_fv, hist=tu['hist'],
                   check=dict(s=J['tuning']['s'], mt2=J['fv']['mt2'], V_fv=J['fv']['V_fv']))
log(f'[F] check tuning re-evaluated: s {tu["s"]:.10f}, m_t^2 {tu["mt2"]:+.10f}; V_fv {V_fv:+.12e} (check '
    f'{J["fv"]["V_fv"]:+.12e}); levels {[round(float(w[g[0]]), 9) for g in gr]} mult {[len(g) for g in gr]}; r weight '
    f'{wgt:.5f}, angle {math.acos(min(1.0, math.sqrt(wgt))):.4f} rad; |grad| {tu["grad_max"]:.1e}')
K.save(fn, o)
small = []
u = y_light.copy()
for rho in (0.005, 0.02, 0.1, 0.5, 1.0):
    v, y = K.valley_at(P, conv, y_fv, rho, u)
    u = (y - y_fv) / rho
    small.append(dict(rho=rho, lam=4 * (v - V_fv) / rho ** 4))
    log(f'[F] small rho {rho:<6}: lambda~ valley {4 * (v - V_fv) / rho ** 4:+.6e}')
o['small_rho'] = small
K.save(fn, o)
y_tv_c = np.array(J['T1']['distinct'][0]['y']); y_st_c = np.array(J['T2']['best']['y'])
rng = np.random.default_rng(556)
big = []
ucont = u.copy()
for rho in (3.15, 6.0, 10.0, 20.0, 50.0):
    st = [('cont', ucont), ('to_tv', y_tv_c - y_fv), ('to_ystar', y_st_c - y_fv)]
    z = np.zeros(DIM); z[0] = rng.normal(); z[1] = rng.normal(); z[2:] = rng.normal(size=16); st.append(('s_sL_d', z))
    if rho >= 4:
        z = np.zeros(DIM); z[10:] = rng.normal(size=8); st.append(('Sigma_only', z))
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
    log(f'[F] valley rho {rho:<5}: lambda~ {best["lam"]:+.6e} (start {best["start"]}; s {best["s"]:+.3f} sL '
        f'{best["sL"]:+.3f} |d| {best["d"]:.3f} Phi {best["w_Phi"]:.3f})')
    K.save(fn, o)
o['valley'] = big
rng = np.random.default_rng(9002)
runs = []
for kk in range(4):
    rho0 = math.exp(rng.uniform(math.log(0.06), math.log(30.0)))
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
    row = dict(start=kk, rho0=rho0, lam=r['lam'], rho=r['rho'], nit=r['nit'], success=r['success'], **K.describe(r['y'], y_r))
    runs.append(row)
    log(f'[F] lambda~ run {kk:2d} (rho0 {rho0:6.3f}): {r["lam"]:+.6e} at rho {r["rho"]:.4f} (s {row["s"]:+.3f}, sL '
        f'{row["sL"]:+.3f}, |d| {row["d"]:.3f}) nit {r["nit"]}')
    K.save(fn, o)
o['lam_runs'] = runs
bl = min(runs, key=lambda r: r['lam'])
o['lam_min_ref'] = bl
log(f'[F] referee lambda~_min {bl["lam"]:+.6e} at rho {bl["rho"]:.4f}; check {J["T2"]["lam_min"]:+.6e}')
rng = np.random.default_rng(31338)
fg = lambda y: P.V_and_grad(y, conv)
t1 = []
for kk in range(4):
    y0 = np.zeros(DIM)
    y0[0] = rng.uniform(0, 1.5 * tu['s']); y0[1] = rng.uniform(-1.5 * tu['s'], 1.5 * tu['s'])
    d = rng.normal(size=16)
    if kk % 3 == 2:
        d[:8] = 0.0
    y0[2:] = d / np.linalg.norm(d) * rng.uniform(0.0, 6.0)
    res = minimize(fg, y0, jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=3000))
    g = float(np.abs(P.grad(res.x, conv)).max())
    t1.append(dict(start=kk, V=float(res.fun), ratio=float(res.fun / V_fv), grad=g, **K.describe(res.x, y_r)))
    log(f'[F] T1 run {kk:2d}: V/V_fv {res.fun / V_fv:9.5f} (s {res.x[0]:+.4f}, sL {res.x[1]:+.4f}, |d| '
        f'{np.linalg.norm(res.x[2:]):.4f}, Phi {t1[-1]["w_Phi"]:.3f}) grad {g:.1e} nit {res.nit}')
o['T1_runs'] = t1
K.save(fn, o)
t4 = {}
for lab, yy in (('deepest', y_tv_c), ('ystar', y_st_c)):
    phi = VC.E @ yy
    (vH, vF), Ms = K.V_full_both(P, phi)
    vX = P.V(yy, conv)
    Qp = K.off_X_basis(phi)
    Ht = Qp.T @ Ms @ Qp
    et, Vt = np.linalg.eigh(0.5 * (Ht + Ht.T))
    dirs = [('tree_soft_%d' % i, Qp @ Vt[:, i]) for i in range(2)]
    zz = Qp @ np.random.default_rng(78).normal(size=Qp.shape[1]); dirs.append(('random_0', zz / np.linalg.norm(zz)))
    rows = []
    for name, wv in dirs:
        vals = {e_: K.V_full_both(P, phi + e_ * wv)[0][1] for e_ in (0.05, -0.05, 0.1, -0.1)}
        g1 = (vals[0.05] - vals[-0.05]) / 0.1
        c1 = (vals[0.05] - 2 * vF + vals[-0.05]) / 0.05 ** 2
        c2 = (vals[0.1] - 2 * vF + vals[-0.1]) / 0.1 ** 2
        curv = (4 * c1 - c2) / 3
        rows.append(dict(dir=name, grad_1loop=g1, curv_1loop=curv, curv_tree=float(wv @ Ms @ wv),
                         dV_min=min(vals.values()) - vF))
        log(f'[F] T4 one loop at {lab}, {name}: dV/de {g1:+.3e}; curvature {curv:+.5f} (tree {float(wv @ Ms @ wv):+.5f}); '
            f'min dV over +-0.05, 0.1: {min(vals.values()) - vF:+.3e}')
    t4[lab] = dict(V_full=vF, V_on_X=vX, consistency=abs(vF - vX), tree_off_X_lowest=et[:5].tolist(),
                   dim_perp=int(Qp.shape[1]), dirs=rows)
    log(f'[F] T4 {lab}: V_full {vF:+.12e} vs V on X {vX:+.12e}; tree off-X lowest {et[:3]}')
    K.save(fn, o)
o['T4_one_loop'] = t4
VC.EN.restore_setting()
o['sec'] = round(__import__('time').time() - K.T0, 1)
K.save(fn, o)
log('done')
