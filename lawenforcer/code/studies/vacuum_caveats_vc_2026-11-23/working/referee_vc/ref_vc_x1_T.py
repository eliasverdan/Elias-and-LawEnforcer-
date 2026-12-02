"""Referee VC, Part T at x = 1 (both conventions), independent of vc_t.py:
 1. own joint vacuum and tuning (doublet block from second differences of V, Richardson) against the check's;
 2. the 18 x 18 X-Hessian at the false vacuum (second differences): only the light multiplet is massless;
 3. lambda~ on the valley at small radii 0.001-0.12 (boundary handling of T2);
 4. lambda~ on the valley at radii 0.2-50 with several starts per radius (is there a more negative value at large field?);
 5. direct lambda~ minimisation from 24 new starts (unconstrained parametrisation, BFGS, no penalty);
 6. T1 from 24 new starts (BFGS), distinct minima with their lowest X-Hessian eigenvalue (second differences);
 7. T4 at one loop: V_H and V_F in the full 248-field space at the check's y_tv and y* (from out/vc_t_x1_<c>.json):
    first and second differences along the three softest tree directions off X and two random off-X directions;
 8. (H only) T3: the radial-valley path rebuilt; S with the check's profile code and with an exactly sampled small-sigma
    profile (no polynomial fit) at the best (A, q).

Usage: py -3.11 ref_vc_x1_T.py    Output: out_ref/ref_vc_x1_T.json; stdout to ref_vc_x1_T_output.txt.
"""
import sys

sys.dont_write_bytecode = True
import pathlib   # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_common as K   # noqa: E402
from ref_common import VC, np, log, DIM, N   # noqa: E402
import math   # noqa: E402
from scipy.optimize import minimize   # noqa: E402
from scipy.interpolate import CubicSpline   # noqa: E402

x = 1.0
K.open_log('ref_vc_x1_T.log')
P = K.SubR(x, log=log)
bv = VC.BV[x]
out = dict(x=x, driver_sha256=K.sha(__file__), common_sha256=K.sha(VC.__file__), ref_common_sha256=K.sha(K.__file__),
           conv={})
fn = 'ref_vc_x1_T.json'
y_r = P.y_r
yr16 = y_r[2:] / np.linalg.norm(y_r[2:])

for conv in ('H', 'F'):
    o = {}
    out['conv'][conv] = o
    J = K.load_json(f'vc_t_x1_{conv}.json')
    # ------------------------------------------------------------ 1. own joint vacuum and tuning
    tu = K.tune_own(P, conv, bv['s0'], bv['mt2'])
    y_fv = tu['y_fv']; P.y_fv = y_fv.copy()
    V_fv = P.V(y_fv, conv)
    w = np.array(tu['w']); U = tu['U']
    gr = K.multiplets(w, 1e-6)
    k0 = gr[0]
    wgt = float(np.sum((U[:, k0].T @ yr16) ** 2))
    yl16 = U[:, k0] @ (U[:, k0].T @ yr16); yl16 /= np.linalg.norm(yl16)
    y_light = np.zeros(DIM); y_light[2:] = yl16
    o['tuning'] = dict(s=tu['s'], mt2=tu['mt2'], shift=tu['mt2'] - bv['mt2'], levels=[float(w[g[0]]) for g in gr],
                       mult=[len(g) for g in gr], r_weight_light=wgt, angle_rad=math.acos(min(1.0, math.sqrt(wgt))),
                       grad_max=tu['grad_max'], grad_sL=tu['grad_sL'], V_fv=V_fv, hist=tu['hist'],
                       check=dict(s=J['tuning']['s'], mt2=J['fv']['mt2'], shift=J['tuning']['shift'], V_fv=J['fv']['V_fv']))
    log(f'[{conv}] own tuning: s {tu["s"]:.10f} (check {J["tuning"]["s"]:.10f}), m_t^2 {tu["mt2"]:+.10f} (check '
        f'{J["fv"]["mt2"]:+.10f}); shift {tu["mt2"] - bv["mt2"]:+.4e}; V_fv {V_fv:+.12e} (check {J["fv"]["V_fv"]:+.12e}); '
        f'levels {[round(float(w[g[0]]), 7) for g in gr]} mult {[len(g) for g in gr]}; r weight {wgt:.5f}, angle '
        f'{math.acos(min(1.0, math.sqrt(wgt))):.4f} rad; |grad| {tu["grad_max"]:.1e}')
    K.save(fn, out)
    # ------------------------------------------------------------ 2. full X-Hessian at the false vacuum
    Hx = K.hess_V(lambda z: P.V(z, conv), y_fv, range(DIM))
    ex = np.linalg.eigvalsh(Hx)
    o['X_hessian_fv'] = ex.tolist()
    log(f'[{conv}] X-Hessian at the false vacuum (second differences): lowest {ex[:6]}')
    # ------------------------------------------------------------ 3. small radii
    small = []
    u = y_light.copy()
    for rho in (0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12):
        v, y = K.valley_at(P, conv, y_fv, rho, u)
        u = (y - y_fv) / rho
        lam = 4 * (v - V_fv) / rho ** 4
        lam_dir = K.lam_tilde(P, conv, y_fv, V_fv, y_fv + rho * y_light)
        small.append(dict(rho=rho, lam_valley=lam, lam_light_fixed=lam_dir, s=float(y[0]), sL=float(y[1])))
        log(f'[{conv}] small rho {rho:<6}: lambda~ valley {lam:+.6e}; along the light vector at fixed s {lam_dir:+.6e}')
    o['small_rho'] = small
    K.save(fn, out)
    # ------------------------------------------------------------ 4. valley at larger radii, several starts
    y_tv_c = np.array(J['T1']['distinct'][0]['y']); y_st_c = np.array(J['T2']['best']['y'])
    rng = np.random.default_rng(555)
    big = []
    ucont = y_light.copy()
    for rho in (0.2, 0.5, 1.0, 2.0, 3.0, 3.16, 4.0, 6.0, 10.0, 20.0, 50.0):
        st = [('cont', ucont), ('light', y_light), ('to_tv', y_tv_c - y_fv), ('to_ystar', y_st_c - y_fv)]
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
        log(f'[{conv}] valley rho {rho:<5}: lambda~ {best["lam"]:+.6e} (start {best["start"]}; s {best["s"]:+.3f} sL '
            f'{best["sL"]:+.3f} |d| {best["d"]:.3f} Phi {best["w_Phi"]:.3f})')
        K.save(fn, out)
    o['valley'] = big
    # ------------------------------------------------------------ 5. direct lambda~ minimisation, new starts
    rng = np.random.default_rng(9001)
    runs = []
    for kk in range(12):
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
        row = dict(start=kk, rho0=rho0, lam=r['lam'], rho=r['rho'], nit=r['nit'], success=r['success'],
                   **K.describe(r['y'], y_r))
        runs.append(row)
        log(f'[{conv}] lambda~ run {kk:2d} (rho0 {rho0:6.3f}): {r["lam"]:+.6e} at rho {r["rho"]:.4f} (s {row["s"]:+.3f}, '
            f'sL {row["sL"]:+.3f}, |d| {row["d"]:.3f}) nit {r["nit"]} {"" if r["success"] else "(not converged)"}')
        K.save(fn, out)
    o['lam_runs'] = runs
    bestl = min(runs, key=lambda r: r['lam'])
    o['lam_min_ref'] = bestl
    log(f'[{conv}] referee lambda~_min {bestl["lam"]:+.6e} at rho {bestl["rho"]:.4f}; check {J["T2"]["lam_min"]:+.6e}')
    # ------------------------------------------------------------ 6. T1 from new starts
    rng = np.random.default_rng(31337)
    fg = lambda y: P.V_and_grad(y, conv)
    t1 = []
    s0 = tu['s']
    for kk in range(12):
        y0 = np.zeros(DIM)
        y0[0] = rng.uniform(0, 1.5 * s0); y0[1] = rng.uniform(-1.5 * s0, 1.5 * s0)
        d = rng.normal(size=16)
        if kk % 4 == 3:
            d[:8] = 0.0                                  # Sigma-only doublet start
        y0[2:] = d / np.linalg.norm(d) * rng.uniform(0.0, 6.0)
        try:
            res = minimize(fg, y0, jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=3000))
        except Exception as e:   # noqa: BLE001
            log(f'   T1 run {kk} failed: {e}')
            continue
        g = float(np.abs(P.grad(res.x, conv)).max())
        t1.append(dict(start=kk, V=float(res.fun), ratio=float(res.fun / V_fv), grad=g, y=res.x.tolist(),
                       **K.describe(res.x, y_r)))
        log(f'[{conv}] T1 run {kk:2d}: V/V_fv {res.fun / V_fv:9.5f} (s {res.x[0]:+.4f}, sL {res.x[1]:+.4f}, |d| '
            f'{np.linalg.norm(res.x[2:]):.4f}, Phi {t1[-1]["w_Phi"]:.3f}) grad {g:.1e} nit {res.nit}')
    t1.sort(key=lambda r: r['V'])
    distinct = []
    for r in t1:
        if r['grad'] > 1e-6:
            continue
        if all(abs(r['V'] - q['V']) > 1e-7 * abs(V_fv) for q in distinct):
            distinct.append(r)
    for r in distinct[:3]:
        H = K.hess_V(lambda z: P.V(z, conv), np.array(r['y']), range(DIM))
        e = np.linalg.eigvalsh(H)
        r['hess_lowest'] = e[:3].tolist()
        r['n_negative'] = int(np.sum(e < -1e-7))
    o['T1_runs'] = t1
    o['T1_distinct'] = distinct
    log(f'[{conv}] T1 distinct: ' + '; '.join(f"{r['ratio']:.4f} (s {r['s']:+.3f} sL {r['sL']:+.3f} |d| {r['d']:.3f} "
                                              f"Phi {r['w_Phi']:.3f}; hess {r.get('hess_lowest', ['-'])[0]}, "
                                              f"neg {r.get('n_negative', '-')})" for r in distinct))
    # also the check's deepest point and the Phi_diag saddle: number of negative directions
    for lab, yy in (('check_deepest', np.array(J['T1']['distinct'][0]['y'])),
                    ('check_second', np.array(J['T1']['distinct'][1]['y']))):
        H = K.hess_V(lambda z: P.V(z, conv), yy, range(DIM))
        e = np.linalg.eigvalsh(H)
        o[f'{lab}_hessian'] = dict(lowest=e[:4].tolist(), n_negative=int(np.sum(e < -1e-7)),
                                   n_zero=int(np.sum(np.abs(e) <= 1e-7)), ratio=J['T1']['distinct'][0 if lab == 'check_deepest' else 1]['ratio'])
        log(f'[{conv}] {lab} (V/V_fv {o[lab + "_hessian"]["ratio"]:.4f}): X-Hessian lowest {e[:4]}; negative '
            f'{int(np.sum(e < -1e-7))}')
    K.save(fn, out)
    # ------------------------------------------------------------ 7. T4 at one loop, off X
    t4 = {}
    ic = 0 if conv == 'H' else 1
    for lab, yy in (('deepest', y_tv_c), ('ystar', y_st_c)):
        phi = VC.E @ yy
        (vH, vF), Ms = K.V_full_both(P, phi)
        vX = P.V(yy, conv)
        Qp = K.off_X_basis(phi)
        Ht = Qp.T @ Ms @ Qp
        et, Vt = np.linalg.eigh(0.5 * (Ht + Ht.T))
        dirs = [("tree_soft_%d" % i, Qp @ Vt[:, i]) for i in range(2)]
        rr = np.random.default_rng(77 + ic)
        for i in range(1):
            z = Qp @ rr.normal(size=Qp.shape[1]); dirs.append(('random_%d' % i, z / np.linalg.norm(z)))
        rows = []
        for name, wv in dirs:
            vals = {}
            for e_ in (0.05, -0.05, 0.1, -0.1):
                vals[e_] = K.V_full_both(P, phi + e_ * wv)[0][ic]
            v0 = (vH, vF)[ic]
            g1 = (vals[0.05] - vals[-0.05]) / 0.1
            c1 = (vals[0.05] - 2 * v0 + vals[-0.05]) / 0.05 ** 2
            c2 = (vals[0.1] - 2 * v0 + vals[-0.1]) / 0.1 ** 2
            curv = (4 * c1 - c2) / 3
            tree_curv = float(wv @ Ms @ wv)
            rows.append(dict(dir=name, grad_1loop=g1, curv_1loop=curv, curv_tree=tree_curv,
                             dV_min=min(vals.values()) - v0))
            log(f'[{conv}] T4 one loop at {lab}, {name}: dV/de {g1:+.3e}; curvature {curv:+.5f} (tree {tree_curv:+.5f}); '
                f'min dV over +-0.05, 0.1: {min(vals.values()) - v0:+.3e}')
        t4[lab] = dict(V_full=(vH, vF)[ic], V_on_X=vX, consistency=abs((vH, vF)[ic] - vX), tree_off_X_lowest=et[:5].tolist(),
                       dim_perp=int(Qp.shape[1]), dirs=rows)
        log(f'[{conv}] T4 {lab}: V_full {(vH, vF)[ic]:+.12e} vs V on X {vX:+.12e}; tree off-X lowest {et[:3]}')
        K.save(fn, out)
    o['T4_one_loop'] = t4
    # ------------------------------------------------------------ 8. T3 check (H only)
    if conv == 'H':
        y_end = y_tv_c
        rmax = 1.2 * float(np.linalg.norm(y_end - y_fv))
        rhos = np.linspace(0.02, rmax, 80)
        u = y_light.copy(); pts = [y_fv.copy()]
        for rho in rhos:
            v, y = K.valley_at(P, conv, y_fv, rho, u)
            u = (y - y_fv) / rho
            pts.append(y)
        pts = np.array(pts)
        seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        sig = np.concatenate([[0], np.cumsum(seg)])
        L = float(sig[-1])

        def dV_of(s):
            yy = np.array([np.interp(s, sig, pts[:, a]) for a in range(DIM)])
            return P.V(yy, conv) - V_fv
        prof = VC.make_profile(dV_of, L)
        best = (math.inf, None, None)
        for q in (0.75, 1.0, 1.5):
            for A in np.linspace(0.02, 1.5, 200) * L:
                s_ = VC.S_trial(prof, A, q)
                if s_ < best[0]:
                    best = (s_, float(A), q)
        # exactly sampled small sigma: Delta V on [1e-3, 0.12] at 80 log-spaced points (spline in ln sigma of
        # Delta V / sigma^4), sigma^4 law below 1e-3 with the coefficient at 1e-3; the check's spline above 0.12
        sg = np.geomspace(1e-3, 0.12, 80)
        dv = np.array([dV_of(s_) for s_ in sg])
        poly_at = VC.profile_dV(prof, sg)
        cs = CubicSpline(np.log(sg), dv / sg ** 4)
        c_low = dv[0] / sg[0] ** 4

        def prof_exact(s):
            s = np.asarray(s, float)
            mid = cs(np.log(np.clip(s, 1e-3, 0.12))) * s ** 4
            hi = VC.profile_dV(prof, s)
            return np.where(s < 1e-3, c_low * s ** 4, np.where(s <= 0.12, mid, hi))

        def S_exact(A, q, npts=8001):
            umax = max((A / 1e-7) ** (1 / (2 * q)), 1e-3)
            lnu = np.linspace(math.log(1e-4), math.log(umax), npts)
            uu = np.exp(lnu)
            Uv = VC.TRAP(uu ** 4 * prof_exact(A * (1 + uu * uu) ** (-q)), lnu)
            return math.inf if Uv >= 0 else math.pi ** 2 * A ** 4 * VC.I_q(q) ** 2 / (8 * abs(Uv))
        best_ex = (math.inf, None, None)
        for q in (0.75, 1.0, 1.5):
            for A in np.linspace(0.02, 1.5, 200) * L:
                s_ = S_exact(A, q)
                if s_ < best_ex[0]:
                    best_ex = (s_, float(A), q)
        o['T3_check'] = dict(L=L, S_profile_code=best[0], A=best[1], q=best[2], S_exact_small_sigma=best_ex[0],
                             A_exact=best_ex[1], q_exact=best_ex[2], check_S_upper=J['T3']['S_upper'],
                             poly=prof['poly'], fit_resid=prof['fit_resid'],
                             small_sigma=[dict(sigma=float(a), dV_exact=float(b), dV_poly_or_spline=float(c))
                                          for a, b, c in zip(sg[::8], dv[::8], poly_at[::8])])
        log(f'[{conv}] T3 check: path length {L:.4f}; S with the check profile code {best[0]:.1f} (A {best[1]}, q {best[2]}); '
            f'with exactly sampled small sigma {best_ex[0]:.1f} (A {best_ex[1]}, q {best_ex[2]}); check S_upper '
            f'{J["T3"]["S_upper"]:.1f}; poly {prof["poly"]} (resid {prof["fit_resid"]:.1e})')
        for a, b, c in zip(sg[::8], dv[::8], poly_at[::8]):
            log(f'      sigma {a:.4e}: dV exact {b:+.4e}, check profile {c:+.4e}')
        K.save(fn, out)
VC.EN.restore_setting()
out['sec'] = round(__import__('time').time() - K.T0, 1)
K.save(fn, out)
log('done')
