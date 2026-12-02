"""Check VC, Part T (PROTOCOL_VC s.2) at one scale x and one convention (H or F):
 T1  the local minima of V on X from the frozen start set; the deepest point y_tv and its depth ratio V(y_tv)/V_fv;
 T2  the envelope lower bound: lambda~_min = min over y in X, |y - y_fv| >= 0.05, of 4 [V(y) - V_fv] / |y - y_fv|^4,
     and S_lower = 8 pi^2 / (3 |lambda~_min|);
 T3  the upper bound S_upper: trial configurations phi(r) = path(A f_q(r/R)) along three paths (straight to y_tv;
     through the T2 minimiser y*; the radial valley), q in {0.75, 1, 1.5}, 200 amplitudes;
 T4  (x = 1, H only) the tree-level cross-check off X at y_tv and y*.

EXPECTED OUTCOME (written before the first run; PROTOCOL_VC s.5): the deepest point at s ~ 0 with doublets on, deeper
than the record's 2.30 x D5 (Q2, 65 %); lambda~_min in [-0.03, -0.008] and S_lower > 1000 at x = 1, H (Q3); S_upper
below 2636 (Q5); every S_lower above 1.25 S_crit = 639 (Q4: SAFE 85 %).

RUN 1 (vc_t_x<x>_<conv>_run1_output.txt, out/vc_t_x<x>_<conv>_run1.json): superseded (DEVIATIONS_VC D6: the false vacuum
 was not stationary after the re-tuning); x = 1 F and x = 2 F finished, the other four were stopped.
RUN 2 (vc_t_x<x>_<conv>_run2_output.txt, out/vc_t_x<x>_<conv>.json), joint vacuum and tuning (D6):
   x    conv  m_t^2 shift  deepest V/V_fv (where)        lambda~_min (rho)    S_lower  S_upper
   0.5  H     +2.23e-3     5.014 Phi-only s = 0 [*]       -0.01786 (0.078)     1473     2362
   0.5  F     +2.55e-3     4.558 Phi-only s = 0           -0.01567 (1.07)      1680     3178
   1    H     +1.51e-3     3.791 Phi-only s = 0           -0.01083 (3.16)      2430     3244
   1    F     +1.73e-3     3.527 Phi-only s = 0           -0.01034 (3.15)      2546     3526
   2    H     +1.86e-2     2.589 Phi-only s = 0           -0.00663 (4.11)      3971     16072
   2    F     +1.84e-2     2.412 Phi-only s = 0           -0.00608 (4.18)      4327     66638
 [*] at x = 0.5, H the 'mirror' start runs to s_L = 7.72 (V/V_fv 22.8): the heavy-only projections are built at D5,
     so V_H is not parity-symmetric far from it (in F the mirror equals D5, C4); that point is the T1 'deepest' there.
 T4 (x = 1, H): at y_tv and y* the tree gradient off X is 1e-11 / 5e-13 and the tree Hessian off X is positive (lowest
 0.70 / 0.37): both are stationary and stable in all 248 directions at tree level.

Usage: py -3.11 vc_t.py <x> <H|F>    Output: out/vc_t_x<x>_<conv>.json; stdout to vc_t_x<x>_<conv>_run<N>_output.txt.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np   # noqa: E402
from scipy.optimize import minimize   # noqa: E402
from scipy.special import gamma as Gam   # noqa: E402

x = float(sys.argv[1]); conv = sys.argv[2]
assert conv in ('H', 'F')
t0 = time.time()
import vc_common as VC   # noqa: E402

out = dict(x=x, conv=conv, setup_sec=VC.SETUP_SEC, S_crit=VC.S_CRIT, driver_sha256=VC.file_sha(__file__),
           common_sha256=VC.file_sha(VC.__file__))
fn = VC.OUT / f'vc_t_x{x:g}_{conv}.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    out['sec'] = round(time.time() - t0, 1)
    fn.write_text(json.dumps(VC.clean(out), indent=1), encoding='utf-8')


P = VC.Sub(x, log=log)
DIM = VC.DIM
out['tuning'] = P.retune_joint(conv)                # DEVIATIONS_VC D2, D6: vacuum and tuning found together
y_fv = P.y_fv
tu = out['tuning']
log(f'joint vacuum and tuning on X ({conv}): s {tu["s"]:.8f} (BV {tu["s_bv"]:.8f}), m_t^2 {P.mt2:+.10f} (shift '
    f'{tu["shift"]:+.3e}); residual {tu["residual"]:+.1e}, next level {tu["next"]:+.4e}; |grad| {tu["grad"]:.1e}; '
    f'r(x) weight in the light multiplet (x{tu["multiplicity"]}) {tu["r_weight_lowest"]:.5f}; {tu["iterations"]} '
    f'iterations')
V_fv = P.V(y_fv, conv)
out['fv'] = dict(s0=P.s0, mt2=P.mt2, V_fv=V_fv, grad_fv=float(np.abs(P.grad(y_fv, conv)).max()))
log(f'D5 vacuum: s0 {P.s0:.8f}, V_fv {V_fv:+.10e}; |grad| {out["fv"]["grad_fv"]:.1e}')
fg = lambda y: P.V_and_grad(y, conv)


def describe(y):
    d = y[2:]
    nd = float(np.linalg.norm(d))
    return dict(s=float(y[0]), sL=float(y[1]), d_norm=nd, w_Phi=float(np.sum(d[:8] ** 2)) / max(nd * nd, 1e-300),
                w_Sigma=float(np.sum(d[8:] ** 2)) / max(nd * nd, 1e-300),
                overlap_r=float(abs(d @ P.y_r[2:])) / max(nd, 1e-300))


def hess_eigs(y, h=1e-4):
    H = np.zeros((DIM, DIM))
    for a in range(DIM):
        e = np.zeros(DIM); e[a] = h
        H[:, a] = (P.grad(y + e, conv) - P.grad(y - e, conv)) / (2 * h)
    return np.linalg.eigvalsh(0.5 * (H + H.T))


# ---------------------------------------------------------------- T1: minima
Lh = P.V0(P.y_r) - 0.5 * P.mt2
h_dp = math.sqrt(-P.mt2 / (4 * Lh))
starts = [('record_doublet_point', h_dp * P.y_r)]
for name in ('Phi_diag', 'Phi_up', 'Phi_dn', 'D5_R+Phi_up', 'D5_R+Phi_dn'):
    v = VC.coords(VC.unit(VC.S.sp[name]))
    d = v[2:]
    if np.linalg.norm(d) < 1e-9:
        continue
    u = np.zeros(DIM); u[2:] = d / np.linalg.norm(d)
    Q = P.V0(u) - 0.5 * P.mt2
    if Q <= 0:
        continue
    a = math.sqrt(-P.mt2 / (4 * Q))
    starts.append((f'{name}_s0', a * u))
    y = 0.5 * a * u; y[0] = 0.5 * P.s0
    starts.append((f'{name}_half', y))
rng = np.random.default_rng(20261123)
for k in range(30):
    y = np.zeros(DIM); y[0] = rng.uniform(0, P.s0); y[1] = rng.uniform(0, 0.3 * P.s0)
    d = rng.normal(size=16); y[2:] = d / np.linalg.norm(d) * rng.uniform(0.3, 1.5) * h_dp
    starts.append((f'random_{k}', y))
starts += [('D5', y_fv.copy()), ('mirror', P.y_mirror.copy())]
out['T1'] = dict(Lh_along_r=Lh, h_dp_record=h_dp, record_ratio_tree=(P.mt2 ** 2 / (16 * Lh)) / abs(V_fv), runs=[])
log(f'T1: {len(starts)} starts; record doublet point along r(x): h {h_dp:.6f}, tree depth ratio '
    f'{out["T1"]["record_ratio_tree"]:.4f}')
mins = []
for name, y0 in starts:
    res = minimize(fg, y0, jac=True, method='L-BFGS-B', options=dict(maxiter=600, gtol=1e-11, ftol=1e-15))
    g = float(np.abs(P.grad(res.x, conv)).max())
    row = dict(start=name, V=float(res.fun), ratio=float(res.fun / V_fv), grad=g, nit=int(res.nit), y=res.x.tolist(),
               **describe(res.x))
    out['T1']['runs'].append(row)
    mins.append(row)
    log(f'  {name:<22} V {res.fun:+.10e} (V/V_fv {res.fun / V_fv:7.4f}) s {res.x[0]:+.4f} sL {res.x[1]:+.4f} '
        f'|d| {row["d_norm"]:.4f} Phi {row["w_Phi"]:.3f} r-overlap {row["overlap_r"]:.3f} grad {g:.1e} nit {res.nit}')
    save()
mins.sort(key=lambda r: r['V'])
distinct = []
for r in mins:
    if r['grad'] > 1e-6:
        continue
    if all(abs(r['V'] - q['V']) > 1e-8 * abs(V_fv) for q in distinct):
        distinct.append(r)
for r in distinct:
    r['hess_min'] = float(hess_eigs(np.array(r['y']))[0])
out['T1']['distinct'] = [{k: v for k, v in r.items()} for r in distinct]
tv = distinct[0]
y_tv = np.array(tv['y'])
out['T1']['deepest'] = dict(V=tv['V'], ratio=tv['ratio'], start=tv['start'], hess_min=tv['hess_min'], **describe(y_tv))
log(f'T1 distinct minima: ' + '; '.join(f"{r['ratio']:.4f} ({r['start']}, hess {r['hess_min']:+.1e})" for r in distinct))
log(f'T1 deepest: V/V_fv {tv["ratio"]:.6f} at s {y_tv[0]:+.5f}, sL {y_tv[1]:+.5f}, |d| {tv["d_norm"]:.5f}')
save()

# ---------------------------------------------------------------- T2: envelope lower bound
RHO_MIN = 0.05


def ratio_and_grad(y):
    z = y - y_fv; rho = float(np.linalg.norm(z))
    v, g = fg(y)
    dv = v - V_fv
    f = 4 * dv / rho ** 4
    gf = 4 * g / rho ** 4 - 16 * dv * z / rho ** 6
    if rho < RHO_MIN:
        pen = 1e4 * (RHO_MIN - rho) ** 2
        f += pen; gf += -2e4 * (RHO_MIN - rho) * z / rho
    return f, gf


starts2 = [(f'light_{rho:g}', y_fv + rho * P.y_light) for rho in (0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2)]
for r in distinct:
    ym = np.array(r['y'])
    if np.linalg.norm(ym - y_fv) < 1e-3 or np.linalg.norm(ym - P.y_mirror) < 1e-3:
        continue
    for t in (0.25, 0.5, 0.75, 1.0):
        starts2.append((f"to_{r['start']}_{t:g}", y_fv + t * (ym - y_fv)))
rng = np.random.default_rng(20261124)
for k in range(40):
    u = rng.normal(size=DIM); u /= np.linalg.norm(u)
    starts2.append((f'random_{k}', y_fv + rng.uniform(RHO_MIN, 6.0) * u))
out['T2'] = dict(rho_min=RHO_MIN, runs=[])
best = None
for name, y0 in starts2:
    res = minimize(ratio_and_grad, y0, jac=True, method='L-BFGS-B', options=dict(maxiter=800, gtol=1e-12, ftol=1e-15))
    rho = float(np.linalg.norm(res.x - y_fv))
    lam_pt = 4 * (P.V(res.x, conv) - V_fv) / rho ** 4      # lambda~ at the end point, without the penalty
    row = dict(start=name, lam=float(lam_pt), objective=float(res.fun), rho=rho, nit=int(res.nit), y=res.x.tolist(),
               **describe(res.x))
    out['T2']['runs'].append(row)
    if best is None or row['lam'] < best['lam']:
        best = row
    log(f'  {name:<28} lambda~ {lam_pt:+.6e} at rho {rho:.4f} (s {res.x[0]:+.4f}, |d| {row["d_norm"]:.4f}, '
        f'r-overlap {row["overlap_r"]:.3f}) nit {res.nit}')
    save()
y_star = np.array(best['y'])
lam_min = best['lam']
boundary = []
if best['rho'] <= 1.05 * RHO_MIN:
    u = (y_star - y_fv) / np.linalg.norm(y_star - y_fv)
    for rho in (0.02, 0.01):
        v = P.V(y_fv + rho * u, conv)
        boundary.append(dict(rho=rho, lam=4 * (v - V_fv) / rho ** 4))
    lam_min = min([lam_min] + [b['lam'] for b in boundary])
S_lower = 8 * math.pi ** 2 / (3 * abs(lam_min)) if lam_min < 0 else math.inf
out['T2'].update(best=best, boundary=boundary, lam_min=lam_min, S_lower=S_lower)
log(f'T2: lambda~_min {lam_min:+.6e} (at rho {best["rho"]:.4f}, start {best["start"]}); S_lower {S_lower:.1f} '
    f'(S_crit {VC.S_CRIT:.1f})')
save()


# ---------------------------------------------------------------- T3: upper bound (numerics per DEVIATIONS_VC D4)
def path_profile(points):
    seg = np.linalg.norm(np.diff(points, axis=0), axis=1)
    sig = np.concatenate([[0], np.cumsum(seg)])
    L = float(sig[-1])

    def dV_of(s):
        y = np.array([np.interp(s, sig, points[:, a]) for a in range(DIM)])
        return P.V(y, conv) - V_fv
    return VC.make_profile(dV_of, L)


S_trial = VC.S_trial


def radial_valley(y_end, nrad=80):
    rmax = 1.2 * float(np.linalg.norm(y_end - y_fv))
    rhos = np.linspace(0.02, rmax, nrad)
    u = P.y_light.copy()
    pts = [y_fv.copy()]; vals = []
    for rho in rhos:
        def fz(z):
            nz = np.linalg.norm(z); uh = z / nz
            v, g = fg(y_fv + rho * uh)
            return v, rho * (g - uh * (uh @ g)) / nz
        res = minimize(fz, u, jac=True, method='L-BFGS-B', options=dict(maxiter=400, gtol=1e-12, ftol=1e-15))
        u = res.x / np.linalg.norm(res.x)
        pts.append(y_fv + rho * u); vals.append(float(res.fun - V_fv))
    return np.array(pts), rhos, vals


y_end = y_tv if np.linalg.norm(y_tv - y_fv) > 1e-3 else y_fv + h_dp * P.y_light   # guard: no deeper point found
paths = {'straight_tv': np.array([y_fv, y_end]), 'via_ystar': np.array([y_fv, y_star, y_end])}
vpts, vrhos, vvals = radial_valley(y_end)
paths['radial_valley'] = vpts
out['T3'] = dict(radial_valley=dict(rho=vrhos.tolist(), dV=vvals, lam_env=[4 * v / r ** 4 for v, r in zip(vvals, vrhos)]),
                 paths={})
log(f'T3: radial valley built ({len(vrhos)} radii up to {vrhos[-1]:.3f}); min 4 dV/rho^4 along it '
    f'{min(4 * v / r ** 4 for v, r in zip(vvals, vrhos)):+.6e}')
S_upper = math.inf
for pname, pts in paths.items():
    prof = path_profile(pts)
    best_p = (math.inf, None, None)
    for q in (0.75, 1.0, 1.5):
        for A in np.linspace(0.02, 1.5, 200) * prof['L']:
            s = S_trial(prof, A, q)
            if s < best_p[0]:
                best_p = (s, float(A), q)
    out['T3']['paths'][pname] = dict(L=prof['L'], S=best_p[0], A=best_p[1], q=best_p[2], dV_min=prof['dV_min'],
                                     poly=prof['poly'], fit_resid=prof['fit_resid'])
    S_upper = min(S_upper, best_p[0])
    log(f'  path {pname:<14} length {prof["L"]:.4f}: S {best_p[0]:.1f} at A {best_p[1]} (q {best_p[2]}); '
        f'min dV {prof["dV_min"]:+.4e}; small-sigma fit {prof["poly"]} (residual {prof["fit_resid"]:.1e})')
    save()
out['T3']['S_upper'] = S_upper
log(f'T3: S_upper {S_upper:.1f}')
save()

# ---------------------------------------------------------------- T4: off X (tree level), x = 1, H only
if abs(x - 1.0) < 1e-12 and conv == 'H':
    out['T4'] = {}
    for label, y in (('deepest', y_tv), ('ystar', y_star)):
        phi = VC.E @ y
        gfull = P.c @ np.array(VC.B.grad(phi)) + P.mt2 * VC.PDN * phi
        Hfull = np.tensordot(P.c, np.array(VC.B.hess(phi)), axes=1) + np.diag(P.mt2 * VC.PDN)
        gold = np.array([VC.C.t[a] @ phi for a in range(VC.C.t.shape[0])]).T
        L_ = np.concatenate([VC.E, gold], axis=1)
        UL, sL, _ = np.linalg.svd(L_, full_matrices=False)
        UL = UL[:, sL > 1e-9 * sL.max()]
        w, V_ = np.linalg.eigh(np.eye(VC.N) - UL @ UL.T)
        Qp = V_[:, w > 0.5]
        gp = Qp.T @ gfull; Hp = Qp.T @ Hfull @ Qp
        wh = np.linalg.eigvalsh(0.5 * (Hp + Hp.T))
        dV = float(-0.5 * gp @ np.linalg.solve(Hp, gp)) if wh[0] > 0 else None
        out['T4'][label] = dict(dim_perp=int(Qp.shape[1]), grad_perp=float(np.linalg.norm(gp)),
                                grad_in_X=float(np.linalg.norm(VC.E.T @ gfull)), hess_perp_min=float(wh[0]),
                                hess_perp_next=float(wh[1]), dV_second_order=dV)
        log(f'T4 {label}: off-X dimension {Qp.shape[1]}; tree |grad_perp| {np.linalg.norm(gp):.3e}; tree Hessian off X: '
            f'lowest {wh[0]:+.4e}, next {wh[1]:+.4e}; second-order gain {dV}')
    save()
VC.EN.restore_setting()
log('done')
save()
