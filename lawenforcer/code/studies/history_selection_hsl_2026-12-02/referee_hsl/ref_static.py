"""Referee HSL, static checks at one x (usage: ref_static.py X [thermal] [line] [light]).
 - origin masses: energy second differences (no gradients) along e_odd, e_even, and the analytic one-loop formula
   m2_e = K64 f'(m_t^2) tr_D(d^2 Ms/de^2), f'(m^2) = m^2 (2 ln|m^2|/mu^2 - 2), Ms = mt2 P_D + sum y_a y_b G_ab;
 - the doublet block at the origin: analytic, and energy differences along its lowest eigenvector;
 - T_o (x = 1): own bisection on the lowest eigenvalue of the origin Hessian of VT (step 1e-3);
 - IFT's line point (x = 1): own 1-d minimisation on the diagonal, energy second difference along e_odd;
 - the light direction at D5: V(y_fv + a y_light) - V_fv, the valley minimum at fixed a, and a strict re-quench."""
from ref_common import *
from scipy.optimize import minimize, minimize_scalar, brentq

x = float(sys.argv[1]); opts = sys.argv[2:]
P, tun = setup(x)
out = dict(x=x, s=tun['s'], mt2=P.mt2)
VF = lambda y: P.V(y, 'F')
y_fv = P.y_fv.copy(); V_fv = VF(y_fv); s0 = float(y_fv[0]); out['V_fv'] = V_fv
D = VC.DOUB
L = math.log(abs(P.mt2) / x ** 2); fp = P.mt2 * (2 * L - 2)


def trD(Mn):
    return float(np.trace(Mn[np.ix_(D, D)]))


def d2Ms(e):
    return 2 * np.einsum('a,b,abij->ij', e, e, P.G, optimize=True)


# ---- origin, triplet plane
y0 = np.zeros(DIM)
for nm, e in (('odd', E_ODD), ('even', E_EVEN)):
    an = K64 * fp * trD(d2Ms(e))
    num = {h: curv2(VF, y0, e, h) for h in (3e-3, 1e-3, 3e-4)}
    out[f'm2_{nm}0'] = dict(analytic=an, numeric=num, trD=trD(d2Ms(e)) / 2)
    log(f'origin m2_{nm}: analytic {an:+.5e} (tr_D G_ee {trD(d2Ms(e)) / 2:.5f}); energy 2nd diff ' +
        ', '.join(f'h={h:g}: {v:+.5e}' for h, v in num.items()))
eo = np.zeros(DIM); eo[0] = 1.0; e1 = np.zeros(DIM); e1[1] = 1.0
off = K64 * fp * trD(np.einsum('a,b,abij->ij', eo, e1, P.G) * 2)
out['m2_offdiag_analytic'] = off; log(f'origin triplet off-diagonal (n, n_L), analytic: {off:+.3e}')
# ---- origin, doublet block (analytic) + energy check along its lowest eigenvector
Hd = np.zeros((DIM - 2, DIM - 2))
for i in range(DIM - 2):
    for j in range(i, DIM - 2):
        Hd[i, j] = Hd[j, i] = (P.mt2 if i == j else 0.0) + K64 * fp * 2 * trD(P.G[2 + i, 2 + j])
wd, Ud = np.linalg.eigh(Hd)
ed = np.zeros(DIM); ed[2:] = Ud[:, 0]
numd = curv2(VF, y0, ed, 1e-3)
out['m2_d0'] = dict(analytic=float(wd[0]), eigs=wd.tolist(), numeric_h1em3=numd)
log(f'origin doublet block analytic eigs {np.round(wd, 5)}; lowest {wd[0]:+.5e}; energy 2nd diff along it {numd:+.5e}')
for xi, k in ((1 / 12, '1/12'), (1 / 6, '1/6')):
    log(f'  H_on,d(xi_d={k}) = {math.sqrt(-wd[0] / (12 * xi)):.4f} m_R = {math.sqrt(-wd[0] / (12 * xi)) * VC.MR:.4e} GeV')
jdump(f'ref_static_x{x:g}.json', out)

if x == 1.0:
    # ---- C2 depth from VC's stored point (own minimiser settings)
    tF = json.loads((NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working' / 'out' / 'vc_t_x1_F.json').read_text(encoding='utf-8'))
    r = minimize(lambda y: P.V_and_grad(y, 'F'), np.array(tF['T1']['distinct'][0]['y']), jac=True, method='BFGS',
                 options=dict(gtol=1e-11, maxiter=3000))
    out['depth'] = VF(r.x) / V_fv; log(f'doublet-point depth (BFGS) {out["depth"]:.6f}, |grad| {np.abs(r.jac).max():.1e}')
    jdump(f'ref_static_x{x:g}.json', out)

if 'thermal' in opts:
    def lowest(T, h=1e-3):
        g = lambda y: P.VT_and_grad(y, T)[1]
        M = np.zeros((DIM, DIM))
        for a in range(DIM):
            e = np.zeros(DIM); e[a] = h
            M[:, a] = (g(e) - g(-e)) / (2 * h)
        M = 0.5 * (M + M.T)
        return float(np.linalg.eigvalsh(M)[0]), float(E_ODD @ M @ E_ODD), float(np.linalg.eigvalsh(M[2:, 2:])[0])
    rows = []
    for T in (0.02, 0.2, 0.4, 0.45, 0.5, 0.8):
        a, o, d = lowest(T); rows.append((T, a, o, d)); log(f'thermal T {T}: lowest {a:+.4e} odd {o:+.4e} doublet {d:+.4e}')
    lo, hi = 0.40, 0.50
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if lowest(mid)[0] < 0: lo = mid
        else: hi = mid
    out['T_o'] = 0.5 * (lo + hi); out['thermal_rows'] = rows
    log(f'T_o (own bisection) = {out["T_o"]:.5f} m_R')
    jdump(f'ref_static_x{x:g}.json', out)

if 'line' in opts:
    def g(u):
        y = np.zeros(DIM); y[0] = y[1] = u / math.sqrt(2); return VF(y)
    us = np.linspace(0.2, 3.0 * s0, 60); vs = [g(u) for u in us]; i = int(np.argmin(vs))
    r = minimize_scalar(g, bracket=(us[i - 1], us[i], us[i + 1]), tol=1e-12)
    u = float(r.x); y = np.zeros(DIM); y[0] = y[1] = u / math.sqrt(2)
    m2o = curv2(VF, y, E_ODD, 1e-3)
    out['line'] = dict(u=u, m2_odd=m2o, sqrt_minus=math.sqrt(-m2o) if m2o < 0 else None)
    log(f'line point u {u:.5f} (|y| on the diagonal; origin distance {u:.3f} m_R), m2_odd {m2o:+.5e}, '
        f'sqrt(-m2_odd) {math.sqrt(max(-m2o, 0)):.5f} m_R = {math.sqrt(max(-m2o, 0)) * VC.MR:.4e} GeV; '
        f'V(line)/V_fv {g(u) / V_fv:.4f}')
    jdump(f'ref_static_x{x:g}.json', out)

if 'light' in opts:
    yl = P.y_light.copy()
    log(f'light direction: |yl| {np.linalg.norm(yl):.3f}, overlap with r(x) {abs(yl @ P.y_r) / np.linalg.norm(P.y_r):.5f}')
    rows = []
    for a in (1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0, 2.0):
        dv = VF(y_fv + a * yl) - V_fv
        rows.append(dict(a=a, dV=dv, q=dv / a ** 4)); log(f'  straight line a {a:g}: dV {dv:+.4e}, dV/a^4 {dv / a ** 4:+.4e}')
    out['light_line'] = rows
    # Hessian at D5 (gradient differences) for the spectrum and the stiffest mode (time-step check)
    gF = lambda y: P.V_and_grad(y, 'F')[1]
    M = np.zeros((DIM, DIM))
    for a in range(DIM):
        e = np.zeros(DIM); e[a] = 1e-4
        M[:, a] = (gF(y_fv + e) - gF(y_fv - e)) / 2e-4
    w = np.linalg.eigvalsh(0.5 * (M + M.T)); out['D5_hessian_eigs'] = w.tolist()
    log(f'X-Hessian at D5: eigs {np.round(w, 5)}')
    # valley at fixed light amplitude: minimise over the orthogonal complement
    Q = np.linalg.qr(np.column_stack([yl, np.eye(DIM)]))[0][:, 1:DIM]
    vrows = []
    for a in (0.01, 0.03, 0.1, 0.3):
        def fz(z):
            v, gg = P.V_and_grad(y_fv + a * yl + Q @ z, 'F'); return v, Q.T @ gg
        rz = minimize(fz, np.zeros(DIM - 1), jac=True, method='L-BFGS-B', options=dict(gtol=1e-12, ftol=1e-16, maxiter=2000))
        dv = rz.fun - V_fv; vrows.append(dict(a=a, dV=dv, q=dv / a ** 4, nit=int(rz.nit)))
        log(f'  valley a {a:g}: dV {dv:+.4e}, dV/a^4 {dv / a ** 4:+.4e} ({rz.nit} it)')
    out['light_valley'] = vrows
    # strict re-quench from D5 + a y_light, a = 3e-3 (HSL's quench returned D5 there at x = 1)
    for a in (3e-3, 1e-2):
        y = y_fv + a * yl
        r1 = minimize(lambda z: P.V_and_grad(z, 'F'), y, jac=True, method='L-BFGS-B',
                      options=dict(maxiter=600, gtol=1e-10, ftol=1e-15))
        r2 = minimize(lambda z: P.V_and_grad(z, 'F'), y, jac=True, method='L-BFGS-B',
                      options=dict(maxiter=5000, gtol=1e-15, ftol=1e-20))
        for tag, rr in (('frozen-settings', r1), ('strict', r2)):
            dd = float(np.linalg.norm(rr.x[2:]))
            log(f'  quench from D5 + {a:g} y_light, {tag}: |d| {dd:.4e}, V/V_fv {VF(rr.x) / V_fv:.6f}, nit {rr.nit}, '
                f'msg {rr.message}')
            out[f'quench_{a:g}_{tag}'] = dict(d=dd, ratio=VF(rr.x) / V_fv, nit=int(rr.nit), msg=str(rr.message))
    jdump(f'ref_static_x{x:g}.json', out)
log('done')
