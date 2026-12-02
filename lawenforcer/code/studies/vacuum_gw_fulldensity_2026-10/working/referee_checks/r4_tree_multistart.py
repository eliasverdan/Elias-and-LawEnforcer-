"""Referee r4: my own 80-field tree-level multi-start with the tuned masses at mu0 (TV part B), on the matrix potential
of rcommon (no test tensors), with my own starts and scipy's L-BFGS-B per start.

Cases:
  B   kappa = 1.00, 1.07, 1.10, both models: M2 = mH2 P_H + m_u^2 P_u, mH2 = -2 Q rho*^2, m_u^2 = -k_u rho*^2.
  EM  the unbroken algebra of the deepest points; the Weyl rotation W = exp(pi th_L2) exp(pi th_R2) of the H-only one.
  RS  the rescue test: FD and H-only at kappa_ref with a declared delta (Tr Phi^dag Phi)^2 such that d_u = 2 k_u^2/(16 Q).
  BT  the bottom-type tuning (FD, kappa = 1.05 and 1.07): m_d^2 = -k_d rho*^2 on the down-type doublet.
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
from scipy.linalg import expm  # noqa: E402
T0 = time.time()
RHO = (1.479e14/9.766e14)*np.sqrt(R.B)            # e2e's r_w = w sqrt(b), w = M_N/Lambda (E2E constants)
iu = [i - 72 for i in R.PHI_U]
idd = [i - 72 for i in R.PHI_D]
OUT = dict(rho=RHO)


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def scalars(kap, model, extra=0.0):
    Vf = lambda z: R.V4(z, kap, model) + extra*float(np.sum(z[72:]**2))**2  # noqa: E731
    Q = Vf(R.XD5)
    K = R.portal_matrix(Vf, R.XD5)
    return dict(Q=Q, k_u=float(np.mean(np.linalg.eigvalsh(K[np.ix_(iu, iu)]))),
                k_d=float(np.mean(np.linalg.eigvalsh(K[np.ix_(idd, idd)]))), d_u=Vf(R.E_U),
                d_d=Vf(np.eye(80)[R.PHI_D[0]]))


def my_starts(rng, xs, phis):
    """About 230 starts: Gaussian, random rank-one H + phi, random full H, pure phi, D5-perturbed, SU(2)_R-rotated D5
    plus phi_u, phi_u plus small H, and far points. xs = |x_D5|, phis = the doublet's field value."""
    S = []
    for i in range(60):
        z = rng.normal(size=80)
        S.append(('gauss', z/np.linalg.norm(z)*xs*np.exp(rng.uniform(np.log(0.2), np.log(6)))))
    for i in range(40):
        c = rng.normal(size=4) + 1j*rng.normal(size=4)
        r = rng.normal(size=2) + 1j*rng.normal(size=2)
        v = np.kron(c/np.linalg.norm(c), r/np.linalg.norm(r))
        h = R.q_of_H(np.outer(v, v))*rng.uniform(0.2, 1.5)*RHO
        p = rng.normal(size=8)*rng.uniform(0, 1.5)*phis/np.sqrt(8)
        S.append(('rank1+phi', np.concatenate([h, p])))
    for i in range(30):
        Z = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))
        h = R.q_of_H((Z + Z.T)/2)
        h = h/np.linalg.norm(h)*xs*rng.uniform(0.2, 1.5)
        S.append(('fullH+phi', np.concatenate([h, rng.normal(size=8)*0.5*phis/np.sqrt(8)])))
    for i in range(20):
        p = rng.normal(size=8)
        S.append(('phi', np.concatenate([np.zeros(72), p/np.linalg.norm(p)*phis*rng.uniform(0.3, 5)])))
    for i in range(20):
        z = rng.normal(size=80)
        S.append(('D5pert', RHO*R.XD5 + 0.05*xs*z/np.linalg.norm(z)))
    for i in range(20):
        th = rng.uniform(0, np.pi/2)
        v = np.cos(th)*R.e8(6) + np.sin(th)*R.e8(7)
        h = R.q_of_H(np.outer(v, v))*RHO
        p = np.zeros(8)
        p[iu] = rng.normal(size=4)
        p = p/np.linalg.norm(p)*phis*rng.uniform(0.2, 1.2)
        S.append(('rotD5+phiu', np.concatenate([h, p])))
    for i in range(20):
        p = np.zeros(8)
        p[iu] = rng.normal(size=4)
        h = rng.normal(size=72)*0.02*RHO
        S.append(('phiu+smallH', np.concatenate([h, p/np.linalg.norm(p)*phis])))
    for i in range(20):
        z = rng.normal(size=80)
        S.append(('far', z/np.linalg.norm(z)*xs*rng.uniform(10, 50)))
    return S


def run_case(name, kap, model, mass_idx, m2, mH2, extra, rng):
    M2 = np.zeros(80)
    M2[:72] = mH2
    M2[mass_idx] += m2
    scale = abs(mH2)*RHO*RHO + 1e-300

    def fun(z):
        V, G = R.tree_batch(z[:, None], kap, model, M2, extra)
        return float(V[0])/scale, G[:, 0]/scale
    sc = scalars(kap, model, extra)
    dq = sc['d_u'] if mass_idx == R.PHI_U else sc['d_d']
    phis = np.sqrt(max(-m2, 1e-300)/(4*dq))
    starts = my_starts(rng, np.sqrt(2)*RHO, phis)
    res = []
    for nm, x0 in starts:
        r = minimize(fun, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=20000, ftol=1e-16, gtol=1e-12, maxls=60))
        res.append((float(r.fun*scale), nm, r.x, int(r.nit)))
    res.sort(key=lambda z: z[0])
    best = res[0]
    VD5 = float(R.tree_batch((RHO*R.XD5)[:, None], kap, model, M2, extra)[0][0])
    dbl = np.zeros(80)
    dbl[mass_idx[0]] = phis
    Vdbl = float(R.tree_batch(dbl[:, None], kap, model, M2, extra)[0][0])
    vals = np.array([z[0] for z in res])
    n_at_best = int(np.sum(vals < best[0] + 1e-9*abs(best[0])))
    out = dict(case=name, model=model, kappa=kap, extra_phi4=extra, n_starts=len(res), best_V=best[0], best_start=best[1],
               n_at_best=n_at_best, D5_V=VD5, doublet_V=Vdbl, scalars=sc, mH2=mH2, m2=m2,
               best_x=best[2].tolist(), ten_lowest=[(z[0], z[1]) for z in res[:10]],
               max_nit=max(z[3] for z in res))
    x = best[2]
    q, p = x[:72], x[72:]
    H = R.H_of(q)
    Phi = R.Phi_of(p)
    Gm = H @ H.conj().T
    Bc = sum(Gm[2*c:2*c + 2, 2*c:2*c + 2] for c in range(4))
    out['cls'] = dict(phi_share=float(p @ p/(x @ x)), H_sv=np.linalg.svd(H, compute_uv=False)[:4].tolist(),
                      R_density=np.real(np.diag(Bc)).tolist(), Phi_sv=np.linalg.svd(Phi, compute_uv=False).tolist(),
                      Phi_col_norms=[float(np.linalg.norm(Phi[:, 0])), float(np.linalg.norm(Phi[:, 1]))],
                      norm=float(np.linalg.norm(x)))
    out['unbroken'] = R.unbroken(x)
    log(f'{name} {model} kappa {kap} extra {extra}: best V {best[0]:.8e} (start {best[1]}; {n_at_best}/{len(res)} '
        f'starts reach it); D5 {VD5:.6e}, doublet-only {Vdbl:.6e}; phi share {out["cls"]["phi_share"]:.4f}, H sv '
        f'{np.round(out["cls"]["H_sv"], 6).tolist()}, R density (up, dn) {np.round(out["cls"]["R_density"], 6).tolist()}, '
        f'Phi columns (up, dn) {np.round(out["cls"]["Phi_col_norms"], 6).tolist()}; massless vectors '
        f'{out["unbroken"]["massless_vectors"]}; |Q x|/|x| {out["unbroken"]["Q_EM_violation"]:.2e}, |Q\' x|/|x| '
        f'{out["unbroken"]["Q_prime_violation"]:.2e}')
    return out


rng = np.random.default_rng(20261021)
log(f'rho* = {RHO:.15f} (the test: 0.10005692731671949)')
# ------------------------------------------------ sanity: the generators on two named configurations
xs = RHO*R.XD5 + 0.07*R.E_U
u0 = R.unbroken(xs)
log(f'sanity: D5 + Re Phi_00: massless vectors {u0["massless_vectors"]}, |Q x| {u0["Q_EM_violation"]:.1e}, |Q\' x| '
    f'{u0["Q_prime_violation"]:.1e}; D5 alone: {R.unbroken(RHO*R.XD5)["massless_vectors"]} massless')
OUT['sanity'] = dict(D5_phi00=u0, D5=R.unbroken(RHO*R.XD5))
# ------------------------------------------------ B
rows = []
for kap in (1.00, 1.07, 1.10):
    for model in ('Honly', 'FD'):
        sc = scalars(kap, model)
        mH2 = -2*sc['Q']*RHO**2
        m2 = -sc['k_u']*RHO**2
        rows.append(run_case('B', kap, model, R.PHI_U, m2, mH2, 0.0, rng))
        r = rows[-1]
        Qr4 = sc['Q']*RHO**4
        pred_dbl = -(sc['k_u']*RHO**2)**2/(16*sc['d_u'])
        kr = sc['k_d']
        if model == 'Honly':
            pred = -Qr4 + pred_dbl
        else:
            pred = pred_dbl if 16*sc['Q']*sc['d_u'] <= sc['k_u']*kr else -Qr4 - Qr4*(sc['k_u'] - kr)**2/(16*sc['Q']*sc['d_u'] - kr**2)
        r['predicted_global'] = pred
        log(f'   predicted tree global minimum {pred:.8e}; found - predicted = {r["best_V"] - pred:+.2e}')
OUT['B'] = rows
# ------------------------------------------------ EM: the H-only deepest point at kappa_ref and its Weyl rotation
hb = [r for r in rows if r['model'] == 'Honly' and r['kappa'] == 1.07][0]
x = np.array(hb['best_x'])
Wl = expm(np.pi*R.THETA[16])
Wr = expm(np.pi*R.THETA[19])
xr = Wl @ Wr @ x
ur = R.unbroken(xr)
Hr = R.H_of(xr[:72])
Pr = R.Phi_of(xr[72:])
Gr = Hr @ Hr.conj().T
Bcr = sum(Gr[2*c:2*c + 2, 2*c:2*c + 2] for c in range(4))
# the rotated theory: the soft mass moves to the down-type doublet; V(W x) with P_d equals V(x) with P_u
sc = hb['scalars']
M2u = np.zeros(80)
M2u[:72] = hb['mH2']
M2u[R.PHI_U] += hb['m2']
M2d = np.zeros(80)
M2d[:72] = hb['mH2']
M2d[R.PHI_D] += hb['m2']
Vx = float(R.tree_batch(x[:, None], 1.07, 'Honly', M2u)[0][0])
Vxr_d = float(R.tree_batch(xr[:, None], 1.07, 'Honly', M2d)[0][0])
Vxr_u = float(R.tree_batch(xr[:, None], 1.07, 'Honly', M2u)[0][0])
log(f'EM: H-only kappa_ref deepest point x: massless vectors {hb["unbroken"]["massless_vectors"]}, |Q x| '
    f'{hb["unbroken"]["Q_EM_violation"]:.2e}, |Q\' x| {hb["unbroken"]["Q_prime_violation"]:.2e}')
log(f'    W x (W = exp(pi th_L2) exp(pi th_R2)): massless {ur["massless_vectors"]}, |Q Wx| {ur["Q_EM_violation"]:.2e}, '
    f'|Q\' Wx| {ur["Q_prime_violation"]:.2e}; H rank-one sv {np.round(np.linalg.svd(Hr, compute_uv=False)[:2], 8).tolist()}, '
    f'R density (up, dn) {np.round(np.real(np.diag(Bcr)), 8).tolist()}; Phi columns (up, dn) '
    f'{np.round([np.linalg.norm(Pr[:, 0]), np.linalg.norm(Pr[:, 1])], 8).tolist()}, Phi rows (u_L, d_L) '
    f'{np.round([np.linalg.norm(Pr[0, :]), np.linalg.norm(Pr[1, :])], 8).tolist()}')
log(f'    V(x; mass on P_u) {Vx:.10e} = V(Wx; mass on P_d) {Vxr_d:.10e}; V(Wx; mass on P_u) {Vxr_u:.6e}')
OUT['EM'] = dict(x_unbroken=hb['unbroken'], Wx_unbroken=ur, V_x=Vx, V_Wx_Pd=Vxr_d, V_Wx_Pu=Vxr_u,
                 Wx_R_density=np.real(np.diag(Bcr)).tolist(), Wx_Phi_cols=[float(np.linalg.norm(Pr[:, 0])),
                                                                          float(np.linalg.norm(Pr[:, 1]))])
# ------------------------------------------------ RS: the rescue by an extra declared phi quartic
rs = []
for model in ('FD', 'Honly'):
    sc = scalars(1.07, model)
    dneed = sc['k_u']**2/(16*sc['Q'])
    extra = 2*dneed - sc['d_u']
    sc2 = scalars(1.07, model, extra)
    mH2 = -2*sc2['Q']*RHO**2
    m2 = -sc2['k_u']*RHO**2
    r = run_case('RS', 1.07, model, R.PHI_U, m2, mH2, extra, rng)
    Qr4 = sc2['Q']*RHO**4
    kr = sc2['k_d']
    r['ratio_after'] = sc2['k_u']**2/(16*sc2['Q']*sc2['d_u'])
    r['pred_rot_mixed'] = -Qr4 - Qr4*(sc2['k_u'] - kr)**2/(16*sc2['Q']*sc2['d_u'] - kr**2)
    log(f'   RS {model}: d_u {sc["d_u"]:.5f} -> {sc2["d_u"]:.5f} (extra {extra:.5f}); k_u^2/(16 Q d_u) now '
        f'{r["ratio_after"]:.3f}; predicted rotated mixed {r["pred_rot_mixed"]:.8e}; found {r["best_V"]:.8e}; '
        f'below D5 by {(r["D5_V"] - r["best_V"])/Qr4:.4f} Q rho^4')
    rs.append(r)
OUT['RS'] = rs
# ------------------------------------------------ BT: the bottom-type tuning (FD)
bt = []
for kap in (1.05, 1.07, 1.10):
    sc = scalars(kap, 'FD')
    mH2 = -2*sc['Q']*RHO**2
    m2 = -sc['k_d']*RHO**2
    r = run_case('BT', kap, 'FD', R.PHI_D, m2, mH2, 0.0, rng)
    r['ratio_bottom'] = sc['k_d']**2/(16*sc['Q']*sc['d_d'])
    log(f'   BT FD kappa {kap}: k_d^2/(16 Q d) {r["ratio_bottom"]:.4f}; best {r["best_V"]:.8e} vs D5 {r["D5_V"]:.8e} '
        f'(best - D5 = {r["best_V"] - r["D5_V"]:+.2e}); doublet-only {r["doublet_V"]:.6e}')
    bt.append(r)
OUT['BT'] = bt
(HERE/'r4_tree_multistart.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
