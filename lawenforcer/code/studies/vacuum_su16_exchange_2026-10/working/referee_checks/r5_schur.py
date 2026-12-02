"""Referee r5: the light up-type doublet's full tree-level effective quartic at D5 (NOTE sec. 3.4, task 5b).

At x0 = rho* XD5 with the tuned masses (mH2 = -2 Q rho*^2 on H, mphi2 = -k_u rho*^2 on all phi), the light direction
phi_hat (in the up-type doublet) is massless. Integrating out the 72 H modes at tree level:
  V(x0 + h + s phi_hat) = V(x0) + (1/2) h.M_HH.h + s^2 h.J + s^4 d(phi_hat) + O(s^2 h^2, h^3),
  J = (1/2) lam(x0, ., phi_hat, phi_hat) = [grad_H V4(x0 + t phi_hat) - grad_H V4(x0)]/t^2 (exact: no odd terms),
  d_full = d - (1/2) J.M_HH^+.J over the massive H modes (J must vanish on the zero modes: Goldstones and the flat
  rank-one U(8) directions).
Compared with the radial-only d_eff = d - k_u^2/(16 Q), and checked directly by minimising V over all 72 H coordinates
at fixed phi = s phi_hat.
Usage: python r5_schur.py > r5_schur_run<k>_output.txt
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
T0 = time.time()
OUT = {}


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


rng = np.random.default_rng(2718)
RHO = R.RHO
for kap in (1.01, 1.03, 1.06):
    c = R.su16_coeffs(kap)
    Q = R.V4(R.XD5, c)
    ps = R.portal_summary(R.portal_matrix(lambda z: R.V4(z, c), R.XD5))
    ku, kd = ps['k_u'], ps['k_d']
    mH2, mphi2 = -2*Q*RHO**2, -ku*RHO**2
    x0 = RHO*R.XD5
    V0, g0 = R.tree_point(x0, c, mH2, mphi2)
    Hs = R.hessian(x0, c, mH2, mphi2)
    ev, U = np.linalg.eigh(Hs)
    tol = 1e-9*np.max(np.abs(ev))
    neg = int(np.sum(ev < -tol))
    zero = int(np.sum(np.abs(ev) <= tol))
    MHH = Hs[:72, :72]
    eh, Uh = np.linalg.eigh(MHH)
    tolh = 1e-9*np.max(np.abs(eh))
    Z = Uh[:, np.abs(eh) <= tolh]
    Mx = Uh[:, eh > tolh]
    nhat = R.XD5[:72]/np.linalg.norm(R.XD5[:72])
    m_r = float(nhat @ MHH @ nhat)
    log(f'kappa {kap}: |grad V| at D5 {np.max(np.abs(g0)):.1e}; 80 x 80 Hessian: {neg} negative, {zero} zero '
        f'(|e| <= {tol:.1e}), lowest nonzero {np.min(ev[np.abs(ev) > tol]):.3e}; H block: {Z.shape[1]} zero modes, '
        f'{int(np.sum(eh < -tolh))} negative; radial curvature {m_r:.6e} vs 4 Q rho*^2 {4*Q*RHO**2:.6e}; '
        f'radial eigenvector residual {np.linalg.norm(MHH @ nhat - m_r*nhat):.1e}')
    # the zero modes: gauge orbit (broken generators) plus the accidental U(8) directions
    gauge = np.array([(R.THETA[X] @ x0)[:72] for X in range(21)]).T
    rg = np.linalg.matrix_rank(gauge, tol=1e-9*np.max(np.abs(gauge)))
    log(f'   gauge-orbit tangent dimension at D5 (H part) {rg}; zero modes beyond it {Z.shape[1] - rg} (the rank-one '
        f'orbit is 15-dimensional)')
    rows = []
    phis = [('E_U', R.E_U)]
    for i in range(2):
        v = np.zeros(80)
        v[R.PHI_U] = rng.normal(size=4)
        phis.append((f'random_up_{i}', v/np.linalg.norm(v)))
    for nm, ph in phis:
        t = 1.0
        _, ga = R.V4_grad_batch((x0 + t*ph)[:, None], c)
        _, gb = R.V4_grad_batch(x0[:, None], c)
        J = (ga[:72, 0] - gb[:72, 0])/t**2
        dph = R.V4f(ph, c)
        jz = float(np.linalg.norm(Z.T @ J))/float(np.linalg.norm(J))
        Jm = Mx.T @ J
        em = eh[eh > tolh]
        schur = 0.5*float(np.sum(Jm**2/em))
        rad = 0.5*float(nhat @ J)**2/m_r
        d_full = dph - schur
        d_rad = dph - ku**2/(16*Q)
        # share of the Schur sum from the radial mode
        log(f'   {nm}: |J on zero modes|/|J| = {jz:.1e}; d = {dph:.10e}; Schur sum {schur:.10e} (radial alone {rad:.10e}, '
            f'k_u^2/16Q {ku**2/(16*Q):.10e}); d_full {d_full:+.10e} vs radial d_eff {d_rad:+.10e} '
            f'(diff {d_full - d_rad:+.1e})')
        # direct: minimise V over the 72 H coordinates at fixed phi = s phi_hat
        dirs = []
        for sfac in (0.3, 0.1, 0.03):
            s = sfac*RHO
            ph_s = s*ph

            def fH(qq):
                x = np.concatenate([qq, np.zeros(8)]) + ph_s
                V, G = R.tree_point(x, c, mH2, mphi2)
                return (V - V0)/abs(V0)*1e6, G[:72]/abs(V0)*1e6
            best = None
            for start in (x0[:72], x0[:72] + 1e-3*RHO*rng.normal(size=72), (1 - 0.1)*x0[:72]):
                r = minimize(fH, start, jac=True, method='L-BFGS-B',
                             options=dict(maxiter=20000, ftol=1e-16, gtol=1e-12, maxls=60))
                if best is None or r.fun < best.fun:
                    best = r
            dV = best.fun*abs(V0)/1e6
            h = best.x - x0[:72]
            perp = float(np.linalg.norm(h - (h @ nhat)*nhat))/max(float(np.linalg.norm(h)), 1e-300)
            dirs.append(dict(s_over_rho=sfac, dV=dV, dV_over_s4=dV/s**4, h_perp_share=perp))
            log(f'      s = {sfac} rho*: min_H V - V(D5) = {dV:+.6e}; / s^4 = {dV/s**4:+.8e}; displacement off the radial '
                f'direction {perp:.1e}')
        rows.append(dict(phi=nm, J_zero_share=jz, d=dph, schur=schur, radial=rad, d_full=d_full, d_rad=d_rad, direct=dirs))
    OUT[f'{kap}'] = dict(neg=neg, zero=zero, H_zero=int(Z.shape[1]), gauge_rank=int(rg), m_r=m_r, rows=rows)
(HERE/'r5_schur.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
