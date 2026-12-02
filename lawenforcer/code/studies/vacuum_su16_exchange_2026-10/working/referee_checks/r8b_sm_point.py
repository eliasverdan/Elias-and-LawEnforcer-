"""Referee r8b: the constructed point D5 + a small up-type vev in the L-R block examples (kappa = 1.03, aO = -c b, the up
doublet slightly tachyonic at D5, eps = -1e-3 k_u rho*^2): its value against r6/r8's global minima, its gradient, its
Hessian, its unbroken algebra and Q_EM. The valley gives rho^2 = rho*^2 - k_u P/(4Q) and P = |eps|/(4 d_eff).
Usage: python r8b_sm_point.py > r8b_sm_point_run<k>_output.txt
"""
import sys
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
RHO, B = R.RHO, R.B
glob = {0.10: -7.8930960026e-06, 0.15: -7.8929788647e-06, 0.30: -7.8929624020e-06}     # r8, r8, r6 run 2
for cc in (0.10, 0.15, 0.30):
    c = dict(R.su16_coeffs(1.03), aO=-cc*B)
    Q = R.V4f(R.XD5, c)
    ku = R.portal_summary(R.portal_matrix(lambda z: R.V4f(z, c), R.XD5))['k_u']
    d1 = R.V4f(R.E_U, c)
    d_eff = d1 - ku*ku/(16*Q)
    eps = -1e-3*ku*RHO**2
    mH2, mphi2 = -2*Q*RHO**2, -ku*RHO**2 + eps
    P = -eps/(4*d_eff)
    r2 = RHO**2 - ku*P/(4*Q)
    x = np.sqrt(r2)*R.XD5 + np.sqrt(P)*R.E_U
    V, g = R.tree_point(x, c, mH2, mphi2)
    Hs = R.hessian(x, c, mH2, mphi2)
    ev = np.linalg.eigvalsh(Hs)
    tol = 1e-9*np.max(np.abs(ev))
    ub = R.unbroken(x)
    qem = float(np.linalg.norm(R.Q_EM @ x))/float(np.linalg.norm(x))
    print(f'c = {cc}: V {V:.10e} (global minimum found {glob[cc]:.10e}; predicted '
          f'{-Q*RHO**4 - eps**2/(16*d_eff):.10e}); |grad| {np.max(np.abs(g)):.1e}; Hessian {int(np.sum(ev < -tol))} negative, '
          f'{int(np.sum(np.abs(ev) <= tol))} zero; vev/rho* {np.sqrt(P)/RHO:.4f}; unbroken dim {ub["dim"]} {ub["per_factor"]}; '
          f'|Q_EM x|/|x| {qem:.1e}', flush=True)
print('done')
