"""Referee check r10: is the bidoublet phase rotation Phi -> e^{i a} Phi (H fixed) a symmetry of the run quartic and of
the run Yukawas (with a compensating rotation of psi_L)? If so, case (a)'s mixed vacua break an extra global U(1)
(a massless scalar at this order). Saved kappa_ref states. Usage: python r10_u1_check.py > r10_u1_check_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W.parents[1]/'vacuum_gw_2026-10'/'working'))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
sys.path.insert(0, str(HERE))
import r_own as RO  # noqa: E402
import r_search as RS  # noqa: E402
import json  # noqa: E402

SCR = pathlib.Path(str(_REPO / "scratch/bd_tensors"))
J = np.zeros((80, 80))
for B in range(8):
    J[72:, 72 + B] = RO.p_of(1j*RO.CB[B])
print('J antisymmetric:', float(np.max(np.abs(J + J.T))))
rng = np.random.default_rng(5)
R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
for tag in ('t1', 'tD5'):
    Z = np.load(SCR/f'bd_lam_{tag}_1.070000.npz')
    L = RO.sp.csr_matrix(Z['lam'].reshape(6400, 6400))
    worst = 0.0
    for _ in range(6):
        x = rng.normal(size=80)
        _, gq = RS.quartic_batch(L, x[:, None])
        v = J @ x
        worst = max(worst, abs(gq[:, 0] @ v)/(np.linalg.norm(gq)*np.linalg.norm(v)))
    print(f'{tag}: invariance of lam under Phi -> e^(ia) Phi: max |dV4|/(|grad||dx|) = {worst:.1e}')
    # a Yukawa-compatible rotation: M -> diag(e^{-ia} 1_8 on psi_L, 1_8 on psi_R) keeps the singular values of M
    yM, yD, res = RO.couplings_of(Z['Y'])
    own = RO.Own(None, yM, yD, Z['g'], float(Z['t']), L=L)
    x = rng.normal(size=80)*0.2
    a = 0.7
    U = np.eye(80)
    w, V = np.linalg.eig(J)
    Ua = np.real(V @ np.diag(np.exp(a*w)) @ np.linalg.inv(V))
    print(f'   V_eff(x) {own(x)[0]:+.12e}, V_eff(e^(ia) x) {own(Ua @ x)[0]:+.12e}')
a = R['T2']['1.070000']['a']
xv = np.array(a['x_vac'])
Z = np.load(SCR/'bd_lam_t1_1.070000.npz')
yM, yD, _ = RO.couplings_of(Z['Y'])
own = RO.Own(Z['lam'], yM, yD, Z['g'], float(Z['t']))
Hh = own.hess_block(xv, list(range(80)))
e = np.linalg.eigvalsh(Hh)
T = np.array([RO.TH[X] @ xv for X in range(21)] + [J @ xv]).T
s = np.linalg.svd(T, compute_uv=False)
sg = np.linalg.svd(T[:, :21], compute_uv=False)
print(f'case (a) vacuum at kappa_ref: rank of the gauge orbit tangents {int(np.sum(sg > 1e-9*sg.max()))}; with the U(1) '
      f'{int(np.sum(s > 1e-9*s.max()))}; Hessian eigenvalues |e| < 1e-9 max: {int(np.sum(np.abs(e) < 1e-9*np.abs(e).max()))}; '
      f'lowest 14: {np.round(e[:14], 12).tolist()}')
