"""Referee check r4c (no flow): the unbroken gauge group at the stored case-(a) vacua (own generators): the number of
massless vectors and the rank of the unbroken colour part, at kappa = 1.000, 1.005, 1.0075 (vacuum and competitor) and
1.07. Usage: python r4c_unbroken.py > r4c_unbroken_output.txt
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W.parents[1]/'vacuum_gw_2026-10'/'working'))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
sys.path.insert(0, str(HERE))
import r_own as RO  # noqa: E402

R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
for k in ('1.000000', '1.005000', '1.007500', '1.010000', '1.070000'):
    a = R['T2'][k]['a']
    x = np.array(a['x_vac'])
    g = np.array(a['g'])
    A = (g[RO.GRP][:, None]*np.einsum('xab,b->xa', RO.TH, x))
    M = A @ A.T
    e, U = np.linalg.eigh(M)
    tol = 1e-10*e.max()
    nz = int(np.sum(e < tol))
    Z = U[:, e < tol]                       # unbroken generators (combinations of the 21)
    w4 = float(np.sum(Z[:15, :]**2))        # their weight on SU(4)
    wL = float(np.sum(Z[15:18, :]**2))
    wR = float(np.sum(Z[18:, :]**2))
    print(f'{k}: vacuum label {a["vacuum"]["label"]}, H sv {a["vacuum"]["cls"]["H"]["sigma_ratios"]}, phi share '
          f'{a["vacuum"]["cls"]["phi_share"]:.4f}: massless vectors {nz} (weights SU(4) {w4:.3f}, SU(2)_L {wL:.3f}, SU(2)_R '
          f'{wR:.3f}); vector masses (mu0) {np.round(np.sqrt(np.clip(e[::-1], 0, None)), 4).tolist()[:12]}')
