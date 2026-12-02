"""Pre-freeze end-to-end code test of bd_common.task_bd on a SYNTHETIC flow (no physical content).

The RK4 step is replaced by an exact linear drift lam(t) = lam0 + t D with D = -0.05 lam_X + 0.4 Delta, where Delta adds
(1/2) rho^2 phi^2 per unit coefficient along the light doublet (so k(t) = 0.4 t), Y and g frozen, and block masses
m(t) = (0, 0, 1) + t (0.03, 0.03, -0.01). D5's quartic then crosses near t = -1.46 and the (D5, doublet) plane near
t = -0.73, in different RK4 intervals. This exercises the node loop, both secants, case (a) and case (b) end to end.
Usage: python bd_smoke.py
"""
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import bd_common as BC  # noqa: E402
import numpy as np  # noqa: E402

T0 = time.time()
E = BC.setup()
ker = E['ker']
A = np.zeros((80, 80))
A[72:, 72:] = ker @ ker.T
B = np.zeros((80, 80))
B[:72, :72] = np.eye(72)
Delta = np.einsum('ab,cd->abcd', A, B)
Delta += np.einsum('ab,cd->abcd', B, A)
Delta += np.einsum('ac,bd->abcd', A, B)
Delta += np.einsum('ac,bd->abcd', B, A)
Delta += np.einsum('ad,bc->abcd', A, B)
Delta += np.einsum('ad,bc->abcd', B, A)
D = -0.05*E['lam_X'] + 0.4*Delta
del Delta, E
DM = np.array([0.03, 0.03, -0.01])


def mock_rk4m(eng, lam, Y, g, m, h):
    return lam + h*D, Y, g, m + h*DM, 0.0


BC.rk4m_step = mock_rk4m
print(f'mock set up [{round(time.time() - T0)} s]', flush=True)
r = BC.task_bd(1.07, diag=False, save=False)
(HERE/'bd_smoke_run1.json').write_text(json.dumps(r, indent=1), encoding='utf-8')
a, b = r['a'], r['b']
print('nodes:', [(round(n['t'], 2), f"{n['R_D5']:+.4e}", f"{n['F']:+.4e}", round(n['plane']['k'], 4)) for n in r['nodes']])
print('(a):', a.get('reason'), 't1', a.get('t1'), 'flat phi share', a.get('flat', {}).get('phi_share'),
      'vacuum', a.get('vacuum', {}).get('label'), a.get('vacuum', {}).get('V'),
      'arena', {k: a.get('arena', {}).get(k) for k in ('n', 'n_orbit', 'n_bad', 'GLOBAL', 'batch')})
print('(b):', b.get('reason'), 't_D5', b.get('t_D5'), 'm_th', b.get('m_th'), 'm_th_tree', b.get('m_th_tree'),
      'at_th', b.get('at_th', {}).get('label'), 'm_sc', b.get('m_sc'), 'window', b.get('window'),
      'rungs', [(x.get('c'), x.get('label')) for x in b.get('rungs', [])])
print('sparse gap', r.get('sparse_gap'), 'seconds', r['seconds'], flush=True)
