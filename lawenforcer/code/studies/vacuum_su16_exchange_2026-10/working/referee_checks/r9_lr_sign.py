"""Referee r9: where the su(16) ordering flip comes from, and what the (6,4) sign of the L-R block does to it.

W16 = -b[Tr P^2 - (Tr P)^2/16] with Tr P^2 = Tr J_L^2 + 2 Tr(O O^dag) + Tr J^2 (O = P_LR). The L-R block (O) is the
theta-odd part of End(16) (ITER_05 sec. 3.1: it maps L to R; its (6,4)-induced norm is negative, so with SO(6,4)-invariant
kinetic terms its components are ghosts and their exchange enters with the opposite sign). Per unit kappa, the portals'
pieces from my matrices; then the model with the L-R part's sign reversed: V4 = b Tr P^2 + kappa W16 + 2 kappa b 2 Tr(O O^dag).
Usage: python r9_lr_sign.py > r9_lr_sign_run<k>_output.txt
"""
import sys
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
B = R.B


def k8(coef_fun):
    K = R.portal_matrix(coef_fun, R.XD5)
    ps = R.portal_summary(K)
    return 8*B*ps['k_u'], 8*B*ps['k_d']


pieces = {'-b Tr J^2': lambda z: -B*R.V4_basis(z, 'TrJ2'), '-b 2Tr(O O^dag)': lambda z: -B*R.V4_basis(z, 'TrO2'),
          '-b Tr J_L^2': lambda z: -B*R.V4_basis(z, 'TrJL2'), '+(b/16)(Tr P)^2': lambda z: B/16*R.V4_basis(z, '(TrP)^2')}
tot = np.zeros(2)
for nm, f in pieces.items():
    v = np.array(k8(f))
    tot += v
    print(f'per unit kappa, {nm}: 8b k_u {v[0]:+.12f}, 8b k_d {v[1]:+.12f}', flush=True)
print(f'sum (W16 per unit kappa): 8b k_u {tot[0]:+.12f}, 8b k_d {tot[1]:+.12f}', flush=True)
for kap in (1.01, 1.03, 1.06):
    for lab, aO in (('su(16), healthy L-R block', 0.0), ('L-R block with the (6,4) sign', 2*kap*B)):
        c = dict(R.su16_coeffs(kap), aO=aO)
        Q = R.V4f(R.XD5, c)
        ku, kd = k8(lambda z, c=c: R.V4f(z, c))
        d1 = R.V4f(R.E_U, c)
        ratio = (ku/(8*B))**2/(16*Q*d1)
        print(f'kappa {kap}, {lab}: 8b k_u {ku:.10f} (4 - 3k = {4 - 3*kap:.4f}; 4 + k = {4 + kap:.4f}), 8b k_d {kd:.10f}; '
              f'lighter {"up" if ku < kd else "down"}; tuned up ratio {ratio:.4f}', flush=True)
print('done')
