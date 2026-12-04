"""Test QG-I, post-referee cross-check of the referee's M1 (written after the referee pass; decides nothing).

The second-order Hubble-flow n_s on run 1's own E-frame background (qg_i_common.Background), against 1 - 2/N:
    n_s - 1 = -2 e1 - e2 - 2 e1^2 - (2C + 3) e1 e2 - C e2 e3,  C = gamma_E + ln 2 - 2,
with e1 = -dH/dt/H^2, e2 = d ln e1/dn, e3 = d ln e2/dn (n = e-folds forward in time), at N e-folds before the end.
Run: python -B qg_i_postreferee_flow_check.py > qg_i_postreferee_flow_check_output.txt
"""
import math

import numpy as np

import qg_i_common as Q

Q.check_freeze()
bg = Q.Background(x_init=7.0)
order = np.argsort(bg.N)
N = bg.N[order]
H = bg.H[order]
dphi = bg.dx[order] / math.sqrt(2.0 / 3.0)
e1 = 0.5 * dphi**2 / H**2
e2 = -np.gradient(np.log(e1), N)          # d/dn = -d/dN
e3 = -np.gradient(np.log(e2), N)
C = 0.5772156649 + math.log(2.0) - 2.0
ns2 = 1.0 - 2.0 * e1 - e2 - 2.0 * e1**2 - (2.0 * C + 3.0) * e1 * e2 - C * e2 * e3
print('second-order Hubble-flow n_s on run 1 background vs 1 - 2/N (referee M1: MS exact, agreeing to 2e-5)')
for Nst, lab in ((50.0, 'ref'), (50.2881, 'B1a'), (50.8156, 'B1b'), (51.1264, 'B2'), (52.1546, 'B3'),
                 (51.4263, 'B4'), (53.1658, 'B5'), (53.5786, 'B6'), (55.0, 'ref'), (60.0, 'ref')):
    v = float(np.interp(Nst, N, ns2))
    print('  %-4s N_* = %.4f: n_s(2nd-order flow) = %.5f; 1 - 2/N = %.5f; difference %+.5f' % (
        lab, Nst, v, 1.0 - 2.0 / Nst, v - (1.0 - 2.0 / Nst)))
