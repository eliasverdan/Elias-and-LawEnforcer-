"""Referee, ADS2.md: Theorem A next to the real axis where a pole of m(.;R) and the negative eigenvalue sit close
together (cases the grid of ads2_num_b.py B1 does not resolve), and flat space next to its negative eigenvalue.
For each point: m, the dichotomy (Im m > 0 or Re m > -1/3), and the sign test against x_lam for three alpha."""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ads2_lib import Geo, x_lam_ivp

cases = [(1, 0.3, 2.0, -6.111849342, -6.0826), (1, 0.45, 2.0, -1.848539782, -1.3157), (1, 0.3, 0.6, -56.54051, -3.024),
         (1, 0.2, 0.33, -1402.494, -2.95)]
tot = bad = badsec = 0
nIm = 0
for (s, rh, R, pole, root) in cases:
    g = Geo(s, rh, R, 110)
    res = np.concatenate([np.linspace(pole * 1.02, root * 0.98, 41), pole * (1 + np.array([-1e-3, -1e-5, 1e-5, 1e-3])), root * (1 + np.array([-1e-3, -1e-5, 0, 1e-5, 1e-3]))])
    ims = abs(root) * np.array([1e-9, 1e-7, 1e-5, 1e-3, 1e-2, 0.1, 0.5])
    for re in res:
        for im in ims:
            mu = complex(re, im)
            b, c, _ = g.solve(mu)
            m = c[-1] / b[-1]
            W = g.W(b, c)
            tot += 1
            A = m.imag > 0
            B = m.real > -1 / 3
            nIm += A
            if not (A or B):
                bad += 1
                print('VIOLATION', s, rh, R, mu, m)
            for al in (-0.6, -1.0, -1.9):
                x = x_lam_ivp(g, mu, al)
                if not (x.real > 0 and x.imag > 0 and (W.imag > 0 or W.real > 0)):
                    badsec += 1
                    print('SECULAR SIGN FAILURE', s, rh, R, mu, al, W, x)
    print('done', s, rh, R)
    sys.stdout.flush()
print('%d points next to the real axis between pole and eigenvalue, 4 unstable AdS cavities: Im m > 0 at %d, neither alternative at %d; sign failures against x_lam (3 alpha) %d'
      % (tot, nIm, bad, badsec))
