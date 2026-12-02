"""Referee, ADS2.md: argument-principle count for flat cavities beyond r*.
In flat space H(mu) = mu R (b+3c) - 2 Phi (f b + q c) has a trivial zero at mu = 0 (L = 0, phi = const, Phi = 0),
which sat on the contour of ads2_num_b.py B2 and made its flat rows meaningless (non-integer counts).
Here the count is done for H/mu on the same box, with the right edge on the imaginary axis indented to Re mu = +eps
near the origin replaced simply by taking the right edge at Re mu = +eps (eps = 0.01); H/mu is analytic there.
Expected: 1 (the negative eigenvalue), provided there is no eigenvalue in 0 < Re mu <= eps."""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ads2_lib import Geo, H_sec


def count(g, alpha, X, Y, eps):
    corners = [complex(eps, -Y), complex(eps, Y), complex(-X, Y), complex(-X, -Y), complex(eps, -Y)]
    total = 0.0
    F = lambda z: H_sec(g, z, alpha) / z
    for a, b_ in zip(corners[:-1], corners[1:]):
        ts = list(np.linspace(0, 1, 41))
        vals = [F(a + (b_ - a) * t) for t in ts]
        i = 0
        while i < len(ts) - 1:
            d = np.angle(vals[i + 1] / vals[i])
            if abs(d) > 0.7 and ts[i + 1] - ts[i] > 1e-9:
                tm = (ts[i] + ts[i + 1]) / 2
                ts.insert(i + 1, tm)
                vals.insert(i + 1, F(a + (b_ - a) * tm))
                continue
            total += d
            i += 1
    return total / (2 * np.pi)


for (rh, R) in ((1.0, 1.6), (1.0, 3.0), (1.0, 1.52), (1.0, 2.2)):
    g = Geo(0, rh, R, 100)
    X = Y = min(40.0, 0.5 * (22.0 / (R - rh)) ** 2)
    print('flat rh=%.2f R=%.3f R/r*=%.3f box %.1f, right edge at Re mu = 0.01: zeros of H/mu (alpha=-0.6,-1.0,-1.9) = %s'
          % (rh, R, R / 1.5, X, ' '.join('%+.3f' % count(g, al, X, Y, 0.01) for al in (-0.6, -1.0, -1.9))))
    sys.stdout.flush()
