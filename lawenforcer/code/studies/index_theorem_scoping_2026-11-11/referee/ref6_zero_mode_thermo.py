"""Referee script 6. (i) m(R; mu=0) and W(0) for R -> r* (zero-mode criteria of finding S1);
(ii) thermodynamic stability dT_loc/dr_h > 0 for every R < r* = 3m/2 (finding C7)."""
import numpy as np
import ref4_diagnose as d
import ref3_numerics as r3

for (s, rh) in [(0, 1.0), (1, 0.3), (1, 1.0), (1, 3.0)]:
    m, f = r3.geom(s, rh)
    rs = 1.5 * m
    out = []
    for fr in (0.2, 0.6, 0.9, 0.99, 0.999):
        R = rh + fr * (rs - rh)
        W, mm, (fR, q) = d.W_ivp(0.0, s, rh, R)
        out.append('R/r*=%.4f W(0)=%.5f m=%.5f -f/q=%.5f 3R/q=%.4f' % (R / rs, W.real, mm.real, -fR / q, 3 * R / q))
    print('s=%g rh=%g: ' % (s, rh) + ' | '.join(out))
bad = tot = 0
for s in (0.0, 0.01, 0.3, 1.0, 10.0):
    for rh in np.logspace(-2, 1.5, 40):
        m = rh * (1 + s * rh ** 2)
        for fr in np.linspace(0.01, 0.999, 40):
            R = rh + fr * (1.5 * m - rh)
            T = lambda x: (1 + 3 * s * x * x) / x / np.sqrt(1 + s * R * R - x * (1 + s * x * x) / R)
            e = 1e-6 * rh
            tot += 1
            bad += not T(rh + e) > T(rh - e)
print('thermodynamic stability (dT_loc/dr_h > 0) for R < r*: violations %d of %d' % (bad, tot))
