"""Referee scratch: does a point at a clipped chart boundary (log_m1 = 0 or 1 - 1e-12) of a cell land below the
bin's lower edge (the value c the floor logic compares against) in floating point?  Mirrors Card.point:
ml = 10 ** (lo + (hi - lo) * u) with lo, hi = log10(ML_MIN), log10(ML_MAX)."""
import math
import numpy as np
BINS = ((1e-7, 1e-3), (1e-3, 2e-3), (2e-3, 3e-3), (3e-3, 4e-3), (4e-3, 4.249e-3), (4.249e-3, 5e-3), (5e-3, 6.5e-3))
for k, (a, b) in enumerate(BINS):
    lo, hi = math.log10(a), math.log10(b)
    for u in (0.0, 1.0 - 1e-12):
        ml = float(10 ** (lo + (hi - lo) * np.array([u]))[0])
        edge = a if u == 0.0 else b
        print('M%d u=%-14r ml=%.17g  %s edge %.17g  -> ml %s edge'
              % (k, u, ml, 'lower' if u == 0 else 'upper', edge,
                 '<' if ml < edge else ('==' if ml == edge else '>')))
# delta edges in radians -> degrees (cell_of / seed map)
for j in range(8):
    d0, d1 = 124.0 + 30 * j, 154.0 + 30 * j
    r0, r1 = math.radians(d0), math.radians(d1)
    for u in (0.0, 1.0 - 1e-12):
        dd = math.degrees(r0 + (r1 - r0) * u)
        print('D%d u=%-14r delta=%.17g deg (bin [%g, %g])' % (j, u, dd, d0, d1))
