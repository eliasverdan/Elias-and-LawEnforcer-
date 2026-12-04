# Referee A: S3 window along the portal scale under the extended criterion F4 (11 rivals incl. the rank-4 colour
# weak-pure configuration, their rays, the D5 ray).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from refA_search4 import F4
from refA_search2 import dm_gap
lam0 = np.array([0.011, -2.147, 1.147, -4.837]); floor, Lw = 1.0, 12.0
base = lam0 / np.linalg.norm(lam0[1:]); s0 = np.linalg.norm(lam0[1:])
win = []
for s in np.arange(0.95 * s0, 1.05 * s0, 0.0005 * s0):
    l = base * s
    if dm_gap(l) > 0 and F4(l, 0.0, floor, Lw) > 0:
        win.append(s)
print("S3 extended-criterion window: [%.4f, %.4f] (rel. width %.2f%%)" % (win[0], win[-1], 100 * (win[-1] / win[0] - 1)) if win else "EMPTY")
