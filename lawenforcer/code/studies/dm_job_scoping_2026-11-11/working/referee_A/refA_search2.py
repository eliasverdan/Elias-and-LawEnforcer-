# Referee A: gamma = 0 window search over the FULL DM-compatible cone of the moment-map portal (not only the
# all-negative octant): (lA, lB, lAB) free, subject to the (ll, T3R=+1) state being the unique lightest at D5.
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from scipy.optimize import minimize
from refA_cw import *

DM_INDEX = None
for k, (b, t) in enumerate(zip(B_W, T_W)):
    if abs(b + 2) < 1e-9 and abs(t - 1) < 1e-9:
        DM_INDEX = k

def dm_gap(lam):
    E = E_D5(lam)
    others = np.delete(E, DM_INDEX)
    return others.min() - E[DM_INDEX]   # > 0: DM state uniquely lightest

def F2(p, gamma, floor, Lw, ret=False):
    l0, lA, lB, lAB = p
    lam = (l0, lA, lB, lAB)
    g = dm_gap(lam)
    if g <= 1e-6:
        return -10.0 + g
    Lam2 = Lw ** 2
    mg = fixed_norm_margins(lam, floor, Lam2, gamma)
    c2, curv, mS2 = radial(lam, floor, Lam2, gamma)
    vals = list(mg.values()) + [curv, c2]
    if not all(np.isfinite(vals)):
        return -10.0
    if ret:
        return min(vals), mg, c2, curv, mS2, lam, g
    return min(vals)

rng = np.random.default_rng(23)

def best(gamma, floor, Lw, nrand=4000, nstart=5):
    pts = []
    for _ in range(nrand):
        p = rng.normal(size=4) * np.array([0.7, 3.0, 3.0, 4.0])
        pts.append((F2(p, gamma, floor, Lw), p))
    pts.sort(key=lambda x: -x[0])
    bestv = (-1e9, None)
    for v0, p0 in pts[:nstart]:
        res = minimize(lambda q: -F2(q, gamma, floor, Lw), p0, method="Nelder-Mead",
                       options={"maxiter": 4000, "xatol": 1e-7, "fatol": 1e-10})
        if -res.fun > bestv[0]:
            bestv = (-res.fun, res.x)
    return bestv

if __name__ == "__main__":
    floors = [0.05, 0.5, 1.0, 2.0]
    for Lw in (10.0, 12.0):
        for fl in floors:
            v, q = best(0.0, fl, Lw)
            out = F2(q, 0.0, fl, Lw, ret=True)
            if isinstance(out, tuple):
                print("L/w=%.0f floor=%.2f: best F=%+.5f lam=%s mS2=%.2f DMgap=%.3f margins=%s c2=%.4f curv=%.4f" % (
                    Lw, fl, v, np.round(out[5], 3), out[4], out[6], {k: round(x, 4) for k, x in out[1].items()}, out[2], out[3]), flush=True)
            else:
                print("L/w=%.0f floor=%.2f: best F=%+.5f (no DM-compatible finite point)" % (Lw, fl, v), flush=True)
