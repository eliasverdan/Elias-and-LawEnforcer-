# Referee A: is there ANY vacuum window at gamma = 0 for the inert decuplet (exact one-loop CW, spectral b)?
# Objective F = min(fixed-norm margins vs E, S8, S-inv decuplet, rank-2 colour; d2V/du2 at u=1; c2), maximised over
# portal ratios, l0, scale s, DM floor and Lambda/w.  F > 0 means a candidate window (to be checked globally later).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from scipy.optimize import minimize
from refA_cw import *

def F_of(p, gamma=0.0, floor=None, Lw=None, ret=False):
    # p = (s, thetaA, thetaB, l0) with direction (|lA|,|lB|,|lAB|) on the positive octant; floor/Lw optional
    s, th1, th2, l0 = p[:4]
    fl = floor if floor is not None else p[4]
    lw = Lw if Lw is not None else p[5]
    if s <= 0 or fl <= 0 or lw <= 1:
        return -10.0
    a = np.abs(np.cos(th1)) ; bb = np.abs(np.sin(th1) * np.cos(th2)); c = np.abs(np.sin(th1) * np.sin(th2))
    lam = (l0, -s * a, -s * bb, -s * c)
    Lam2 = lw ** 2
    mg = fixed_norm_margins(lam, fl, Lam2, gamma)
    c2, curv, mS2 = radial(lam, fl, Lam2, gamma)
    vals = list(mg.values()) + [curv, c2]
    if not all(np.isfinite(vals)):
        return -10.0
    if ret:
        return min(vals), mg, c2, curv, mS2, lam
    return min(vals)

rng = np.random.default_rng(11)

def search(gamma, floor_rng, Lw_rng, n=6000, label=""):
    best = (-1e9, None)
    for _ in range(n):
        p = [rng.uniform(1.0, 7.0), rng.uniform(0, np.pi / 2), rng.uniform(0, np.pi / 2), rng.uniform(-2, 2),
             np.exp(rng.uniform(np.log(floor_rng[0]), np.log(floor_rng[1]))), rng.uniform(*Lw_rng)]
        v = F_of(p, gamma)
        if v > best[0]:
            best = (v, p)
    # local refinement from the best few
    p0 = best[1]
    bounds_fix = lambda q: [q[0], q[1], q[2], q[3], min(max(q[4], floor_rng[0]), floor_rng[1]), min(max(q[5], Lw_rng[0]), Lw_rng[1])]
    res = minimize(lambda q: -F_of(bounds_fix(q), gamma), p0, method="Nelder-Mead",
                   options={"maxiter": 4000, "xatol": 1e-6, "fatol": 1e-9})
    q = bounds_fix(res.x)
    out = F_of(q, gamma, ret=True)
    print("%s gamma=%.3f floor in %s, L/w in %s: best F = %.5f at s=%.3f l=%s floor=%.3f L/w=%.2f mS2=%.2f" % (
        label, gamma, floor_rng, Lw_rng, out[0], q[0], np.round(out[5], 3), q[4], q[5], out[4]))
    print("      margins %s, c2=%.4f, curv=%.4f" % ({k: round(v, 4) for k, v in out[1].items()}, out[2], out[3]))
    return out, q

if __name__ == "__main__":
    print("=== gamma = 0: global search over ratios, l0, s; DM floor and Lambda/w ranges ===")
    for fr in ((0.01, 0.05), (0.05, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 4.0)):
        for lr in ((5, 10), (10, 12), (12, 30)):
            search(0.0, fr, lr, n=3000)
