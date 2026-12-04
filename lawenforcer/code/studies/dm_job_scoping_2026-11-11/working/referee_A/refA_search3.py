# Referee A: gamma = 0 (and gamma > 0) window search with the STRICTER criterion: in addition to the note's
# (fixed-norm margins vs E, S8, S-inv, rank-2 colour; c2 > 0; d2V/du2 > 0 at u = 1), require u = 1 to be the global
# minimum of V along the D5 ray on the whole non-condensing domain [0, u_max), u_max = mS2/|E_min|.
# Searches the full DM-compatible cone of the moment-map portal.
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from scipy.optimize import minimize
from refA_cw import *
from refA_search2 import dm_gap

def ray_margin(lam, floor, Lw, gamma, c2, nu=240):
    E, mS2 = setup(lam, floor)
    Lam2 = Lw ** 2
    umax = mS2 / abs(E.min())
    lower = np.linspace(0.0, 0.97, 60)
    upper = 1 + (umax - 1) * np.linspace(0.5, 1 - 1e-9, nu) if umax > 1 else np.array([])
    u = np.concatenate([lower, upper])
    m2 = mS2 + np.outer(u, E)
    if np.min(m2) <= 0:
        return -1.0
    VS = 2.0 / (64 * np.pi ** 2) * np.sum(m2 ** 2 * (np.log(m2 / Lam2) - 1.5), axis=1)
    V = -2 * c2 * u + (B_SPEC + gamma) * u ** 2 + VS
    m21 = mS2 + E
    V1 = -2 * c2 + (B_SPEC + gamma) + 2.0 / (64 * np.pi ** 2) * np.sum(m21 ** 2 * (np.log(m21 / Lam2) - 1.5))
    return np.min(V) - V1

def F3(p, gamma, floor, Lw, ret=False, w_ray=1000.0):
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
    rm = ray_margin(lam, floor, Lw, gamma, c2)
    allv = vals + [w_ray * rm]
    if ret:
        return min(allv), mg, c2, curv, mS2, lam, g, rm
    return min(allv)

rng = np.random.default_rng(31)

def best(gamma, floor, Lw, nrand=3000, nstart=5):
    pts = []
    for _ in range(nrand):
        p = rng.normal(size=4) * np.array([0.7, 3.0, 3.0, 4.0])
        pts.append((F3(p, gamma, floor, Lw), p))
    pts.sort(key=lambda x: -x[0])
    bestv = (-1e9, None)
    for v0, p0 in pts[:nstart]:
        res = minimize(lambda q: -F3(q, gamma, floor, Lw), p0, method="Nelder-Mead",
                       options={"maxiter": 3000, "xatol": 1e-7, "fatol": 1e-10})
        if -res.fun > bestv[0]:
            bestv = (-res.fun, res.x)
    return bestv

if __name__ == "__main__":
    gamma = float(sys.argv[1]) * B_SPEC if len(sys.argv) > 1 else 0.0
    print("gamma = %.4f (%.2f b); full DM-compatible cone; strict criterion incl. ray-global minimum" % (gamma, gamma / B_SPEC))
    for Lw in (5.0, 10.0, 12.0, 20.0, 30.0):
        for fl in (0.01, 0.05, 0.2, 0.5, 1.0, 2.0):
            v, q = best(gamma, fl, Lw)
            out = F3(q, gamma, fl, Lw, ret=True)
            if isinstance(out, tuple):
                print("L/w=%4.1f floor=%.2f: best F=%+.5f lam=%s mS2=%.2f DMgap=%.3f min margin=%.4f c2=%.4f curv=%.4f ray=%+.6f" % (
                    Lw, fl, v, np.round(out[5], 3), out[4], out[6], min(out[1].values()), out[2], out[3], out[7]), flush=True)
            else:
                print("L/w=%4.1f floor=%.2f: best F=%+.5f (no finite DM-compatible point)" % (Lw, fl, v), flush=True)
