# Referee A: map of the best gamma = 0 margin F over a (Lambda/w, DM floor) grid, maximising over the portal
# ratios, l0 and the scale s (multi-start Nelder-Mead). F > 0: D5 beats E, S8, S-inv, rank-2 colour at fixed norm,
# c2 > 0 and d2V/du2 > 0 at u = 1 (the note's criterion).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from scipy.optimize import minimize
from refA_search import F_of

rng = np.random.default_rng(5)

def best_F(Lw, floor, gamma=0.0, nrand=1500, nstart=4):
    pts = []
    for _ in range(nrand):
        p = [rng.uniform(1.0, 8.0), rng.uniform(0, np.pi / 2), rng.uniform(0, np.pi / 2), rng.uniform(-1.5, 1.5)]
        pts.append((F_of(p, gamma, floor=floor, Lw=Lw), p))
    pts.sort(key=lambda x: -x[0])
    best = (-1e9, None)
    for v0, p0 in pts[:nstart]:
        res = minimize(lambda q: -F_of(q, gamma, floor=floor, Lw=Lw), p0, method="Nelder-Mead",
                       options={"maxiter": 3000, "xatol": 1e-7, "fatol": 1e-10})
        if -res.fun > best[0]:
            best = (-res.fun, res.x)
    return best

if __name__ == "__main__":
    gamma = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
    Lws = [5.0, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0]
    floors = [0.01, 0.05, 0.2, 0.5, 0.7, 1.0, 1.5, 2.0]
    print("gamma = %.4f: best F (x1e3) over ratios, l0, s; rows Lambda/w, columns DM floor %s" % (gamma, floors))
    results = {}
    for Lw in Lws:
        row = []
        for fl in floors:
            v, q = best_F(Lw, fl, gamma)
            results[(Lw, fl)] = (v, q)
            row.append("%+8.2f" % (1e3 * v))
        print("L/w=%5.1f: %s" % (Lw, " ".join(row)), flush=True)
    print("\npositive cells (candidate gamma = 0 windows):")
    for (Lw, fl), (v, q) in results.items():
        if v > 0:
            out = F_of(q, gamma, floor=fl, Lw=Lw, ret=True)
            print("  L/w=%.1f floor=%.2f: F=%.5f s=%.3f lam=%s mS2=%.3f margins=%s c2=%.4f curv=%.4f" % (
                Lw, fl, v, q[0], np.round(out[5], 3), out[4], {k: round(x, 4) for k, x in out[1].items()}, out[2], out[3]))
