# Referee A: full checks of the gamma = 0 points that pass the STRICT criterion (refA_search3_gamma0_log.txt):
# window width along the scale line, ray profile, fixed-norm global optimisation, rival rays, lambda_S bound,
# loop-expansion parameters.
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from refA_cw import *
from refA_search2 import dm_gap
from refA_search3 import ray_margin
from refA_global import report_point

PTS = [(lab, tuple(float(x) for x in lam), fl, Lw) for lab, lam, fl, Lw in [
    ("S1: L/w=10 floor 2.0", (-0.246, 2.303, -1.167, -5.256), 2.0, 10.0),
    ("S2: L/w=10 floor 0.5", (0.026, -2.086, 1.172, -5.163), 0.5, 10.0),
]] + [(a, b, c, d) for a, b, c, d in [tuple(x) for x in (eval(s) for s in sys.argv[1:])]]

for label, lam, floor, Lw in PTS:
    lam = np.array(lam)
    base = lam / np.linalg.norm(lam[1:]); s0 = np.linalg.norm(lam[1:])
    win = []
    for s in np.arange(0.9 * s0, 1.1 * s0, 0.001 * s0):
        l = base * s
        if dm_gap(l) <= 0:
            continue
        mg = fixed_norm_margins(l, floor, Lw ** 2, 0.0)
        c2, curv, mS2 = radial(l, floor, Lw ** 2, 0.0)
        if all(np.isfinite(list(mg.values()))) and min(mg.values()) > 0 and c2 > 0 and curv > 0 \
                and ray_margin(l, floor, Lw, 0.0, c2) > 0:
            win.append(s)
    print("%s: strict gamma=0 window in |(lA,lB,lAB)| = %s; DM gap %.3f; expansion parameters colour %.2f weak %.2f mixed %.2f" % (
        label, ("[%.3f, %.3f] (rel. width %.2f%%)" % (win[0], win[-1], 100 * (win[-1] / win[0] - 1))) if win else "EMPTY",
        dm_gap(lam), lam[1] ** 2 * 9 / (16 * np.pi ** 2), lam[2] ** 2 * 20 / (16 * np.pi ** 2), lam[3] ** 2 * 6 / (16 * np.pi ** 2)))
    sys.stdout.flush()

rng = np.random.default_rng(1234)
for label, lam, floor, Lw in PTS:
    report_point(label, lam, floor, Lw, 0.0, rng, nstart=40)
    sys.stdout.flush()
