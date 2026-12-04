# Referee A: the gamma = 0 candidate windows found in the full DM-compatible cone (refA_search2_log.txt):
# (1) window width in the portal scale s at fixed ratios (the note's own criterion), (2) global checks.
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from refA_cw import *
from refA_search2 import dm_gap
from refA_global import report_point

CANDS = [
    ("C1: L/w=12, floor 0.5", (-0.01, -2.061, 1.062, -4.875), 0.5, 12.0),
    ("C2: L/w=10, floor 1.0", (0.008, -2.257, 1.177, -5.3), 1.0, 10.0),
]
for label, lam, floor, Lw in CANDS:
    lam = np.array(lam)
    base = lam / np.linalg.norm(lam[1:])
    s0 = np.linalg.norm(lam[1:])
    win = []
    for s in np.arange(0.85 * s0, 1.15 * s0, 0.002 * s0):
        l = base * s
        if dm_gap(l) <= 0:
            continue
        mg = fixed_norm_margins(l, floor, Lw ** 2, 0.0)
        c2, curv, mS2 = radial(l, floor, Lw ** 2, 0.0)
        if all(np.isfinite(list(mg.values()))) and min(mg.values()) > 0 and c2 > 0 and curv > 0:
            win.append(s)
    if win:
        print("%s: gamma=0 window in |(lA,lB,lAB)| = [%.3f, %.3f] (relative width %.2f%%), centre %.3f" % (
            label, win[0], win[-1], 100 * (win[-1] / win[0] - 1), s0))
    else:
        print("%s: no window on the scale line" % label)
    # loop-expansion parameters at the candidate
    print("    lambda^2 I/16pi^2: colour %.2f, weak %.2f, mixed %.2f" % (
        lam[1] ** 2 * 9 / (16 * np.pi ** 2), lam[2] ** 2 * 20 / (16 * np.pi ** 2), lam[3] ** 2 * 6 / (16 * np.pi ** 2)))
    sys.stdout.flush()

rng = np.random.default_rng(99)
for label, lam, floor, Lw in CANDS:
    report_point(label, lam, floor, Lw, 0.0, rng, nstart=30)
    sys.stdout.flush()
