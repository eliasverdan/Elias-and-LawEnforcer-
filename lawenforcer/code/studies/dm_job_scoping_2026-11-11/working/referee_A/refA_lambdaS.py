# Referee A: S self-coupling needed for the inert vacuum: tree copositivity in the (H on D5, S along the DM state)
# plane, lambda_S > E_X^2 / (4 (b + gamma)); and with the one-loop curvature along D5 in place of 2(b + gamma),
# lambda_S > E_X^2 / (2 V_uu) [estimate]. Also u_max = 1 + floor/|E_X| (S-condensation threshold along D5).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from refA_cw import *
rows = [("(1,.5,2) g=b/2 s=2.35", (0, -2.35, -1.175, -4.7), 0.5),
        ("(1,.5,2) g=b s=2.35", (0, -2.35, -1.175, -4.7), 1.0), ("(1,.5,2) g=b s=2.75", (0, -2.75, -1.375, -5.5), 1.0),
        ("(1,.5,2) g=2b s=2.35", (0, -2.35, -1.175, -4.7), 2.0), ("(1,.5,2) g=2b s=3.40", (0, -3.4, -1.7, -6.8), 2.0),
        ("(1,1,1) g=2b s=2.75", (0, -2.75, -2.75, -2.75), 2.0), ("(1,1,1) g=2b s=3.20", (0, -3.2, -3.2, -3.2), 2.0),
        ("(1,.7,0) g=b s=2.90", (0, -2.9, -2.03, 0), 1.0), ("(1,.7,0) g=b s=3.30", (0, -3.3, -2.31, 0), 1.0),
        ("(1,.7,0) g=2b s=2.90", (0, -2.9, -2.03, 0), 2.0), ("(1,.7,0) g=2b s=4.15", (0, -4.15, -2.905, 0), 2.0)]
print("%-24s %7s %7s %8s %9s %10s %9s" % ("point (L/w=10, floor .05)", "E_X", "u_max", "V_uu", "tree l_S>", "1-loop l_S>", "V_uu/2b"))
for lab, lam, gf in rows:
    g = gf * B_SPEC
    E, mS2 = setup(lam, 0.05)
    c2, curv, _ = radial(lam, 0.05, 100.0, g)
    EX = E.min()
    print("%-24s %7.3f %7.4f %8.4f %9.2f %10.1f %9.3f" % (lab, EX, mS2 / abs(EX), curv, EX ** 2 / (4 * (B_SPEC + g)),
          EX ** 2 / (2 * curv) if curv > 0 else np.inf, curv / (2 * (B_SPEC + g))))
