# Referee A: windows (extended criterion F4) and parameters of the verified gamma = 0 vacua X1, X2, S3.
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from refA_cw import *
from refA_search4 import F4
from refA_search2 import dm_gap
for lab, lam0, floor, Lw in (("X1", (0.017, -2.28, 1.201, -5.086), 1.0, 10.0), ("X2", (-0.006, 2.356, -1.223, -5.199), 2.0, 10.0),
                             ("S3", (0.011, -2.147, 1.147, -4.837), 1.0, 12.0)):
    lam0 = np.array(lam0); base = lam0 / np.linalg.norm(lam0[1:]); s0 = np.linalg.norm(lam0[1:])
    win = [s for s in np.arange(0.95 * s0, 1.05 * s0, 0.0005 * s0) if dm_gap(base * s) > 0 and F4(base * s, 0.0, floor, Lw) > 0]
    E, mS2 = setup(tuple(lam0), floor); EX = E.min(); Es = np.sort(E)
    c2, curv, _ = radial(tuple(lam0), floor, Lw ** 2, 0.0)
    print("%s: L/w=%.0f floor=%.1f (m_X=%.2f w) lam=%s mS2=%.2f E_X=%.3f DMgap=%.3f c2=%.4f d2V/du2=%.4f | F4 window %s | "
          "lambda^2 I/16pi^2 colour %.2f weak %.2f mixed %.2f | tree lambda_S > %.2f" % (
        lab, Lw, floor, np.sqrt(floor), np.round(lam0, 3), mS2, EX, Es[1] - Es[0], c2, curv,
        ("[%.4f, %.4f] rel. %.2f%%" % (win[0], win[-1], 100 * (win[-1] / win[0] - 1))) if win else "EMPTY",
        lam0[1] ** 2 * 9 / (16 * np.pi ** 2), lam0[2] ** 2 * 20 / (16 * np.pi ** 2), lam0[3] ** 2 * 6 / (16 * np.pi ** 2),
        EX ** 2 / (4 * B_SPEC)), flush=True)
