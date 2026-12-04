# Referee A: the gamma = 0 point S3 (Lambda/w = 12, DM floor 1 w^2, lambda_B > 0) in detail:
# window along the portal scale (strict fast criterion), extended criterion of refA_search4, variable-norm global
# minimisation at the edges and the middle, lambda_S bound, loop parameters, DM spectrum.
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from refA_cw import *
from refA_search2 import dm_gap
from refA_search3 import ray_margin, F3
from refA_search4 import F4
from refA_varnorm import varnorm

lam0 = np.array([0.011, -2.147, 1.147, -4.837]); floor, Lw = 1.0, 12.0
base = lam0 / np.linalg.norm(lam0[1:]); s0 = np.linalg.norm(lam0[1:])
win = []
for s in np.arange(0.9 * s0, 1.1 * s0, 0.001 * s0):
    l = base * s
    if dm_gap(l) <= 0:
        continue
    if F3(l, 0.0, floor, Lw) > 0:
        win.append(s)
print("S3 strict-criterion window in |(lA,lB,lAB)|: [%.4f, %.4f] (rel. width %.2f%%), centre point %.4f" % (
    win[0], win[-1], 100 * (win[-1] / win[0] - 1), s0))
out = F4(lam0, 0.0, floor, Lw, ret=True)
print("S3 extended criterion (11 rivals + rays): F4 = %+.5f, min fixed-norm margin %.4f, D5-ray %+.2e, min rival-ray %+.4f" % (
    out[0], min(out[1][2:]), out[2], min(out[3])))
E, mS2 = setup(tuple(lam0), floor)
c2, curv, _ = radial(tuple(lam0), floor, Lw ** 2, 0.0)
EX = E.min(); Es = np.sort(E)
print("S3: mS2 = %.3f w^2, E_X = %.3f, next level gap %.3f w^2 (next odd mass %.3f w), c2 = %.4f, d2V/du2 = %.4f (tree 2b = %.3f)" % (
    mS2, EX, Es[1] - Es[0], np.sqrt(floor + Es[1] - Es[0]), c2, curv, 2 * B_SPEC))
print("S3: u_max = %.4f; lambda_S > E_X^2/(4b) = %.2f (tree); E_X^2/(2 V_uu) = %.0f (one-loop curvature estimate)" % (
    mS2 / abs(EX), EX ** 2 / (4 * B_SPEC), EX ** 2 / (2 * curv)))
print("S3: lambda^2 I/16pi^2: colour %.2f, weak %.2f, mixed %.2f" % (
    lam0[1] ** 2 * 9 / (16 * np.pi ** 2), lam0[2] ** 2 * 20 / (16 * np.pi ** 2), lam0[3] ** 2 * 6 / (16 * np.pi ** 2)))
sys.stdout.flush()
for s in (win[0] * 1.0005, 0.5 * (win[0] + win[-1]), win[-1] * 0.9995):
    varnorm("S3 scale %.4f" % s, tuple(base * s), floor, Lw, 0.0, nstart=40, seed=11)
