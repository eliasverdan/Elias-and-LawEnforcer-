# Referee A: the potential along the D5 ray, V(u), u = tr G / w^2, up to the S-condensation threshold u_max,
# for the gamma = 0 candidate C1 and for the note's gamma > 0 windows (DM floor 0.05). Is u = 1 the minimum of the ray?
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from refA_cw import *

def profile(label, lam, floor, Lw, gamma):
    E, mS2 = setup(lam, floor)
    c2, curv, _ = radial(lam, floor, Lw ** 2, gamma)
    umax = mS2 / abs(E.min())
    us = np.concatenate([np.linspace(0.05, 0.95, 19), np.linspace(0.95, umax * (1 - 1e-9), 400)])
    V = np.array([VD5_ray(u, lam, floor, Lw ** 2, gamma, c2) for u in us])
    V1 = VD5_ray(1.0, lam, floor, Lw ** 2, gamma, c2)
    k = int(np.argmin(V))
    # local maximum between 1 and umax
    sel = us > 1.0
    kmax = np.argmax(np.where(sel, V, -np.inf))
    print("%-48s c2=%.4f d2V/du2=%.4f u_max=%.4f | V(1)=%.6f, ray min V=%.6f at u=%.4f, barrier top %.6f at u=%.4f -> %s" % (
        label, c2, curv, umax, V1, V[k], us[k], V[kmax], us[kmax],
        "u=1 is the ray minimum" if abs(us[k] - 1) < 0.01 else "LOWER at the S-condensation edge"))

profile("C1 gamma=0 L/w=12 floor 0.5", (-0.01, -2.061, 1.062, -4.875), 0.5, 12.0, 0.0)
profile("C2 gamma=0 L/w=10 floor 1.0", (0.008, -2.257, 1.177, -5.3), 1.0, 10.0, 0.0)
for s in (2.35, 2.45, 2.55, 2.65, 2.75):
    profile("note (1,.5,2) gamma=b L/w=10 floor .05 s=%.2f" % s, (0.0, -s, -0.5 * s, -2 * s), 0.05, 10.0, B_SPEC)
for s in (2.75, 2.95, 3.2):
    profile("note (1,1,1) gamma=2b L/w=10 floor .05 s=%.2f" % s, (0.0, -s, -s, -s), 0.05, 10.0, 2 * B_SPEC)
for s in (2.9, 3.1, 3.3):
    profile("note (1,.7,0) gamma=b L/w=10 floor .05 s=%.2f" % s, (0.0, -s, -0.7 * s, 0.0), 0.05, 10.0, B_SPEC)
for s in (2.9, 3.5, 4.15):
    profile("note (1,.7,0) gamma=2b L/w=10 floor .05 s=%.2f" % s, (0.0, -s, -0.7 * s, 0.0), 0.05, 10.0, 2 * B_SPEC)
