"""DMJ hand checks (main session, 11 Nov 2026), independent of structure_checks.py:
 1. the gap between the lightest and the next stabiliser-odd level of the inert decuplet at D5 (weight formula
    E(b,t) = -(3/8) lA b + (1/2) lB t - (3/16) lAB b t, w = 1), at the first winning points of P5;
 2. that 1_8 has no sextet part (so a sextet-norm portal cannot see the rank);
 3. the weight bookkeeping of the DM-compatible blocks: (10,1,3), (10,2,2), (10,3,1), (35,1,5).
Run: python hand_checks.py"""
import sys
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")


def E(b, t, lA, lB, lAB):
    return -3 / 8 * lA * b + 0.5 * lB * t - 3 / 16 * lAB * b * t


W = [(b, t) for b in (-2, -2 / 3, 2 / 3) for t in (1, 0, -1)]
print("1. Next-odd-level gaps (DM floor 0.05 w^2):")
for pat, s in (((1, 1, 1), 2.75), ((1, 0.5, 2), 2.35), ((1, 0.7, 0), 2.90)):
    lam = [-s * p for p in pat]
    ev = sorted(E(b, t, *lam) for b, t in W)
    print(f"   pattern {pat} s={s}: lightest {ev[0]:+.3f}, next {ev[1]:+.3f}, gap {ev[1]-ev[0]:.3f} = "
          f"{(ev[1]-ev[0])/s:.3f} s; next mass {(0.05+ev[1]-ev[0])**0.5:.2f} w")

H = np.eye(8).reshape(4, 2, 4, 2)
sext = 0.25 * (H - H.transpose(2, 1, 0, 3) - H.transpose(0, 3, 2, 1) + H.transpose(2, 3, 0, 1))
print("2. Sextet part of 1_8, max |entry|:", np.abs(sext).max())

print("3. DM block of each multiplet (b = B-L, t = T3R, T3L range, Q = T3L + t + b/2):")
for name, b, t, T3Ls in (("(10,1,3)", -2, 1, [0]), ("(10,2,2)", -2, 0.5, [0.5, -0.5]),
                         ("(10,3,1)", -2, 0, [1, 0, -1]), ("(35,1,5)", -4, 2, [0])):
    Qs = [T3L + t + b / 2 for T3L in T3Ls]
    print(f"   {name}: block (b={b}, t={t}), charges {Qs}, Y = t + b/2 = {t + b/2}; neutral member: {0 in Qs}")
