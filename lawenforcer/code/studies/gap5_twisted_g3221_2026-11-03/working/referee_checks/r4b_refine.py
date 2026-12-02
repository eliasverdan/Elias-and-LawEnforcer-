"""Referee check R4b: refined two-loop solutions (finer RK4, secant in ln mR) for the window sets, non-window controls
and the four sets the script's solver missed; the one-loop exact values; sensitivity to the LR Yukawa term and to the
step size. Self-contained (own code, copied from r4_rge.py). Run: python -B r4b_refine.py > r4b_refine_output.txt"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import math
from fractions import Fraction as Fr
import numpy as np

Mt, als, MW = 172.57, 0.1180, 80.3692
yt0 = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
g2_0 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
gY0 = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
g3_0 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
g1_0 = math.sqrt(5 / 3) * gY0
A10, A20, A30 = (4 * math.pi / g ** 2 for g in (g1_0, g2_0, g3_0))
bSM = np.array([41 / 10, -19 / 6, -7.0]); BSM = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
dSM = np.array([17 / 10, 3 / 2, 2.0])
bLR = np.array([-7.0, -7 / 3, -7 / 3, 7.0])
BLR = np.array([[-26, 9 / 2, 9 / 2, 1 / 2], [12, 80 / 3, 3, 27 / 2], [12, 3, 80 / 3, 27 / 2], [4, 81 / 2, 81 / 2, 115 / 2]])
K1 = 1 / (16 * math.pi ** 2)
KAP, MNU, VEV = 5.27e17, 0.05e-9, 246.22
LMAX = math.log(1e21)

def sm_rhs(Y):
    g = Y[..., :3]; yt = Y[..., 3:4]; G2 = g * g
    dg = g * G2 * (K1 * bSM + K1 * K1 * (G2 @ BSM.T - dSM * yt * yt))
    dyt = K1 * yt * (4.5 * yt * yt - 17 / 20 * G2[..., 0:1] - 9 / 4 * G2[..., 1:2] - 8 * G2[..., 2:3])
    return np.concatenate([dg, dyt], axis=-1)
def lr_rhs(Y, dLR, ycoef):
    g = Y[..., :4]; yt = Y[..., 4:5]; G2 = g * g
    dg = g * G2 * (K1 * bLR + K1 * K1 * (G2 @ BLR.T - dLR * yt * yt))
    dyt = K1 * yt * (ycoef * yt * yt - 8 * G2[..., 0:1] - 9 / 4 * G2[..., 1:2] - 9 / 4 * G2[..., 2:3] - 1 / 4 * G2[..., 3:4])
    return np.concatenate([dg, dyt], axis=-1)
def rk4(f, Y, h, *args):
    k1 = f(Y, *args); k2 = f(Y + 0.5 * h * k1, *args); k3 = f(Y + 0.5 * h * k2, *args); k4 = f(Y + h * k3, *args)
    return Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

def solve_at(lmR, r3, N1, N2, dLR, ycoef):
    """for each trajectory: LR path from mR; first point where a3/aL = r3; returns (L*, aL*, at*)."""
    M = len(lmR)
    h1 = ((lmR - math.log(Mt)) / N1)[:, None]
    Y = np.tile([g1_0, g2_0, g3_0, yt0], (M, 1))
    for _ in range(N1):
        Y = rk4(lambda y: sm_rhs(y), Y, h1)
    a1, a2 = 4 * math.pi / Y[:, 0] ** 2, 4 * math.pi / Y[:, 1] ** 2
    Z = np.stack([Y[:, 2], Y[:, 1], Y[:, 1], np.sqrt(4 * math.pi / (2.5 * a1 - 1.5 * a2)), Y[:, 3]], axis=1)
    h2 = ((LMAX - lmR) / N2)[:, None]
    Ls = np.full(M, np.nan); aLs = np.full(M, np.nan); ats = np.full(M, np.nan)
    prev = 4 * math.pi / Z[:, :4] ** 2
    fprev = prev[:, 0] - r3 * prev[:, 1]
    for n in range(N2):
        Z = rk4(lr_rhs, Z, h2, dLR, ycoef)
        cur = 4 * math.pi / Z[:, :4] ** 2
        fcur = cur[:, 0] - r3 * cur[:, 1]
        hit = np.isnan(Ls) & (fprev * fcur <= 0)
        if hit.any():
            w = fprev[hit] / (fprev[hit] - fcur[hit])
            Ls[hit] = lmR[hit] + h2[hit, 0] * (n + w)
            aLs[hit] = prev[hit, 1] + w * (cur[hit, 1] - prev[hit, 1])
            ats[hit] = prev[hit, 3] + w * (cur[hit, 3] - prev[hit, 3])
        prev, fprev = cur, fcur
    return Ls, aLs, ats

def refine(sets, brackets, N1=3000, N2=6000, dLR=np.array([2.0, 1.5, 1.5, 0.5]), ycoef=4.5, it=14):
    r3 = np.array([s[0] / s[1] for s in sets]); rt = np.array([float(s[2]) / s[1] for s in sets])
    a = np.log(np.array([b[0] for b in brackets])); b = np.log(np.array([b[1] for b in brackets]))
    def G(l):
        L, aL, at = solve_at(l, r3, N1, N2, dLR, ycoef)
        return at / aL - rt, L, aL
    ga, _, _ = G(a); gb, _, _ = G(b)
    if np.any(ga * gb > 0):
        raise SystemExit('bracket without a sign change: %s' % [sets[i] for i in np.nonzero(ga * gb > 0)[0]])
    for _ in range(it):                      # Illinois regula falsi on all sets at once
        c = b - gb * (b - a) / (gb - ga)
        gc, Lc, aLc = G(c)
        side = gc * gb < 0                   # root between b and c
        a = np.where(side, b, a); ga = np.where(side, gb, 0.5 * ga)
        b, gb = c, gc
        if np.all(np.abs(gc) < 1e-11):
            break
    out = []
    for i, s in enumerate(sets):
        k3, k, kt = s
        mR, mu, aL = math.exp(c[i]), math.exp(Lc[i]), aLc[i]
        gs = math.sqrt(4 * math.pi * k / aL)
        out.append(dict(mR=mR, mu=mu, gs=gs, mism=math.log10(mu / (KAP * gs)), ynu=math.sqrt(2 * MNU * mR) / VEV,
                        res=gc[i]))
    return out

# one loop, exact, from the invariants I1 = a3 + at and I2 = a3 - 3 aL
p = 1 / (2 * math.pi)
I10, I20 = A30 + 2.5 * A10 - 1.5 * A20, A30 - 3 * A20
def one_loop(k3, k, kt):
    kt = float(kt)
    y = (I20 * (k3 + kt) - I10 * (k3 - 3 * k)) / (p * (2.5 * (k3 + kt) - 8 * (k3 - 3 * k)))
    A = (I20 - 2.5 * p * y) / (k3 - 3 * k)
    x = (k3 * A - A30) / (7 * p)
    gs = math.sqrt(4 * math.pi / A)
    return Mt * math.exp(x), Mt * math.exp(y), gs, math.log10(Mt * math.exp(x) / (KAP * gs))

targets = [((8, 7, Fr(25, 3)), (1e5, 2e5)), ((8, 7, Fr(9)), (8e3, 2e4)), ((8, 7, Fr(23, 3)), (1e6, 2e6)),
           ((9, 8, Fr(23, 3)), (1e8, 2e8)), ((10, 9, Fr(7)), (2e10, 5e10)), ((12, 11, Fr(9)), (2e10, 5e10)),
           ((16, 15, Fr(7)), (2e15, 4e15)), ((8, 7, Fr(5)), (2e10, 5e10)), ((8, 7, Fr(7)), (1e7, 3e7)),
           ((19, 18, Fr(5)), (1.2e18, 2.0e18)), ((20, 19, Fr(17, 3)), (8e17, 1.4e18)), ((23, 22, Fr(7)), (6e17, 9.4e17)),
           ((24, 23, Fr(23, 3)), (4e17, 7e17)), ((3, 3, Fr(3)), (2e10, 5e10))]
sets = [t[0] for t in targets]; br = [t[1] for t in targets]
base = refine(sets, br)
fine = refine(sets, br, N1=6000, N2=12000)
full = refine(sets, br, dLR=np.array([4.0, 3.0, 3.0, 1.0]))
print('refined two-loop solutions (RK4 3000+6000 steps; check 6000+12000; Yukawa variant = full bidoublet coupling)')
print('%-18s %10s %10s %7s %6s %9s %8s | %9s %9s | %8s | one loop: mu, mR, mism' % (
    'set', 'mu', 'M_s', 'mism', 'g_s', 'm_R', 'y_nu', 'd(mism)st', 'dlog mR st', 'd(mism)Y'))
for s, r, f, y in zip(sets, base, fine, full):
    mu1, mR1, gs1, mism1 = one_loop(*s)
    print('(%2d;%2d,%2d; kt %4s) %10.3e %10.3e %+7.3f %6.3f %9.3e %8.2e | %+9.1e %+9.1e | %+8.4f | %.2e %.2e %+.2f'
          % (s[0], s[1], s[1], s[2], r['mu'], KAP * r['gs'], r['mism'], r['gs'], r['mR'], r['ynu'],
             f['mism'] - r['mism'], math.log10(f['mR'] / r['mR']), y['mism'] - r['mism'], mu1, mR1, mism1))
print('max |residual| of the root condition:', max(abs(r['res']) for r in base))
