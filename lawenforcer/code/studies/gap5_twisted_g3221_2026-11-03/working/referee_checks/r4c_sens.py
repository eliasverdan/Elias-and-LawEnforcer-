"""Referee check R4c/R5: (a) structure of the strict lattice, kt = 3k - 2k3 (mod 6); (b) every two-loop solution with
g_s <= 1.5 near M_s; (c) sensitivity of the windows to alpha_s (+-1 sigma) and to an MS-bar -> DR-bar conversion at
the matching scale. Own code (paths() as in r4_rge.py). Run: python -B r4c_sens.py > r4c_sens_output.txt"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import math, itertools
from fractions import Fraction as Fr
import numpy as np

def cond_K(kt): return (Fr(3, 2) * kt) % 1 == Fr(1, 2)
def cond_Q(kt, k): return (Fr(3, 2) * kt + Fr(k, 2)) % 1 == 0
def cond_R(k3, kt): return (Fr(k3, 3) + Fr(2, 3) * kt) % 1 == 0
def maxfloor(k3, k, kt):
    hu = lambda bl: Fr(3, 8) * bl * bl / kt
    return max(hu(2) + Fr(2, k + 2), Fr(3, 2 * (k + 2)), Fr(4, 3) / (k3 + 3) + Fr(3, 4 * (k + 2)) + hu(Fr(1, 3)),
               Fr(3, 4 * (k + 2)) + hu(-1))
SETS = []
for k3, k, m in itertools.product(range(1, 25), range(2, 25), range(42)):
    kt = Fr(2 * m + 1, 3)
    if cond_K(kt) and maxfloor(k3, k, kt) <= 1:
        SETS.append((k3, k, kt, cond_Q(kt, k) and cond_R(k3, kt), cond_Q(kt, k)))
# (a) strict <=> k odd and kt in 3k - 2k3 + 6Z (over the whole Part-A range, floors aside)
ok = all((cond_K(kt) and cond_Q(kt, k) and cond_R(k3, kt)) ==
         (k % 2 == 1 and kt.denominator == 1 and (kt - (3 * k - 2 * k3)) % 6 == 0)
         for k3, k, m in itertools.product(range(1, 25), range(2, 25), range(42)) for kt in [Fr(2 * m + 1, 3)])
print('(a) strict <=> k odd and kt = 3k - 2k3 (mod 6):', ok)

K3 = np.array([s[0] for s in SETS], float); KK = np.array([s[1] for s in SETS], float)
KT = np.array([float(s[2]) for s in SETS]); STRICT = np.array([s[3] for s in SETS]); NOR = np.array([s[4] for s in SETS])
NS = len(SETS)

def run(als=0.1180, scheme_shift=False, label=''):
    Mt, MW = 172.57, 80.3692
    yt0 = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2_0 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY0 = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3_0 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    g1_0 = math.sqrt(5 / 3) * gY0
    bSM = np.array([41 / 10, -19 / 6, -7.0]); BSM = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
    dSM = np.array([17 / 10, 3 / 2, 2.0]); bLR = np.array([-7.0, -7 / 3, -7 / 3, 7.0])
    BLR = np.array([[-26, 9 / 2, 9 / 2, 1 / 2], [12, 80 / 3, 3, 27 / 2], [12, 3, 80 / 3, 27 / 2], [4, 81 / 2, 81 / 2, 115 / 2]])
    dLR = np.array([2.0, 1.5, 1.5, 0.5]); K1 = 1 / (16 * math.pi ** 2)
    def sm_rhs(Y):
        g = Y[..., :3]; yt = Y[..., 3:4]; G2 = g * g
        dg = g * G2 * (K1 * bSM + K1 * K1 * (G2 @ BSM.T - dSM * yt * yt))
        dyt = K1 * yt * (4.5 * yt * yt - 17 / 20 * G2[..., 0:1] - 9 / 4 * G2[..., 1:2] - 8 * G2[..., 2:3])
        return np.concatenate([dg, dyt], axis=-1)
    def lr_rhs(Y):
        g = Y[..., :4]; yt = Y[..., 4:5]; G2 = g * g
        dg = g * G2 * (K1 * bLR + K1 * K1 * (G2 @ BLR.T - dLR * yt * yt))
        dyt = K1 * yt * (4.5 * yt * yt - 8 * G2[..., 0:1] - 9 / 4 * G2[..., 1:2] - 9 / 4 * G2[..., 2:3] - 1 / 4 * G2[..., 3:4])
        return np.concatenate([dg, dyt], axis=-1)
    def rk4(f, Y, h):
        k1 = f(Y); k2 = f(Y + 0.5 * h * k1); k3 = f(Y + 0.5 * h * k2); k4 = f(Y + h * k3)
        return Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    NG, N1, N2 = 520, 2000, 4000
    mRg = np.exp(np.linspace(math.log(1e2), math.log(1e19), NG)); lm = np.log(mRg)
    h1 = ((lm - math.log(Mt)) / N1)[:, None]
    Y = np.tile([g1_0, g2_0, g3_0, yt0], (NG, 1))
    for _ in range(N1):
        Y = rk4(sm_rhs, Y, h1)
    a1, a2 = 4 * math.pi / Y[:, 0] ** 2, 4 * math.pi / Y[:, 1] ** 2
    Z = np.stack([Y[:, 2], Y[:, 1], Y[:, 1], np.sqrt(4 * math.pi / (2.5 * a1 - 1.5 * a2)), Y[:, 3]], axis=1)
    h2 = ((math.log(1e21) - lm) / N2)[:, None]
    L = lm[:, None] + h2 * np.arange(N2 + 1)[None, :]
    P = np.empty((NG, N2 + 1, 3)); P[:, 0] = 4 * math.pi / Z[:, [0, 1, 3]] ** 2
    for n in range(N2):
        Z = rk4(lr_rhs, Z, h2)
        P[:, n + 1] = 4 * math.pi / Z[:, [0, 1, 3]] ** 2
    if scheme_shift:      # string-side matching in DR-bar: 1/alpha_DR = 1/alpha_MS - C2(G)/(12 pi)
        P = P - np.array([3, 2, 0]) / (12 * math.pi)
    R3 = K3 / KK; RT = KT / KK
    G = np.full((NS, NG), np.nan); LU = np.full((NS, NG), np.nan); AU = np.full((NS, NG), np.nan)
    for j in range(NG):
        rho3 = P[j, :, 0] / P[j, :, 1]; rhot = P[j, :, 2] / P[j, :, 1]
        okj = (R3 > rho3[0]) & (R3 < rho3[-1])
        Ls = np.interp(R3[okj], rho3, L[j])
        G[okj, j] = np.interp(Ls, L[j], rhot) - RT[okj]; LU[okj, j] = Ls; AU[okj, j] = np.interp(Ls, L[j], P[j, :, 1])
    with np.errstate(invalid='ignore'):
        sc = ~np.isnan(G[:, :-1]) & ~np.isnan(G[:, 1:]) & (G[:, :-1] * G[:, 1:] <= 0)
    R = []
    for i, j in zip(*np.nonzero(sc)):
        g = G[i]; w = g[j] / (g[j] - g[j + 1]) if g[j] != g[j + 1] else 0.0
        lmr = lm[j] + w * (lm[j + 1] - lm[j]); Lu = LU[i, j] + w * (LU[i, j + 1] - LU[i, j])
        aL = AU[i, j] + w * (AU[i, j + 1] - AU[i, j])
        if Lu <= lmr:
            continue
        k3, k, kt = SETS[i][:3]
        gs = math.sqrt(4 * math.pi * k / aL)
        R.append(dict(k3=k3, k=k, kt=kt, mR=math.exp(lmr), mu=math.exp(Lu), gs=gs,
                      mism=math.log10(math.exp(Lu) / (5.27e17 * gs)), strict=SETS[i][3], noR=SETS[i][4]))
    win = lambda r, tol=0.3, gm=1.5: abs(r['mism']) <= tol and r['gs'] <= gm and r['mR'] >= 1e4
    f = lambda r: '(%d;%d,%d;%s) %+.3f g_s %.3f m_R %.2e' % (r['k3'], r['k'], r['k'], r['kt'], r['mism'], r['gs'], r['mR'])
    print('\n%s' % label)
    for rd, sel in (('strict', lambda r: r['strict']), ('noR', lambda r: r['noR']), ('noQR', lambda r: True)):
        print('   window %-6s: %s' % (rd, '; '.join(f(r) for r in R if sel(r) and win(r)) or 'EMPTY'))
    near = sorted([r for r in R if r['strict'] and r['gs'] <= 1.8 and abs(r['mism']) <= 0.6], key=lambda r: r['gs'])
    print('   strict, g_s <= 1.8, |mism| <= 0.6:', '; '.join(f(r) for r in near))
    return R

R0 = run(label='(c0) baseline (alpha_s 0.1180, MS-bar matching)')
pairs = sorted({(r['k3'], r['k']) for r in R0 if r['gs'] <= 1.5 and abs(r['mism']) <= 1.0})
print('\n(b) (k3, k) of all two-loop solutions with g_s <= 1.5 and |mism| <= 1.0 (any reading):', pairs)
pairs2 = sorted({(r['k3'], r['k']) for r in R0 if r['gs'] <= 1.5 and abs(r['mism']) <= 1.5})
print('    ... with |mism| <= 1.5:', pairs2)
run(als=0.1171, label='(c1) alpha_s = 0.1171 (-1 sigma)')
run(als=0.1189, label='(c2) alpha_s = 0.1189 (+1 sigma)')
run(scheme_shift=True, label='(c3) DR-bar couplings at the matching point')
