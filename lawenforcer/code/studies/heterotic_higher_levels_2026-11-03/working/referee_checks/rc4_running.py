"""rc4_running.py -- referee check R4 (Test HG-L). Independent running: own group theory (Young/hook formulas), own
Machacek-Vaughn two-loop coefficients, own fixed-step RK4 in t = ln mu (no scipy), own root finder (grid + bisection
on the RK4 path, re-integrated), plus one-loop closed forms. SM inputs: the record's MS-bar values at M_t (same
formulas as the engine; they are data, not method)."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import math
from fractions import Fraction as F
import numpy as np

PI = math.pi
K = 1.0 / (16 * PI * PI)
# ------------------------------------------------ inputs (record formulas)
Mt, als, MW = 172.57, 0.1180, 80.3692
yt0 = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
g2_0 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
gY0 = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
g3_0 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
g1_0 = math.sqrt(5 / 3) * gY0

# ------------------------------------------------ group theory
def young(l):
    a, b, c = l
    return (a + b + c, b + c, c)
def c2_4(l):
    rows = young(l); n = sum(rows)
    return F(1, 2) * (4 * n - F(n * n, 4) + sum(r * (r - 2 * i + 1) for i, r in enumerate(rows, 1)))
def dim_4(l):
    rows = [r for r in young(l) if r > 0]
    if not rows:
        return 1
    cols = [sum(1 for r in rows if r > j) for j in range(rows[0])]
    num = den = 1
    for i, r in enumerate(rows):
        for j in range(r):
            num *= 4 + j - i; den *= (r - j - 1) + (cols[j] - i - 1) + 1
    return num // den
LAB = {'1': (0, 0, 0), '4': (1, 0, 0), '4b': (0, 0, 1), '10': (2, 0, 0), '10b': (0, 0, 2), '15': (1, 0, 1),
       '20p': (0, 2, 0), '35': (4, 0, 0), '35b': (0, 0, 4), '45': (2, 1, 0), '45b': (0, 1, 2), '6': (0, 1, 0)}
def rep4(r):
    l = LAB[r]; d = dim_4(l); c = c2_4(l)
    return d, d * c / 15, c
def rep2(dim):
    j = F(dim - 1, 2)
    return dim, dim * j * (j + 1) / 3, j * (j + 1)

def mv(groups_c2, reps, fermions, scalars):
    """Machacek-Vaughn: fermions Weyl, scalars complex. reps(f) -> list of (dim, T, C2) per factor."""
    n = len(groups_c2)
    b = np.array([-F(11, 3) * c for c in groups_c2], dtype=object)
    B = np.zeros((n, n), dtype=object)
    for a in range(n):
        B[a, a] = -F(34, 3) * groups_c2[a] ** 2
    for kind, lst in (('F', fermions), ('S', scalars)):
        for f, m in lst:
            data = reps(f)
            for a in range(n):
                S2 = data[a][1]
                for c in range(n):
                    if c != a:
                        S2 *= data[c][0]
                if kind == 'F':
                    b[a] += m * F(2, 3) * S2
                    B[a, a] += m * (2 * data[a][2] + F(10, 3) * groups_c2[a]) * S2
                else:
                    b[a] += m * F(1, 3) * S2
                    B[a, a] += m * (4 * data[a][2] + F(2, 3) * groups_c2[a]) * S2
                for c in range(n):
                    if c != a:
                        B[a, c] += m * (2 if kind == 'F' else 4) * data[c][2] * S2
    return b, B

def ps_reps(f):
    r4, dL, dR = f
    return [rep4(r4), rep2(dL), rep2(dR)]
FAM = [(('4', 2, 1), 3), (('4b', 1, 2), 3)]
PHI, DR, DL, DBR, DBL = (('1', 2, 2), 1), (('10', 1, 3), 1), (('10b', 3, 1), 1), (('10b', 1, 3), 1), (('10', 3, 1), 1)
CONT = {'G-min': [PHI, DR, DL], 'G-conj': [PHI, DR, DL, DBR, DBL], 'G-asym': [PHI, DR], 'B-fam': []}
COEF = {}
for nm, sc in CONT.items():
    b, B = mv([F(4), F(2), F(2)], ps_reps, FAM, sc)
    COEF[nm] = (np.array([float(x) for x in b]), np.array([[float(x) for x in row] for row in B]))
    print('%-7s b = %s  B = %s' % (nm, [str(x) for x in b], [[str(x) for x in row] for row in B]))

# SM check of the MV routine (U1 entries: charge Y*sqrt(3/5) -> T = Y^2*3/5, C2 = same)
def sm_reps(f):
    y, dL, d3 = f
    t3 = {1: (1, F(0), F(0)), 3: (3, F(1, 2), F(4, 3))}[d3]
    q = y * y * F(3, 5)
    return [(1, q, q), rep2(dL), t3]
SMF = [((F(1, 6), 2, 3), 3), ((F(-2, 3), 1, 3), 3), ((F(1, 3), 1, 3), 3), ((F(-1, 2), 2, 1), 3), ((F(1), 1, 1), 3)]
bS, BS = mv([F(0), F(2), F(3)], sm_reps, SMF, [((F(1, 2), 2, 1), 1)])
print('SM b =', [str(x) for x in bS], ' B =', [[str(x) for x in r] for r in BS])
bSM = np.array([float(x) for x in bS]); BSM = np.array([[float(x) for x in r] for r in BS])
YSM = np.array([17 / 10, 3 / 2, 2.0])

def rhs_sm(y, two=True):
    g = y[:3]; yt = y[3]; G2 = g * g
    corr = K * (BSM @ G2 - YSM * yt * yt) if two else 0.0
    dg = K * g * G2 * (bSM + corr)
    dyt = K * yt * (4.5 * yt * yt - 17 / 20 * G2[0] - 9 / 4 * G2[1] - 8 * G2[2])
    return np.append(dg, dyt)
def rhs_ps(y, C, two=True, yuk=1.5):
    b, B = C
    g = y[:3]; yt = y[3]; G2 = g * g
    corr = K * (B @ G2 - yuk * yt * yt) if two else 0.0
    dg = K * g * G2 * (b + corr)
    dyt = K * yt * (4.5 * yt * yt - 45 / 4 * G2[0] - 9 / 4 * G2[1] - 9 / 4 * G2[2])
    return np.append(dg, dyt)
def rk4(f, y, t0, t1, h=0.004):
    n = max(1, int(math.ceil(abs(t1 - t0) / h))); hh = (t1 - t0) / n
    ts = [t0]; ys = [y.copy()]
    for i in range(n):
        k1 = f(y); k2 = f(y + hh / 2 * k1); k3 = f(y + hh / 2 * k2); k4 = f(y + hh * k3)
        y = y + hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        ts.append(t0 + (i + 1) * hh); ys.append(y.copy())
    return np.array(ts), np.array(ys)
AI = lambda g: 4 * PI / g ** 2
Y0 = np.array([g1_0, g2_0, g3_0, yt0])
def sm_at(mu, two=True):
    return rk4(lambda y: rhs_sm(y, two), Y0, math.log(Mt), math.log(mu))[1][-1]
def up(ysm):
    g1, g2, g3, yt = ysm
    return np.array([g3, g2, 1 / math.sqrt((5 / 3) / g1 ** 2 - (2 / 3) / g3 ** 2), yt])
def bis(f, a, b, tol=1e-11):
    fa = f(a)
    for _ in range(200):
        m = 0.5 * (a + b); fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
        if b - a < tol:
            break
    return 0.5 * (a + b)
# m_R0
for two in (True, False):
    f = lambda L: (lambda y: AI(y[2]) - AI(y[1]))(up(sm_at(math.exp(L), two)))
    L0 = bis(f, math.log(1e10), math.log(1e16), 1e-9)
    y = up(sm_at(math.exp(L0), two))
    print('m_R0 (%s loops) = %.5e GeV; gL = gR = %.6f; 1/a4 %.4f, 1/aL %.4f' % ('2' if two else '1', math.exp(L0), y[1],
                                                                             AI(y[0]), AI(y[1])))
    if two:
        MR0 = math.exp(L0)
# one-loop closed-form m_R0
a1, a2, a3 = AI(g1_0), AI(g2_0), AI(g3_0)
D0 = 5 / 3 * a1 - 2 / 3 * a3 - a2
slope = (5 / 3 * 41 / 10 + 2 / 3 * 7 + 19 / 6) / (2 * PI)
print('one-loop closed form: m_R0 = %.4e GeV' % (Mt * math.exp(D0 / slope)))

KAP, CAP, TOL = 5.27e17, 1.5, 0.3
MU_CAP = 10 ** TOL * KAP * CAP
def path(C, mR, mu1=1e21, two=True, yuk=1.5):
    y0 = up(sm_at(mR, two))
    return rk4(lambda y: rhs_ps(y, C, two, yuk), y0, math.log(mR), math.log(mu1))
def roots_on(ts, ys, k4, k):
    A4, AL = AI(ys[:, 0]), AI(ys[:, 1])
    Fv = A4 / k4 - AL / k
    out = []
    for i in range(len(ts) - 1):
        if Fv[i] * Fv[i + 1] < 0:
            w = Fv[i] / (Fv[i] - Fv[i + 1])
            L = ts[i] + w * (ts[i + 1] - ts[i])
            aL = AL[i] + w * (AL[i + 1] - AL[i]); a4 = A4[i] + w * (A4[i + 1] - A4[i])
            gs = math.sqrt(4 * PI * k / aL)
            out.append((math.exp(L), gs, math.log10(math.exp(L) / (KAP * gs)), a4, aL))
    return out
PATHS = {}
for nm in ('G-min', 'G-conj'):
    PATHS[nm] = path(COEF[nm], MR0)
    ts, ys = PATHS[nm]
    print('%s at m_R0: 1/a4 %.4f 1/aL %.4f 1/aR %.4f; at 1e18: 1/a4 %.3f 1/aL %.3f' % (
        nm, AI(ys[0, 0]), AI(ys[0, 1]), AI(ys[0, 2]), *[AI(np.interp(math.log(1e18), ts, ys[:, i])) for i in (0, 1)]))
targets = [('G-min', 11, 9), ('G-min', 17, 13), ('G-min', 19, 15), ('G-min', 27, 21), ('G-min', 11, 11),
           ('G-min', 13, 9), ('G-conj', 13, 9), ('G-conj', 11, 9), ('G-conj', 17, 11), ('G-conj', 11, 11)]
print('roots (mu, g_s, log10(mu/M_s), 1/a4, 1/aL), two loops, own RK4:')
for nm, k4, k in targets:
    ts, ys = PATHS[nm]
    for r in roots_on(ts, ys, k4, k):
        print('  %-6s (%d;%d,%d): mu %.4e g_s %.4f log10 %+.3f 1/a4 %.2f 1/aL %.2f' % (nm, k4, k, k, *r))
# one-loop closed form from the two-loop m_R0 values
print('one-loop closed forms from two-loop values at m_R0:')
for nm, k4, k in targets[:6] + targets[6:]:
    b = COEF[nm][0]; ts, ys = PATHS[nm]
    a40, aL0 = AI(ys[0, 0]), AI(ys[0, 1])
    r4, rL = -b[0] / (2 * PI), -b[1] / (2 * PI)
    den = r4 - (k4 / k) * rL
    t = ((k4 / k) * aL0 - a40) / den if den != 0 else float('nan')
    if t > 0:
        aL1 = aL0 + rL * t; gs = math.sqrt(4 * PI * k / aL1); mu = MR0 * math.exp(t)
        print('  %-6s (%d;%d,%d): mu %.4e g_s %.4f log10 %+.3f' % (nm, k4, k, k, mu, gs, math.log10(mu / (KAP * gs))))
    else:
        print('  %-6s (%d;%d,%d): no root above m_R0 at one loop' % (nm, k4, k, k))

# full scan over ALL strict-K2 LR sets (not only (S)) in the decisive contents: any window point at g_s <= 1.5?
print('scan of every strict-K2 LR set (k4, k odd <= 99), decisive contents, own two-loop paths:')
for nm in ('G-min', 'G-conj'):
    ts, ys = PATHS[nm]
    best, win = None, []
    for k4 in range(1, 100, 2):
        for k in range(1, 100, 2):
            for r in roots_on(ts, ys, k4, k):
                if r[0] > MR0 and r[1] <= CAP and abs(r[2]) <= TOL:
                    win.append((k4, k, r))
                if best is None or r[1] < best[2][1]:
                    best = (k4, k, r)
    print('  %s: window points at the cap (any set): %s; least g_s of any root: %.4f at (%d;%d,%d) mu %.3e log10 %+.3f'
          % (nm, win or 'NONE', best[2][1], best[0], best[1], best[1], best[2][0], best[2][2]))
    # least g_s over roots with |log10| <= 0.3, all sets
    c = [(k4, k, r) for k4 in range(1, 100, 2) for k in range(1, 100, 2) for r in roots_on(ts, ys, k4, k)
         if abs(r[2]) <= TOL]
    m = min(c, key=lambda q: q[2][1])
    print('     least g_s with |log10| <= 0.3, all sets: %.4f at (%d;%d,%d)' % (m[2][1], m[0], m[1], m[1]))

# bound check, B-fam, own code; also m_R = M_t exactly, and one-loop closed form
print('bound check, B-fam, at MU_CAP = %.4e GeV:' % MU_CAP)
for mR in (Mt, 200.0, 1e4, 1e8, 1e12, MR0):
    ts, ys = path(COEF['B-fam'], mR, MU_CAP)
    print('  m_R %.4e: 1/a4 %.3f 1/aL %.3f (no Yukawa 2-loop term: %s)' % (
        mR, AI(ys[-1, 0]), AI(ys[-1, 1]),
        '%.3f %.3f' % tuple(AI(path(COEF['B-fam'], mR, MU_CAP, yuk=0.0)[1][-1, i]) for i in (0, 1))))
ysm = sm_at(MU_CAP)
print('  SM only to MU_CAP: 1/a3 %.3f 1/a2 %.3f' % (AI(ysm[2]), AI(ysm[1])))
Lc = math.log(MU_CAP / Mt)
print('  one loop closed form at m_R = M_t: 1/a4 %.3f, 1/aL %.3f' % (AI(g3_0) + 32 / 3 / (2 * PI) * Lc,
                                                                    AI(g2_0) + 10 / 3 / (2 * PI) * Lc))
for k in (9,):
    print('  cap needs 1/aL >= %.3f at k = 9; 1/a4 >= %.3f at k4 = 15, %.2f at k4 = 39' %
          (4 * PI * 9 / CAP ** 2, 4 * PI * 15 / CAP ** 2, 4 * PI * 39 / CAP ** 2))
