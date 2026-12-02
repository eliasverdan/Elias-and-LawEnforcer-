"""rc5_sensitivity.py -- referee check R4 (sensitivity runs) and REPORT sec. 4 claims, with rc4's own code.
 - G-X: where the path reaches 1/alpha = 1, and which coupling;
 - G-asym: the 2D solve at (25;23,23) and (23;21,21) (m_R free, mu where aL = aR);
 - G-min, (S) sets only: which k appear among roots with |log10(mu/M_s)| <= 0.3;
 - the general-content lower bound on g_s at k = 5 and k = 7 (S) sets (from the B-fam maxima)."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import math, sys, io, contextlib
from fractions import Fraction as F
import numpy as np
buf = io.StringIO()
with contextlib.redirect_stdout(buf):          # import rc4's definitions without its printout or its long scans
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rc4_running.py')).read()
    head = src.split("PATHS = {}")[0]
    exec(compile(head, 'rc4_head', 'exec'))
print('m_R0 = %.5e' % MR0)
# G-X
XF = [(('20p', 1, 5), 1), (('20p', 5, 1), 1), (('35', 1, 1), 2), (('45', 1, 3), 1), (('45b', 1, 3), 1),
      (('45', 3, 1), 1), (('45b', 3, 1), 1)]
bX, BX = mv([F(4), F(2), F(2)], ps_reps, FAM, CONT['G-conj'] + XF)
CX = (np.array([float(x) for x in bX]), np.array([[float(x) for x in r] for r in BX]))
print('G-X b =', [str(x) for x in bX])
ts, ys = path(CX, MR0, 1e15, two=True)
A = AI(ys[:, :3])
i = next(i for i in range(len(ts)) if A[i].min() < 1.0 or not np.all(np.isfinite(A[i])))
print('G-X: min 1/alpha < 1 first at mu ~ %.3e; there 1/a4 %.3f 1/aL %.3f 1/aR %.3f' % (math.exp(ts[i]), *A[i]))
# G-asym 2D
CA = COEF['G-asym']
def cross(mR):
    ts, ys = path(CA, mR, 1e21)
    D = AI(ys[:, 2]) - AI(ys[:, 1])
    if D[0] <= 0:
        return None
    for j in range(len(ts) - 1):
        if D[j] * D[j + 1] <= 0:
            w = D[j] / (D[j] - D[j + 1])
            L = ts[j] + w * (ts[j + 1] - ts[j])
            a4 = AI(ys[j, 0]) + w * (AI(ys[j + 1, 0]) - AI(ys[j, 0]))
            aL = AI(ys[j, 1]) + w * (AI(ys[j + 1, 1]) - AI(ys[j, 1]))
            return L, a4, aL
    return None
for k4, k in ((25, 23), (23, 21)):
    g = lambda Lm: (lambda v: v[1] / k4 - v[2] / k)(cross(math.exp(Lm)))
    lo, hi = math.log(5e7), math.log(5e9)
    if g(lo) * g(hi) > 0:
        print('G-asym (%d;%d,%d): no sign change in [5e7, 5e9]' % (k4, k, k)); continue
    Lm = bis(g, lo, hi, 1e-6)
    L, a4, aL = cross(math.exp(Lm))
    gs = math.sqrt(4 * PI * k / aL)
    print('G-asym (%d;%d,%d): m_R %.3e mu %.4e g_s %.4f log10 %+.3f 1/a4 %.2f 1/aL %.2f' % (
        k4, k, k, math.exp(Lm), math.exp(L), gs, math.log10(math.exp(L) / (KAP * gs)), a4, aL))
# G-min (S) sets within 0.3
def S(k4, k):
    return (F(6, k4 + 4) + F(6, k + 2) <= 1 and F(12, k4 + 4) <= 1 and F(8, k4 + 4) + F(2, k + 2) <= 1)
ts, ys = path(COEF['G-min'], MR0)
ks = set()
for k4 in range(9, 100, 2):
    for k in range(5, 100, 2):
        if S(k4, k):
            for r in roots_on(ts, ys, k4, k):
                if abs(r[2]) <= 0.3:
                    ks.add(k)
print('G-min: k values among (S)-set roots with |log10| <= 0.3: min %d; all: %s' % (min(ks), sorted(ks)[:12]))
# general-content g_s lower bounds per k class from the B-fam maxima at MU_CAP (m_R = M_t)
tsb, ysb = path(COEF['B-fam'], Mt, MU_CAP)
a4m, aLm = AI(ysb[-1, 0]), AI(ysb[-1, 1])
for k, k4 in ((9, 9), (7, 15), (5, 39)):
    aL_max = min(aLm, (k / k4) * a4m)
    print('k = %d (k4 >= %d): 1/aL at a window point <= min(%.3f, (k/k4) x %.3f) = %.3f -> g_s >= %.4f' % (
        k, k4, aLm, a4m, aL_max, math.sqrt(4 * PI * k / aL_max)))
