"""Auditor P, claim P3: independent one-loop re-run of the 16 Sep CCvS reproduction (SR/notes/step2_result.md) and of
CCM's original top-Yukawa estimate (hep-th/0610241 sec. 5.4, eqs. (5.27)-(5.29)).  Own code, scipy integration."""
import os, math
import numpy as np
from scipy.integrate import solve_ivp
PI = math.pi
K = 1 / (16 * PI ** 2)
out = []
def log(s):
    print(s, flush=True); out.append(s)

# step2 inputs at M_Z (as stated in step2_result.md): alpha_1^-1 = 59.02 (GUT), alpha_2^-1 = 29.58, alpha_3^-1 = 8.475
MZ = 91.1876
a_em, s2, als = 1 / 127.951, 0.23121, 0.1180
A = np.array([0.6 * (1 - s2) / a_em, s2 / a_em, 1 / als])
log('inputs at MZ: alpha^-1 = %s' % np.round(A, 3))
bsm = np.array([41 / 10, -19 / 6, -7.0])
bps = np.array([-31 / 3, -3.0, -7 / 3])        # (b4, bL, bR) composite = CCvS (7/3, 3, 31/3) in their sign convention

# one-loop two-scale fit, solved by root finding on the explicit running (not the closed linear formula)
from scipy.optimize import fsolve
def resid(x):
    s, u, aU = x                     # s = ln(mR/MZ), u = ln(Lam/mR)
    a = A - bsm * s / (2 * PI)       # SM at mR
    a4, aL, aR = a[2], a[1], 5 / 3 * a[0] - 2 / 3 * a[2]
    return [a4 - bps[0] * u / (2 * PI) - aU, aL - bps[1] * u / (2 * PI) - aU, aR - bps[2] * u / (2 * PI) - aU]
s, u, aU = fsolve(resid, [26, 4, 45])
mR, Lam, gU = MZ * math.exp(s), MZ * math.exp(s + u), math.sqrt(4 * PI / aU)
log('one-loop unification (composite): m_R = %.3e  Lambda = %.3e  g_U = %.4f   [record step2: 4.2e13, 2.4e15, 0.528; '
    'CCvS 1507.08161 Fig. 1: m_R = 4.25e13, Lambda ~ 2.5e15]' % (mR, Lam, gU))
# control: CCvS's own sign convention misread (b -> -b in the PS phase) must fail to unify sensibly
sb, ub, aUb = fsolve(lambda x: [r for r in (lambda s, u, aU: [
    (A - bsm * s / (2 * PI))[2] + bps[0] * u / (2 * PI) - aU, (A - bsm * s / (2 * PI))[1] + bps[1] * u / (2 * PI) - aU,
    5 / 3 * (A - bsm * s / (2 * PI))[0] - 2 / 3 * (A - bsm * s / (2 * PI))[2] + bps[2] * u / (2 * PI) - aU])(*x)],
    [26, 4, 45])
log('CONTROL (PS b with flipped sign): m_R = %.3e Lambda = %.3e (u = %.2f; the flip maps u -> -u, so Lambda < m_R: '
    'the control must fail to reproduce Lambda = 2.4e15): %s' %
    (MZ * math.exp(sb), MZ * math.exp(sb + ub), ub, not (abs(MZ * math.exp(sb + ub) / 2.4e15 - 1) < 0.2)))

# run-down: PS one loop with y_t(Lam) = g_U (pure 10, n = 1), lambda held at g_U^2 above m_R; SM one loop below
def f_ps(t, y, cps=5.5):
    g4, gL, gR, yt = y
    return [K * bps[0] * g4 ** 3, K * bps[1] * gL ** 3, K * bps[2] * gR ** 3,
            K * yt * (cps * yt ** 2 - 45 / 4 * g4 ** 2 - 9 / 4 * gL ** 2 - 9 / 4 * gR ** 2)]
def f_sm(t, y):
    g1, g2, g3, yt, lam = y
    gp2 = 0.6 * g1 ** 2
    return [K * bsm[0] * g1 ** 3, K * bsm[1] * g2 ** 3, K * bsm[2] * g3 ** 3,
            K * yt * (4.5 * yt ** 2 - 8 * g3 ** 2 - 2.25 * g2 ** 2 - 17 / 20 * g1 ** 2),
            K * (24 * lam ** 2 + 12 * lam * yt ** 2 - 6 * yt ** 4 - 3 * lam * (3 * g2 ** 2 + gp2)
                 + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + gp2) ** 2))]
def rundown(ytL, lamL, cps=5.5, mt=172.6):
    p = solve_ivp(f_ps, (math.log(Lam), math.log(mR)), [gU, gU, gU, ytL], args=(cps,), rtol=1e-10, atol=1e-12)
    g4, gL, gR, yt = p.y[:, -1]
    g1 = 1 / math.sqrt(0.6 / gR ** 2 + 0.4 / g4 ** 2)
    q = solve_ivp(f_sm, (math.log(mR), math.log(mt)), [g1, gL, g4, yt, lamL], rtol=1e-10, atol=1e-12)
    return q.y[:, -1]
y = rundown(gU, gU ** 2)
v = 246.22
yt, lam = y[3], y[4]
g3 = y[2]
as_mt = g3 ** 2 / (4 * PI)
mt_ms = yt * v / math.sqrt(2)
mt_proxy_MZ = mt_ms * (1 + 4 * 0.1180 / (3 * PI))
mt_proxy_mt = mt_ms * (1 + 4 * as_mt / (3 * PI))
mt_B = 173.34 + (yt - 0.93690 + 0.00042 * (0.1180 - 0.1184) / 0.0007) / 0.00556
mH = math.sqrt(2 * lam) * v
log('16 Sep re-run: y_t(m_t) = %.4f  lambda(m_t) = %.4f  m_H = sqrt(2 lam) v = %.1f   [record: 1.017, 0.26, 177]' %
    (yt, lam, mH))
log('   pole mass: proxy (1+4as/3pi) with as(MZ)=0.118: %.1f ; with as(m_t)=%.4f: %.1f ; Buttazzo (57) inversion: %.1f '
    '[record: 186]' % (mt_proxy_MZ, as_mt, mt_proxy_mt, mt_B))
log('   check: alpha_3^-1 at m_t from the run-down = %.3f vs input run up one loop %.3f' %
    (4 * PI / g3 ** 2, A[2] + 7 * math.log(172.6 / MZ) / (2 * PI)))

# CCM (hep-th/0610241) sec. 5.4: y_t(1e17) = 2g/sqrt3, g = 0.517 -> y_t(MZ) = 1.102 ; with y_nu = y_t: y_t = g -> 1.04
def ccm(yt17):
    # one-loop SM: gauge from PDG run up to 1e17, then y_t down to MZ
    t17 = math.log(1e17)
    gs = np.sqrt(4 * PI / (A - bsm * (t17 - math.log(MZ)) / (2 * PI)))
    q = solve_ivp(lambda t, y: [K * bsm[0] * y[0] ** 3, K * bsm[1] * y[1] ** 3, K * bsm[2] * y[2] ** 3,
                                K * y[3] * (4.5 * y[3] ** 2 - 8 * y[2] ** 2 - 2.25 * y[1] ** 2 - 17 / 20 * y[0] ** 2)],
                  (t17, math.log(MZ)), [gs[0], gs[1], gs[2], yt17], rtol=1e-10, atol=1e-12)
    return q.y[3, -1], gs
yA, gs = ccm(2 * 0.517 / math.sqrt(3))
yB, _ = ccm(0.517)
log('CCM check: g_i(1e17) one loop = %s (CCM use g = 0.517); y_t(MZ) from y_t(1e17) = 2g/sqrt3 = 0.597: %.3f [CCM: 1.102]; '
    'from y_t = g = 0.517 (y_nu = y_t): %.3f [CCM: ~1.04]' % (np.round(gs, 3), yA, yB))
log('   CCM masses in their convention m_t ~ y_t(MZ) v/sqrt2 (v = 245.6): %.1f and %.1f GeV (no pole conversion)' %
    (yA * 173.683, yB * 173.683))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'P_p3_ccvs_output.txt'), 'w') as fh:
    fh.write('\n'.join(out) + '\n')
