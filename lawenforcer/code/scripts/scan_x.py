"""Scan of the one Yukawa freedom the fibre menu leaves: x = y_nu^2 / y_t^2 (126-type (15,2,2) admixture).
Tree-level spectral relations at Lambda (top/nu dominance, PS-unified 10-type block gives x = 1 exactly):
   Y2 = 3 y_t^2 + y_nu^2 = 4 g^2               -> y_t(Lambda) = g sqrt(4/(3+x))
   lambda_SM(Lambda) = 4 g^2 (b - 2 e^2/d)/a^2 = 4 g^2 (3 - x^2)/(3 + x)^2   (singlet mixing included)
   lambda_SM(no mixing) = 4 g^2 b/a^2 = 4 g^2 (3 + x^2)/(3 + x)^2
Verified against the numerical potential at x = 1 (0.279 without, 0.139 with mixing).
"""
import numpy as np
from math import pi, sqrt, log
gU = 0.5281; mR, Lam = 4.23e13, 2.414e15
v = 246.22; mt = 172.6; alphas = 0.118
MZ = 91.1876; a1 = 0.6*(1-0.23121)*127.951; a2 = 0.23121*127.951; a3 = 1/0.118
bps = (-31/3, -3.0, -7/3); bsm = (41/10, -19/6, -7.0)
def rk4(f, y, t0, t1, n):
    h = (t1-t0)/n; t = t0
    for _ in range(n):
        k1 = f(t, y); k2 = f(t+h/2, y+h*k1/2); k3 = f(t+h/2, y+h*k2/2); k4 = f(t+h, y+h*k3)
        y = y + h*(k1+2*k2+2*k3+k4)/6; t += h
    return y
def run(x, lam_mode='mix'):
    yt0 = gU*sqrt(4/(3+x)); ynu0 = sqrt(x)*yt0
    lam0 = 4*gU**2*((3 - x**2) if lam_mode == 'mix' else (3 + x**2))/(3+x)**2
    def f_ps(t, s):
        g4, gL, gR, yt, ynu = s
        gauge_q = (45/4)*g4**2 + (9/4)*gL**2 + (9/4)*gR**2
        trH = 3*yt**2 + ynu**2
        return np.array([bps[0]*g4**3, bps[1]*gL**3, bps[2]*gR**3,
                         yt*(1.5*yt**2 + trH - gauge_q), ynu*(1.5*ynu**2 + trH - gauge_q)])/(16*pi**2)
    s = rk4(f_ps, np.array([gU, gU, gU, yt0, ynu0]), log(Lam), log(mR), 3000)
    g4, gL, gR, yt, ynu = s
    a1m = 0.6*(4*pi/gR**2) + 0.4*(4*pi/g4**2)
    def f_sm(t, s):
        g1, g2, g3, yt, lam = s
        gp2 = 0.6*g1**2
        return np.array([bsm[0]*g1**3, bsm[1]*g2**3, bsm[2]*g3**3,
                         yt*(4.5*yt**2 - 8*g3**2 - 2.25*g2**2 - 0.85*g1**2),
                         24*lam**2 + 12*lam*yt**2 - 6*yt**4 - 3*lam*(3*g2**2+gp2) + 0.375*(2*g2**4 + (g2**2+gp2)**2)])/(16*pi**2)
    sm = rk4(f_sm, np.array([sqrt(4*pi/a1m), gL, g4, yt, lam0]), log(mR), log(mt), 4000)
    ytm, lam = sm[3], sm[4]
    mtp = ytm*v/sqrt(2)*(1 + 4*alphas/(3*pi))
    mH = sqrt(2*lam)*v if lam > 0 else float('nan')
    return yt0, ynu0, lam0, ytm, mtp, lam, mH
print(" x=y_nu^2/y_t^2 | y_t(L) y_nu(L) | lam_SM(L) mix | y_t(m_t) | m_t pole | lam(m_t) | m_H  || no-mixing: lam_SM(L) m_H")
for x in [0.0, 0.5, 1.0, 1.5, sqrt(3), 1.9, 2.0, 2.5, 3.0]:
    yt0, ynu0, lam0, ytm, mtp, lam, mH = run(x, 'mix')
    _, _, lam0n, _, _, lamn, mHn = run(x, 'nomix')
    print(f" {x:5.3f}          | {yt0:.3f}  {ynu0:.3f}  | {lam0:+.4f}      | {ytm:.3f}    | {mtp:6.1f}   | {lam:+.4f}  | {mH:6.1f} ||   {lam0n:+.4f}   {mHn:6.1f}")
# find x giving m_H = 125.2 (with mixing)
lo, hi = 1.0, 3.0
for _ in range(60):
    mid = (lo+hi)/2
    (lo, hi) = (mid, hi) if run(mid, 'mix')[6] > 125.2 else (lo, mid)
x_star = lo
yt0, ynu0, lam0, ytm, mtp, lam, mH = run(x_star, 'mix')
print(f"\nm_H = 125.2 GeV requires x = y_nu^2/y_t^2 = {x_star:.3f} (y_nu/y_t = {sqrt(x_star):.3f}); then y_t(Lambda) = {yt0:.3f}, lambda_SM(Lambda) = {lam0:+.4f}, m_t(pole) = {mtp:.1f} GeV")
print("For reference: pure 10-type (fibre colour-diagonal) block is x = 1 exactly; x = sqrt(3) = 1.732 gives lambda_SM(Lambda) = 0.")
