"""E6 check: where does the SM quartic vanish with today's inputs, and what m_H would
lambda(Lambda)=0 imply at the scales of today's construction?

Two-loop SM RGEs (top Yukawa only), MS-bar, V = lambda (H^dag H - v^2/2)^2, m_H^2 = 2 lambda v^2.
Initial conditions at mu = M_t from Buttazzo et al. 2013 (arXiv:1307.3536), eqs. (60)-(64) style fits:
  lambda(M_t) = 0.12604 + 0.00206 (m_H - 125.15) - 0.00004 (M_t - 173.34)
  y_t(M_t)    = 0.93690 + 0.00556 (M_t - 173.34) - 0.00042 (alpha_s - 0.1184)/0.0007
  g2(M_t)     = 0.64779 + 0.00004 (M_t - 173.34) + 0.00011 (M_W - 80.384)/0.014
  gY(M_t)     = 0.35830 + 0.00011 (M_t - 173.34) - 0.00020 (M_W - 80.384)/0.014
  g3(M_t)     = 1.1666 + 0.00314 (alpha_s - 0.1184)/0.0007 - 0.00046 (M_t - 173.34)
Validation target: the record's instability scale 3.2e10 GeV (TCS l.97, quoted by Test QG-I).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

K = 1.0 / (16 * np.pi ** 2)


def beta(t, y):
    gY, g2, g3, yt, lam = y
    gY2, g22, g32, yt2 = gY ** 2, g2 ** 2, g3 ** 2, yt ** 2
    # one loop
    b_gY1 = 41.0 / 6.0 * gY ** 3
    b_g21 = -19.0 / 6.0 * g2 ** 3
    b_g31 = -7.0 * g3 ** 3
    b_yt1 = yt * (4.5 * yt2 - 17.0 / 12.0 * gY2 - 9.0 / 4.0 * g22 - 8.0 * g32)
    b_l1 = (24 * lam ** 2 - 6 * yt2 ** 2 + 3.0 / 8.0 * (2 * g22 ** 2 + (g22 + gY2) ** 2)
            + lam * (12 * yt2 - 9 * g22 - 3 * gY2))
    # two loop
    b_gY2 = gY ** 3 * (199.0 / 18.0 * gY2 + 4.5 * g22 + 44.0 / 3.0 * g32 - 17.0 / 6.0 * yt2)
    b_g22 = g2 ** 3 * (1.5 * gY2 + 35.0 / 6.0 * g22 + 12.0 * g32 - 1.5 * yt2)
    b_g32 = g3 ** 3 * (11.0 / 6.0 * gY2 + 4.5 * g22 - 26.0 * g32 - 2.0 * yt2)
    b_yt2 = yt * (-12 * yt2 ** 2 + yt2 * (131.0 / 16.0 * gY2 + 225.0 / 16.0 * g22 + 36 * g32 - 12 * lam)
                  + 6 * lam ** 2 + 1187.0 / 216.0 * gY2 ** 2 - 0.75 * gY2 * g22 + 19.0 / 9.0 * gY2 * g32
                  - 23.0 / 4.0 * g22 ** 2 + 9 * g22 * g32 - 108 * g32 ** 2)
    b_l2 = (-312 * lam ** 3 - 144 * lam ** 2 * yt2 + 36 * lam ** 2 * (3 * g22 + gY2) - 3 * lam * yt2 ** 2
            + lam * yt2 * (80 * g32 + 22.5 * g22 + 85.0 / 6.0 * gY2) - 73.0 / 8.0 * lam * g22 ** 2
            + 39.0 / 4.0 * lam * g22 * gY2 + 629.0 / 24.0 * lam * gY2 ** 2 + 30 * yt2 ** 3
            - 32 * g32 * yt2 ** 2 - 8.0 / 3.0 * gY2 * yt2 ** 2 - 9.0 / 4.0 * g22 ** 2 * yt2
            + 10.5 * g22 * gY2 * yt2 - 19.0 / 4.0 * gY2 ** 2 * yt2 + 305.0 / 16.0 * g22 ** 3
            - 289.0 / 48.0 * g22 ** 2 * gY2 - 559.0 / 48.0 * g22 * gY2 ** 2 - 379.0 / 48.0 * gY2 ** 3)
    return [K * b_gY1 + K ** 2 * b_gY2, K * b_g21 + K ** 2 * b_g22, K * b_g31 + K ** 2 * b_g32,
            K * b_yt1 + K ** 2 * b_yt2, K * b_l1 + K ** 2 * b_l2]


def init(Mt, mH, als, MW=80.3692):
    lam = 0.12604 + 0.00206 * (mH - 125.15) - 0.00004 * (Mt - 173.34)
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return [gY, g2, g3, yt, lam]


def lam_at(mu, Mt=172.57, mH=125.20, als=0.1180):
    y0 = init(Mt, mH, als)
    t0, t1 = np.log(Mt), np.log(mu)
    sol = solve_ivp(beta, (t0, t1), y0, rtol=1e-10, atol=1e-12)
    return sol.y[4, -1]


def zero_scale(Mt=172.57, mH=125.20, als=0.1180):
    f = lambda lt: lam_at(10 ** lt, Mt, mH, als)
    return 10 ** brentq(f, 8.0, 14.0)


print("Inputs: M_t = 172.57 +- 0.29 GeV (PDG 2024), m_H = 125.20 +- 0.11 GeV, alpha_s = 0.1180 +- 0.0009")
mu0 = zero_scale()
print("SM lambda(mu) = 0 at mu = %.3g GeV (record: 3.2e10; LMNY 3.3e10)" % mu0)
for Mt in (172.28, 172.57, 172.86):
    print("   M_t = %.2f: zero at %.3g GeV" % (Mt, zero_scale(Mt=Mt)))
for als in (0.1171, 0.1189):
    print("   alpha_s = %.4f: zero at %.3g GeV" % (als, zero_scale(als=als)))

scales = {"old v67 Lambda ~ 5e10": 5e10, "today m_R (LR CONSISTENT) 4.52e13": 4.52e13,
          "QG-I matching scale mu0 9.8e14": 9.8e14, "reduced Planck 2.435e18": 2.435e18}
print("\nlambda_SM at today's scales (central inputs):")
for k, mu in scales.items():
    print("   %-38s lambda = %+.5f" % (k, lam_at(mu)))

print("\nm_H implied by lambda_SM(Lambda) = 0 (SM-only running, central M_t, alpha_s):")
for k, mu in scales.items():
    mH = brentq(lambda m: lam_at(mu, mH=m), 100.0, 160.0)
    print("   %-38s m_H = %.1f GeV" % (k, mH))
print("\nM_t implied by lambda_SM(Lambda) = 0 at fixed m_H = 125.20:")
for k, mu in scales.items():
    Mt = brentq(lambda M: lam_at(mu, Mt=M), 160.0, 185.0)
    print("   %-38s M_t = %.2f GeV" % (k, Mt))
