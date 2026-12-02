"""edit_b4_routes.py -- agent "editor", 28 Sep 2026 (pre-freeze drafting aid for protocol_v2.txt B4; not a frozen test).

The DISCRIMINATING rule of protocol_v2.txt (sec. 1.4) evaluates the reference model's proton-decay rate at the
maximal-rate point of its admissible parameter space: every dimensionless coupling <= 0.1 (|y y'| <= 1e-2), every
physical heavy mass (mass-matrix eigenvalue) in [M_low, Lambda], M_low = the card's heavy-state scale.
  route 1: one complex S_R with the F-invariant Yukawa (u^c e^c channel) and the F-violating Yukawa S_R^dag (Q Q),
           C = y y'/M_S^2, maximal at M_S = M_low;
  route 2: two fields mixed by an F-violating mass (I_SS, I_RR or I_LL); mass-eigenstate form
           C = y y' sin(th) cos(th) (1/M_1^2 - 1/M_2^2), maximal at th = pi/4, M_1 = M_low, M_2 = Lambda:
           C = (y y'/2)(1/M_low^2 - 1/Lambda^2).
  (The protocol referee's point mu^2 = M^2/2 with M = m_R puts the lighter eigenstate at m_R/sqrt2 < m_R, outside the
  admissible space; it is not used.)
Rate: Gamma(p -> e+ pi0) = [m_p/(32 pi f_pi^2)] alpha_H^2 A_R^2 (1 + D + F)^2 |C|^2 (sec. 2 D2 of the protocol).
Inputs: m_R = 4.51799e13 GeV, Lambda(MENU-LR, two loops) = 1.3527e15 GeV (NOTES/edit_numbers_run1_output.txt);
V-mu moves the heavy-state scale to 3 m_R (and m_R/3); V-MIN keeps the S fields in the content (masses free in R-PS).
"""
import math

HBAR, YR, PI = 6.582119569e-25, 3.15576e7, math.pi
mp, fpi, aH, AR, DF = 0.938272, 0.130, 0.0144, 1.25, 1.267
pref = mp / (32 * PI * fpi ** 2) * aH ** 2 * AR ** 2 * (1 + DF) ** 2
tau = lambda C: HBAR / (pref * C ** 2) / YR
mR, Lam = 4.51799e13, 1.3527e15
D7, THR = 2.4e34, 2.4e32

for lab, Ml in (('C0 (heavy states at m_R)', mR), ('V-mu x3 (heavy states at 3 m_R)', 3 * mR),
                ('V-mu /3 (heavy states at m_R/3)', mR / 3)):
    for yy in (1e-2, 1.0):
        C1 = yy / Ml ** 2
        C2 = yy / 2 * (1 / Ml ** 2 - 1 / Lam ** 2)
        t1, t2 = tau(C1), tau(C2)
        print('%-34s |y y\'| = %.0e: route 1 tau = %.3e yr ; route 2 tau = %.3e yr ; min = %.3e yr ; '
              'DISCRIMINATING (min < %.1e yr) = %s ; margin = %.0f'
              % (lab, yy, t1, t2, min(t1, t2), THR, min(t1, t2) < THR, THR / min(t1, t2)))
    b1 = math.sqrt(HBAR / (D7 * YR * pref)) * Ml ** 2
    b2 = b1 / (0.5 * (1 - (Ml / Lam) ** 2))
    print('%-34s D7 alone requires |y y\'| < %.2e (route 1) and < %.2e (route 2)' % (lab, b1, b2))
Mmax1 = (1e-2 / math.sqrt(HBAR / (THR * YR * pref))) ** 0.5
print('largest heavy-state scale that is DISCRIMINATING (route 1, |y y\'| = 1e-2): %.3e GeV = %.2f m_R' % (Mmax1, Mmax1 / mR))
print('done')
