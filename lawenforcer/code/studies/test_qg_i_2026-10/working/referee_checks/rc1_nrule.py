"""Referee check rc1(4): the N rule, re-derived and recomputed with own code (no import of qg_i_common).

Derivation (instant transition at T_RH, w = 0 between the end of inflation and T_RH, entropy conserved after):
  k_* = a_* H_*;  ln(k_*/(a_0 T_0)) = -N_* + ln(a_end/a_reh) + ln(a_reh/a_0) + ln(H_*/T_0)
  a_reh/a_0 = (g_s0/g_s,reh)^{1/3} T_0/T_reh;   (a_end/a_reh)^3 = rho_reh/rho_end (w = 0);
  rho_reh = (pi^2/30) g T_reh^4;   H_*^2 = V_*/(3 Mbar^2)
  => N_* = ln(a_0 T_0/k_*) + (1/3) ln g_s0 - (1/4) ln(30/pi^2) - (1/2) ln 3
           + (1/4) ln(V_*^2/(Mbar^4 rho_end)) + (1/12) ln(rho_reh/rho_end) - (1/12) ln g_reh     (g_s,reh = g_reh)
  which is the frozen P3 term by term.
Own background: E frame in e-folds, Mbar = m = 1, end at eps_H = 1. Own A_s normalisation, own one-loop alphas.
"""
import math

import numpy as np
from scipy.integrate import solve_ivp

print('=' * 110)
print('rc1_nrule: N rule and N_* for B1a, B1b, B5 (own code)')
print('=' * 110)
Mbar = 2.435e18
gst = 106.75
As = 2.10e-9
T0 = 2.7255 * 8.617333262e-14                 # GeV
GeV_per_invMpc = 1.973269804e-16 / 3.0856775814913673e22   # hbar c / Mpc


def const(kMpc):
    return (math.log(T0 / (kMpc * GeV_per_invMpc)) + math.log(43.0 / 11.0) / 3.0 - 0.25 * math.log(30 / math.pi**2)
            - 0.5 * math.log(3.0))


H0 = 67.4 * 1e3 / 3.0856775814913673e22 * 6.582119569e-25    # GeV
print('constant at k = 0.05 Mpc^-1: %.4f; with ln(k/(a0 H0)) separated (h = 0.674): %.4f (Planck "67")'
      % (const(0.05), const(0.05) + math.log(0.05 * GeV_per_invMpc / H0)))


# background in e-folds
def V(x):
    return 0.75 * (1 - math.exp(-x))**2


def dV(x):
    return 1.5 * math.sqrt(2 / 3) * (1 - math.exp(-x)) * math.exp(-x)


def rhs(N, y):
    phi, p = y
    x = math.sqrt(2 / 3) * phi
    return [p, -(3 - 0.5 * p * p) * (p + dV(x) / V(x))]


def ev(N, y):
    return 0.5 * y[1]**2 - 1


ev.terminal, ev.direction = True, 1
x0 = 6.5
sol = solve_ivp(rhs, (0, 3000), [x0 / math.sqrt(2 / 3), -dV(x0) / V(x0)], method='DOP853', rtol=1e-12, atol=1e-14,
                events=ev, dense_output=True)
Nend = sol.t_events[0][0]
pe = sol.y_events[0][0]
xe = math.sqrt(2 / 3) * pe[0]
He = math.sqrt(V(xe) / (3 - 0.5 * pe[1]**2))
print('background: x_end = %.6f, H_end = %.6f m' % (xe, He))


def x_at(Nb):
    return math.sqrt(2 / 3) * sol.sol(Nend - Nb)[0]


def m_of(x):
    epsV = (4 / 3) / (math.exp(x) - 1)**2
    return math.sqrt(As * 24 * math.pi**2 * epsV / 0.75) / (1 - math.exp(-x)) * Mbar


def alphas(mu):
    L = math.log(mu / 91.19)
    a1 = 1 / (0.6 * (1 - 0.2312) * 127.95 - 4.1 / (2 * math.pi) * L)
    a2 = 1 / (0.2312 * 127.95 + (19 / 6) / (2 * math.pi) * L)
    a3 = 1 / (1 / 0.1180 + 7 / (2 * math.pi) * L)
    return a1, a2, a3


def Gam_A(m):
    a1, a2, a3 = alphas(m / 2)
    s = 1 * (41 / 10)**2 * a1**2 + 3 * (19 / 6)**2 * a2**2 + 8 * 49 * a3**2
    return s * m**3 / (1536 * math.pi**3 * Mbar**2)


def Gam_H(m, xibd):
    return (1 - 6 * xibd)**2 * m**3 / (48 * math.pi * Mbar**2)


def Gam_N(m):
    M2 = m * m / 10
    return M2 * m * (1 - 4 * M2 / m**2)**1.5 / (96 * math.pi * Mbar**2)


def TRH(G):
    return (90 / (math.pi**2 * gst))**0.25 * math.sqrt(G * Mbar)


def Nrule(Nb, T_of_m, kMpc=0.05):
    x = x_at(Nb)
    m = m_of(x)
    Vs = 0.75 * m * m * Mbar**2 * (1 - math.exp(-x))**2
    rho_end = 3 * Mbar**2 * (He * m)**2
    T = T_of_m(m)
    rho_reh = math.pi**2 / 30 * gst * T**4
    return (const(kMpc) + 0.25 * math.log(Vs**2 / (Mbar**4 * rho_end)) + math.log(rho_reh / rho_end) / 12
            - math.log(gst) / 12), m, T


def solve(T_of_m, kMpc=0.05):
    N = 55.0
    for _ in range(100):
        Nn, m, T = Nrule(N, T_of_m, kMpc)
        if abs(Nn - N) < 1e-9:
            break
        N = Nn
    return Nn, m, T


cases = {
    'B1a (conformal, anomaly only)': lambda m: TRH(Gam_A(m)),
    'B1b (conformal, + one N at M^2 = m^2/10)': lambda m: TRH(Gam_A(m) + Gam_N(m)),
    'B2 (xi_BD = 0.1)': lambda m: TRH(Gam_A(m) + Gam_H(m, 0.1)),
    'B3 (xi_BD = 1.7)': lambda m: TRH(Gam_A(m) + Gam_H(m, 1.7)),
    'B4 (xi_BD = 0)': lambda m: TRH(Gam_A(m) + Gam_H(m, 0.0)),
    'B5 (T_RH = 1e12)': lambda m: 1e12,
    'B6 (T_RH = T_g)': lambda m: 3.4754e12,
}
print('\n%-42s %-10s %-11s %-11s %-9s' % ('case', 'N_*', 'm (GeV)', 'T_RH (GeV)', 'n_s=1-2/N'))
res = {}
for k, f in cases.items():
    N, m, T = solve(f)
    res[k] = (N, m, T)
    print('%-42s %-10.4f %-11.4e %-11.4e %-9.5f' % (k, N, m, T, 1 - 2 / N))
print('\nRun 1 (qg_i_run1_output.txt): B1a 50.2881 (1.69e8), B1b 50.8156 (8.307e8), B2 51.1264, B3 52.1546, B4 51.4263,'
      ' B5 53.1658, B6 53.5786')
# GT check at k = 0.002, T_RH = 1.4e8
N_GT, _, _ = solve(lambda m: 1.4e8, kMpc=0.002)
N_P, _, _ = solve(lambda m: 1e9, kMpc=0.002)
print('k = 0.002 Mpc^-1: N_*(1.4e8) = %.3f (GT eq. 11: 53.27); N_*(1e9) = %.3f (Planck 2018 X: 54)' % (N_GT, N_P))
# B5's xi
N5, m5, _ = res['B5 (T_RH = 1e12)']
s5 = math.sqrt((TRH(1.0)**-2 * 1e12**2 / Mbar * 0 + (1e12 / ((90 / (math.pi**2 * gst))**0.25))**2 / Mbar
                - Gam_A(m5)) / (m5**3 / (48 * math.pi * Mbar**2)))
print('B5: |1 - 6 xi_BD| = %.2f -> xi_BD = %.3f or %.3f (agravity %.3f / %.3f)' % (s5, (1 - s5) / 6, (1 + s5) / 6,
                                                                                 -(1 - s5) / 6, -(1 + s5) / 6))
# T_RH definition sensitivity (equality definition, GT/EGOV), B1a
N_eq, _, _ = solve(lambda m: 0.6325 * TRH(Gam_A(m)))
print('B1a with the "equality" T_RH (x 0.6325): N_* = %.4f (shift %.3f)' % (N_eq, N_eq - res['B1a (conformal, anomaly only)'][0]))
# instant reheating ceiling (rho_reh = rho_end)
N_inst, m_i, _ = solve(lambda m: (30 * 3 * Mbar**2 * (He * m)**2 / (math.pi**2 * gst))**0.25)
print('instant reheating (rho_reh = rho_end): N_* = %.3f; T_RH = %.3e GeV' % (N_inst, (30 * 3 * Mbar**2 * (He * m_i)**2
                                                                                       / (math.pi**2 * gst))**0.25))
