"""Referee check rc1(3),(6): decay rates, T_RH and T_max, with own code (no import of qg_i_common).

A. phi -> V V from L = c phi F^a_{mn} F^{a mn} (canonical fields): explicit polarisation sum and two-body phase space
   (identical bosons, factor 1/2). Calibrated on Gamma(h -> g g) = alpha_s^2 m_h^3/(72 pi^3 v^2) from
   L = (alpha_s/(12 pi)) (h/v) G G (heavy-top limit). Then c = b alpha/(8 pi sqrt6 Mbar) (GT eqs. 6-7).
B. phi -> two real scalars from L = (phi/(sqrt6 Mbar)) T^m_m with T^m_m = (6 xi_BD - 1)(d chi)^2 on shell (massless):
   per real scalar (1 - 6 xi_BD)^2 m^3/(192 pi Mbar^2); 4 real d.o.f. -> /(48 pi).
C. phi -> N N (Majorana, mass M): M^2 m (1 - 4M^2/m^2)^{3/2}/(96 pi Mbar^2); optimum M^2 = m^2/10.
D. Boltzmann integration of matter-dominated reheating: T_max = c (T_RH^2 H_I Mbar)^{1/4}, c from the record's formula,
   with T_RH defined by Gamma = H(T_RH); also the 'equality' definition (GT eq. 10 / EGOV eq. 37) for comparison.
"""
import itertools
import math

import numpy as np
from scipy.integrate import solve_ivp

print('=' * 110)
print('rc1_rates: decay rates, T_RH, T_max (own code)')
print('=' * 110)

# ---------------------------------------------------------------------------------------------------------------- A
print('\nA. phi -> V V via L = c phi F F: explicit amplitude')
m = 1.0
E = m / 2
k1 = np.array([E, 0, 0, E])
k2 = np.array([E, 0, 0, -E])
g = np.diag([1.0, -1.0, -1.0, -1.0])


def dot(p, q):
    return p @ g @ q


# transverse polarisations (real, linear), mostly-minus metric
eps1 = [np.array([0, 1, 0, 0.0]), np.array([0, 0, 1, 0.0])]
eps2 = [np.array([0, 1, 0, 0.0]), np.array([0, 0, 1, 0.0])]
# F_{mn}F^{mn} for two outgoing photons: amplitude M = c * 4 * [ (k1.k2)(e1.e2) - (k1.e2)(k2.e1) ] (up to a phase)
S = 0.0
for e1, e2 in itertools.product(eps1, eps2):
    amp = 4.0 * (dot(k1, k2) * dot(e1, e2) - dot(k1, e2) * dot(k2, e1))
    S += amp**2
print('   sum over polarisations |M|^2/c^2 = %.6f m^4 (expected 8 m^4)' % S)
phase = 1.0 / (8.0 * math.pi)      # massless two-body phase space integral
Gam_over_c2 = 0.5 * S * phase / (2.0 * m)   # 1/2 for identical particles
print('   Gamma/c^2 = %.6f m^3 (1/(4 pi) = %.6f)' % (Gam_over_c2, 1.0 / (4 * math.pi)))
# h -> gg calibration
alpha_s, v, mh = 0.11, 246.0, 125.0
c_h = alpha_s / (12 * math.pi * v)
G_h = 8 * c_h**2 * mh**3 / (4 * math.pi)
G_ref = alpha_s**2 * mh**3 / (72 * math.pi**3 * v**2)
print('   h -> gg: 8 c^2 m^3/(4 pi) = %.6e GeV vs alpha_s^2 m^3/(72 pi^3 v^2) = %.6e GeV (ratio %.6f)' % (G_h, G_ref,
                                                                                                  G_h / G_ref))
# scalaron: c = b alpha/(8 pi sqrt6 Mbar)  ->  Gamma = N b^2 alpha^2 m^3/(1536 pi^3 Mbar^2)
print('   scalaron: N c^2 m^3/(4 pi) with c = b alpha/(8 pi sqrt6 Mbar) = N b^2 alpha^2 m^3/(%.1f pi^3 Mbar^2)'
      % (4 * math.pi * 64 * math.pi**2 * 6 / math.pi**3))
print('   GT eq. (8) has 768 pi^3 (read at source, v2 p.4): a factor 2 larger. GT eq. (9)\'s Higgs term uses the 1/2 for')
print('   identical scalars (m^3/(192 pi M_P^2) per real scalar); the gauge term does not. The derived 1536 pi^3 stands.')

# ---------------------------------------------------------------------------------------------------------------- B
print('\nB. phi -> chi chi (real massless scalar), L = (phi/(sqrt6 Mbar)) (6 xi - 1)(d chi)^2')
for xi in (0.0, 1.0 / 6.0, 0.1, 1.7):
    coup = (6 * xi - 1) / math.sqrt(6.0)       # times phi (d chi)^2 / Mbar
    amp = coup * 2 * dot(k1, k2)               # two contractions
    Gam = 0.5 * amp**2 * phase / (2 * m)       # Mbar = 1, m = 1
    print('   xi_BD = %-7.4f Gamma = %.6e m^3/Mbar^2; (1-6xi)^2/(192 pi) = %.6e' % (xi, Gam,
                                                                            (1 - 6 * xi)**2 / (192 * math.pi)))
print('   four real d.o.f. (light doublet): (1 - 6 xi_BD)^2 m^3/(48 pi Mbar^2) = GT eq. (9) Higgs term = I5. Agravity')
print('   sign xi = -xi_BD: (1 + 6 xi)^2. Scoping S11 used (1 + 6 xi_H)^2 with agravity sign: consistent.')

# ---------------------------------------------------------------------------------------------------------------- C
print('\nC. Majorana pair: Gamma = M^2 m beta^3/(96 pi Mbar^2), maximum over M')
us = np.linspace(1e-4, 0.2499, 200001)
f = us * (1 - 4 * us)**1.5
print('   argmax M^2/m^2 = %.5f (1/10); max value %.6f' % (us[np.argmax(f)], f.max()))

# ---------------------------------------------------------------------------------------------------------------- D
print('\nD. Matter-dominated reheating, Boltzmann integration (units Mbar = 1)')
gstar = 106.75
cT = (3.0 / 8.0)**0.4 * (40.0 / math.pi**2)**0.125 * gstar**-0.125
print('   record c = (3/8)^{2/5} (40/pi^2)^{1/8} g*^{-1/8} = %.5f' % cT)
HI = 1e-6
for Gam in (1e-9, 1e-10, 1e-11):
    def rhs(t, y):
        rp, rr, lna = y
        H = math.sqrt((rp + rr) / 3.0)
        return [-3 * H * rp - Gam * rp, -4 * H * rr + Gam * rp, H]
    y0 = [3 * HI**2, 0.0, 0.0]
    sol = solve_ivp(rhs, (0, 200.0 / Gam), y0, method='LSODA', rtol=1e-10, atol=1e-40, dense_output=True)
    t = np.geomspace(1e-3 / HI, sol.t[-1], 400000)
    Y = sol.sol(t)
    rr = Y[1]
    imax = np.argmax(rr)
    Tmax = (30 * rr[imax] / (math.pi**2 * gstar))**0.25
    TRH = (90 / (math.pi**2 * gstar))**0.25 * math.sqrt(Gam)          # Gamma = H(T_RH) definition
    c_num = Tmax / (TRH**2 * HI)**0.25
    # 'equality' definition rho_phi = rho_R
    rp = Y[0]
    ieq = np.where(rr >= rp)[0][0]
    Teq = (30 * rr[ieq] / (math.pi**2 * gstar))**0.25
    print('   Gamma/H_I = %.0e: c (Boltzmann) = %.5f; a_max/a_I = %.4f ((8/3)^{2/5} = %.4f); T at rho_phi = rho_R'
          ' / T_RH(Gamma = H) = %.4f' % (Gam / HI, c_num, math.exp(Y[2][imax]), (8 / 3)**0.4, Teq / TRH))
print('   GT eq. (10) prefactor 1.1 g*^{-1/4} = %.4f vs (90/(pi^2 g*))^{1/4} = %.4f: ratio %.4f'
      % (1.1 * gstar**-0.25, (90 / (math.pi**2 * gstar))**0.25, 1.1 * gstar**-0.25 / (90 / (math.pi**2 * gstar))**0.25))
print('   EGOV eq. (37) (g pi^2/30) T^4 = (12/25) Gamma^2 Mbar^2 -> prefactor %.4f' % ((360 / (25 * math.pi**2 * gstar))**0.25))
print('   N_* shift from the T_RH definition (equality instead of Gamma = H): (1/3) ln(%.3f) = %.3f e-folds'
      % ((360 / (25 * math.pi**2 * gstar))**0.25 / (90 / (math.pi**2 * gstar))**0.25,
         math.log((360 / (25 * math.pi**2 * gstar))**0.25 / (90 / (math.pi**2 * gstar))**0.25) / 3))
