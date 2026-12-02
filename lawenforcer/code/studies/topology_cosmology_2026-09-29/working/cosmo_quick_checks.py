"""Quick exploratory checks for the 29 Sep topology/cosmology scoping note (NOT a frozen protocol).

(a) Dirac-operator a4: the R^2 coefficient in the {C^2, E4, R^2} basis for E = -R/4 (correct Gilkey sign for
    D^2 = nabla* nabla + R/4) and for E = +R/4 (the sign used in v50 prop:a4-starobinsky, which gives 125/4).
(b) Quartic inflation V_J = lam phi^4 / 4 with Higgs-curvature coupling xi (convention: 1/6 = conformal), in the
    Einstein frame: n_s, r and the quartic needed for A_s, at N* = 55 and 60.  Question: can a spectral-action
    scalar (xi = 1/6, lam ~ O(g^2)) be the inflaton?
(c) Starobinsky n_s and r versus N, for comparison with the current n_s measurements (values quoted in the note).
(d) Electroweak vacuum during inflation with xi = 1/6: barrier position versus the Hubble-scale fluctuations.

Run with the Codex 3.12 runtime (vendored numpy/scipy in spectral_route_2026-09/scripts/_deps) or any numpy/scipy.
"""
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
DEPS = HERE.parents[3] / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

MPL = 1.0                      # work in units of the reduced Planck mass
AS_OBS = 2.10e-9


def part_a():
    print('(a) Dirac a4: R^2 coefficient in the Weyl / Gauss-Bonnet / R^2 basis')
    # Gilkey: a4 integrand (x 1/360) = tr[(5R^2 - 2Ric^2 + 2Riem^2) 1 + 60 R E + 180 E^2 + 30 Omega^2]
    # 4D Dirac: tr 1 = 4, tr(Omega_{mn} Omega^{mn}) = -(1/2) Riem^2.  Basis vectors (R^2, Ric^2, Riem^2).
    for sgn, lab in ((-1, 'E = -R/4 (Gilkey sign for D^2 = nabla*nabla + R/4)'),
                     (+1, 'E = +R/4 (v50 prop:a4-starobinsky)')):
        trE_coeff = sgn * 4 * 0.25            # tr E = sgn * R
        trE2_coeff = 4 * 0.25 ** 2            # tr E^2 = R^2 / 4
        R2 = 4 * 5 + 60 * trE_coeff + 180 * trE2_coeff
        Ric2 = 4 * (-2)
        Riem2 = 4 * 2 + 30 * (-0.5)
        # write R2 R^2 + Ric2 Ric^2 + Riem2 Riem^2 = a C^2 + b E4 + c R^2,
        # C^2 = Riem^2 - 2 Ric^2 + R^2/3, E4 = Riem^2 - 4 Ric^2 + R^2
        M = np.array([[1 / 3, 1, 1], [-2, -4, 0], [1, 1, 0]], dtype=float)   # rows: R^2, Ric^2, Riem^2
        a, b, c = np.linalg.solve(M, np.array([R2, Ric2, Riem2]))
        per_comp = (5 + 60 * sgn * 0.25 + 180 * 0.0625)
        print('   %-52s (5R^2+60RE+180E^2)/tr1 -> %.4f ; full a4 = %.2f C^2 + %.2f E4 + %.4f R^2'
              % (lab, per_comp, a, b, c))
    print('   -> for the 4D Dirac operator the Starobinsky (R^2 in the C^2/E4 basis) coefficient is exactly 0;'
          ' 125/4 is the wrong-sign value.')


def einstein_frame(xi):
    """Return functions for the canonical field chi(phi) and V_E(phi) for V_J = phi^4/4 (lam = 1)."""
    def Omega2(p):
        return 1 + xi * p * p / MPL ** 2

    def dchi_dphi(p):
        O2 = Omega2(p)
        return math.sqrt((O2 + 6 * xi * xi * p * p / MPL ** 2) / O2 ** 2)

    def VE(p):
        return 0.25 * p ** 4 / Omega2(p) ** 2

    def dVE_dphi(p):
        O2 = Omega2(p)
        return p ** 3 / O2 ** 2 - 0.25 * p ** 4 * 2 * (2 * xi * p / MPL ** 2) / O2 ** 3

    return dchi_dphi, VE, dVE_dphi


def slow_roll(xi, phi):
    dchi, VE, dV = einstein_frame(xi)
    h = 1e-6 * max(phi, 1e-3)
    Vp = dV(phi) / dchi(phi)                          # dV/dchi
    Vp_plus = dV(phi + h) / dchi(phi + h)
    Vp_minus = dV(phi - h) / dchi(phi - h)
    Vpp = (Vp_plus - Vp_minus) / (2 * h) / dchi(phi)   # d2V/dchi2
    V = VE(phi)
    eps = 0.5 * (Vp / V) ** 2
    eta = Vpp / V
    return eps, eta, V


def efolds(xi, phi_end, phi):
    dchi, VE, dV = einstein_frame(xi)
    return quad(lambda p: VE(p) / (dV(p) / dchi(p)) * dchi(p), phi_end, phi, limit=400)[0]


def part_b():
    print('(b) quartic inflation V_J = lam phi^4/4 with xi R phi^2/2 (1/6 = conformal), Einstein frame')
    print('    %-8s %-4s %-9s %-9s %-10s %-8s' % ('xi', 'N*', 'n_s', 'r', 'lam(A_s)', 'phi*/Mpl'))
    for xi in (0.0, 1 / 6, 1.0, 10.0, 1e3, 1.7e4):
        # end of inflation: eps = 1 (log-spaced bracket: phi_end ~ 1/sqrt(xi) at large xi)
        f_end = lambda lp: slow_roll(xi, 10.0 ** lp)[0] - 1.0
        phi_end = 10.0 ** brentq(f_end, -4.0, 1.6)
        for N in (55, 60):
            phi_star = 10.0 ** brentq(lambda lp: efolds(xi, phi_end, 10.0 ** lp) - N,
                                      math.log10(phi_end * 1.0001), 2.6)
            eps, eta, V = slow_roll(xi, phi_star)
            ns = 1 - 6 * eps + 2 * eta
            r = 16 * eps
            lam = AS_OBS * 24 * math.pi ** 2 * eps / V       # A_s = lam V / (24 pi^2 eps) with lam = 1 in V
            print('    %-8.4g %-4d %-9.4f %-9.4f %-10.3e %-8.3g' % (xi, N, ns, r, lam, phi_star))
    print('   -> any spectral-action scalar has xi = 1/6 and a boundary quartic of order g^2 ~ 0.1-1.')
    print('      At xi = 1/6, (n_s, r) are acceptable (r ~ 0.006-0.007) but A_s needs lam ~ 2e-11 at phi* ~ 15 Mbar:')
    print('      about ten orders below the spectral value, so no spectral scalar is the inflaton.')


def part_c():
    print('(c) Starobinsky: n_s = 1 - 2/N, r = 12/N^2 (leading order)')
    for N in (50, 55, 60, 65):
        print('    N = %2d : n_s = %.4f , r = %.4f' % (N, 1 - 2 / N, 12 / N ** 2))


def part_d():
    print('(d) EW vacuum during inflation with xi = 1/6: m_eff^2 = xi R = 12 xi H^2 = 2 H^2')
    xi = 1 / 6
    for lam in (-0.005, -0.01, -0.02):
        m2 = 12 * xi                                    # in units of H^2
        h_rms = math.sqrt(3 / (8 * math.pi ** 2 * m2))  # <h^2> = 3 H^4 / (8 pi^2 m^2), units of H
        h_bar = math.sqrt(m2 / abs(lam))                # V = m2 h^2/2 + lam h^4/4 peaks at h^2 = m2/|lam|
        dV = m2 * h_bar ** 2 / 2 + lam * h_bar ** 4 / 4  # barrier height m2^2/(4|lam|) (units of H^4)
        print('    lam = %+.3f : h_rms = %.3f H, barrier top at h = %.1f H, height %.0f H^4, '
              'Hawking-Moss exponent 8 pi^2 dV/(3 H^4) = %.0f' % (lam, h_rms, h_bar, dV, 8 * math.pi ** 2 * dV / 3))
    print('   -> with the conformal value the Higgs is (marginally) heavy during inflation, the barrier top sits')
    print('      10-20 H out and Hawking-Moss decay is suppressed by e^-(1300-5300) for any H above the instability')
    print('      scale; the literature window for safety (during and after inflation) is quoted in the note.')


if __name__ == '__main__':
    part_a()
    print()
    part_b()
    print()
    part_c()
    print()
    part_d()
