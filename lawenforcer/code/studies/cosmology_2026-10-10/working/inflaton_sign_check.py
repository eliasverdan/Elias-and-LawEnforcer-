"""Sign check of the 29 Sep scoping's inflaton row (NOT a frozen protocol).

The 29 Sep check `topology_cosmology_2026-09-29/working/cosmo_quick_checks.py` part (b) uses
Omega^2 = 1 + xi phi^2 / Mbar^2 with xi = 1/6 and calls it conformal.  But a conformally coupled scalar
(the Weyl-invariant combination -1/2 (d phi)^2 - (1/12) R phi^2, mostly-plus signature) lowers the effective Planck
mass: Mbar^2 - phi^2/6.  In the script's convention the conformal value is xi = -1/6.  Its part (d), which uses the
Hubble mass m^2 = +2 H^2, is consistent with the conformal sign; part (b) is not.

This script
 1. imports the 29 Sep functions unchanged and reproduces part (b) at xi = +1/6 (the published numbers);
 2. evaluates the same functions at xi = -1/6 (the conformal sign): V_E = (lam/4) phi^4 / (1 - phi^2/6)^2
    = 9 lam sinh^4(chi/sqrt6), so eps = (4/3) coth^2(chi/sqrt6) > 4/3 for every field value: no slow roll;
 3. checks the analytic form against the numerics.
"""
import importlib.util
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
SR = HERE.parents[3]
DEPS = SR / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

import numpy as np
from scipy.optimize import brentq

src = SR / "studies/topology_cosmology_2026-09-29/working/cosmo_quick_checks.py"
spec = importlib.util.spec_from_file_location('cqc', src)
cqc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cqc)


def reproduce_29sep():
    print('1. The 29 Sep part (b) at xi = +1/6 (Omega^2 = 1 + phi^2/6, i.e. NOT conformal):')
    xi = 1 / 6
    f_end = lambda lp: cqc.slow_roll(xi, 10.0 ** lp)[0] - 1.0
    phi_end = 10.0 ** brentq(f_end, -4.0, 1.6)
    for N in (55, 60):
        phi_star = 10.0 ** brentq(lambda lp: cqc.efolds(xi, phi_end, 10.0 ** lp) - N,
                                  math.log10(phi_end * 1.0001), 2.6)
        eps, eta, V = cqc.slow_roll(xi, phi_star)
        lam = cqc.AS_OBS * 24 * math.pi ** 2 * eps / V
        print('   N = %d : n_s = %.4f, r = %.4f, lam = %.2e, phi* = %.1f Mbar' % (N, 1 - 6 * eps + 2 * eta, 16 * eps,
                                                                              lam, phi_star))


def conformal_sign():
    print('2. The conformal sign, xi = -1/6 in the script convention (Omega^2 = 1 - phi^2/6, field range |phi| < sqrt6):')
    xi = -1 / 6
    dchi, VE, dV = cqc.einstein_frame(xi)
    phis = np.concatenate([np.linspace(0.05, 2.4, 200), math.sqrt(6) - np.logspace(-1, -6, 60)])
    eps_num, eps_an = [], []
    for p in phis:
        eps, eta, V = cqc.slow_roll(xi, p)
        x = math.atanh(p / math.sqrt(6))            # chi / sqrt6
        eps_num.append(eps)
        eps_an.append(4.0 / 3.0 / math.tanh(x) ** 2)
    eps_num, eps_an = np.array(eps_num), np.array(eps_an)
    rel = np.max(np.abs(eps_num / eps_an - 1))
    print('   min eps over the range = %.6f (analytic bound 4/3 = %.6f, approached only as phi -> sqrt6)'
          % (eps_num.min(), 4 / 3))
    print('   max |eps_numeric / ((4/3) coth^2(chi/sqrt6)) - 1| = %.1e' % rel)
    print('   -> eps > 1 everywhere: a conformally coupled quartic gives no slow roll for any lam.')
    # Einstein-frame potential check at one point: V_E = 9 lam sinh^4(chi/sqrt6) with lam = 1 here
    p = 1.7
    x = math.atanh(p / math.sqrt(6))
    print('   V_E(phi = 1.7) = %.6f vs the analytic 9 sinh^4(chi/sqrt6) (lam = 1): %.6f'
          % (VE(p), 9 * math.sinh(x) ** 4))


def double_well():
    """Conformally coupled double well V_J = (lam/4)(phi^2 - v^2)^2 (added after the referee pass).

    Einstein frame (Mbar = 1): phi = sqrt6 tanh x, x = chi/sqrt6, V_E = 9 lam ((1-c) cosh^2 x - 1)^2 with c = v^2/6.
    c = 1 is Kallosh-Linde's flat SO(1,1) potential; hilltop inflation rolls from x ~ 0 towards cosh^2 x_v = 1/(1-c).
    """
    print('4. Double well (lam/4)(phi^2 - v^2)^2, conformal sign: hilltop inflation needs v^2 close to 6 Mbar^2')

    def V(chi, c):
        return ((1 - c) * math.cosh(chi / math.sqrt(6)) ** 2 - 1) ** 2

    def d(f, chi, c, h=1e-5):
        return (f(chi + h, c) - f(chi - h, c)) / (2 * h)

    def d2(f, chi, c, h=1e-4):
        return (f(chi + h, c) - 2 * f(chi, c) + f(chi - h, c)) / h ** 2

    for c in (0.98, 0.95, 1e-8):
        chi_v = math.sqrt(6) * math.acosh(1 / math.sqrt(1 - c))
        eta_top = d2(V, 0.0, c) / V(0.0, c)
        if c > 0.5:
            eps = lambda x: 0.5 * (d(V, x, c) / V(x, c)) ** 2
            chi_end = brentq(lambda x: eps(x) - 1.0, 1e-3, chi_v * (1 - 1e-6))
            grid = np.linspace(1e-6, chi_end, 200001)
            dN = np.array([V(x, c) / d(V, x, c) for x in grid])       # dN = (V/V') dchi (V' > 0 here? sign below)
            # inflation rolls towards chi_v, so N(chi) = int_chi^chi_end V/|V'| dchi
            integrand = np.abs(dN)
            cum = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(grid))])
            N_from_end = cum[-1] - cum
            k = int(np.argmin(np.abs(N_from_end - 60.0)))
            x60 = grid[k]
            e60 = eps(x60)
            et60 = d2(V, x60, c) / V(x60, c)
            print('   v^2 = %.2f * 6 Mbar^2 : eta at the top = %+.4f ; at N = 60: n_s = %.4f, r = %.2e'
                  % (c, eta_top, 1 - 6 * e60 + 2 * et60, 16 * e60))
        else:
            print('   v^2 = %.0e * 6 Mbar^2 (sub-Planckian) : eta at the top = %+.3e -> no slow roll' % (c, eta_top))


def hubble_mass():
    print('3. Hubble mass in de Sitter (R = 12 H^2): the conformal sign gives m^2 = +2 H^2, as in the 29 Sep part (d);')
    print('   the sign used in part (b) would give m^2 = -2 H^2 (a tachyonic Higgs during inflation).')


if __name__ == '__main__':
    reproduce_29sep()
    conformal_sign()
    hubble_mass()
    double_well()
