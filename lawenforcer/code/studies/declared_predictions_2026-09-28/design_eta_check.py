"""design_eta_check.py -- agent "design", 28 Sep 2026 (drafting aid for the DIP protocol; not a frozen test).

Computes the one-loop SM Weinberg-operator running factor eta = kappa(M_t)/kappa(m_R) along the engine's two-loop SM
trajectory (pt_engine imported read-only; its startup() is not called), for m_R = the parity scale (root of
1/g1^2 - 0.6/g2^2 - 0.4/g3^2 = 0). Purpose: the scoping seesaw scan (theory_seesaw.py (b)) omitted eta; this gives
the size of the correction the frozen T0 card must carry. Also prints the implied scaling of the T0 lightest-mass
bound (m1_min proportional to eta in the 1/m1 regime).
"""
import sys, math, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts'))
import numpy as np
import pt_engine as E                      # puts scripts/_deps (scipy) on sys.path
from scipy.optimize import brentq

PI = math.pi


def main():
    inp = E.INPUTS
    cc = E.buttazzo_couplings(inp['Mt'], inp['Mh'], inp['alphas'], inp['MW'])
    y0 = [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam']]
    t0 = math.log(inp['Mt'])
    t1 = math.log(1e16)
    sol = E.integrate(E.sm_rhs, t0, t1, y0, args=(2, False), dense=True)

    def G(t):
        g1, g2, g3 = sol.sol(t)[:3]
        return 1 / g1 ** 2 - 0.6 / g2 ** 2 - 0.4 / g3 ** 2

    tR = brentq(G, math.log(1e12), math.log(1e15), xtol=1e-12)
    mR = math.exp(tR)
    ts = np.linspace(t0, tR, 4001)
    gam = np.array([E.sm_weinberg_gamma(sol.sol(t)[1], sol.sol(t)[3], sol.sol(t)[4]) for t in ts])
    lnk = np.trapezoid(gam, ts)
    eta = math.exp(-lnk)
    print('design_eta_check.py (agent design, 28 Sep 2026)')
    print('parity scale m_R = %.5e GeV (SM two loops); g2(m_R) = %.6f' % (mR, sol.sol(tR)[1]))
    print('one-loop Weinberg-operator factor eta = kappa(M_t)/kappa(m_R) = %.4f (ln kappa(m_R)/kappa(M_t) = %.4f)'
          % (eta, lnk))
    print('implied: M_R(with eta) = eta x M_R(scoping, no eta); T0 lightest-mass bound scales ~ eta in the 1/m1 regime')
    for m1s in (3.69e-3, 3.21e-3, 2.02e-3):
        m1 = eta * m1s
        dm21, dm31 = 7.49e-5, 2.513e-3
        S = m1 + math.sqrt(m1 ** 2 + dm21) + math.sqrt(m1 ** 2 + dm31)
        print('   scoping m1_min = %.2e eV -> ~ %.2e eV with eta ; Sigma ~ %.4f eV' % (m1s, m1, S))
    print('done')


if __name__ == '__main__':
    main()
