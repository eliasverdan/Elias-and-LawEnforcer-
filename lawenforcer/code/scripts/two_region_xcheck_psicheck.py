"""xcheck: check of the smooth-step tangential F^2 weight Psi_f = Phi_f''.
Correction to two_region_xcheck_validate2.py (V7): there the polylog reference for Psi_f was written as
-eps^-1/2 Li_{1/2}(-e^eta); the correct closed form is  Psi_f(y) = eps^-1/2 F_{-3/2}(eta) = -eps^-1/2 Li_{-1/2}(-e^eta),
eta = (1 - y)/eps  (Phi_f = eps^{3/2} F_{1/2}(eta); each y-derivative lowers the Fermi-Dirac index by one and gives -1/eps).
Also prints the Gamma-even stage-3 bag F^2 term per active pair, Psi_f(0) - Psi_f(t lam^2), from the engine and in closed form.
Run:  python two_region_xcheck_psicheck.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
import mpmath as mpm
from math import exp
from two_region_xcheck_blocks import *

if __name__ == "__main__":
    mpm.mp.dps = 25
    print("Psi_f(y): quadrature | -eps^-1/2 Li_{-1/2}(-e^eta) | numerical Phi_f'' (h = 1e-3)")
    for y in (0.0, 0.25, 0.5 + 0.15j, -0.5 + 0.1j, 0.9, 0.9999 + 0.15j, 1.2, 2.0 - 0.15j):
        ref = complex(-mpm.mpf('0.1')**-0.5*mpm.polylog(-0.5, -mpm.e**((1 - mpm.mpc(y))/mpm.mpf('0.1'))))
        h = 1e-3; d2 = (phi_smooth(y + h) - 2*phi_smooth(y) + phi_smooth(y - h))/h**2
        print(f"  y={y}: {psi_smooth(y):.12f} | {ref:.12f} | {d2:.8f}   |quad - polylog| = {abs(psi_smooth(y) - ref):.1e}")
    print("\nPsi_f is positive but NOT monotone: it rises towards the cutoff edge y ~ 1 (sharp-cutoff density of tangential")
    print("states) and then falls; heat kernel Psi = e^-y is decreasing.  Consequence for the Gamma-even stage-3 bag:")
    for lam in (0.3, 0.5, 1.0, 1.5):
        D = np.array([[0, lam], [lam, 0]], complex)
        a = strip_contour(InterfaceInf(D, np.eye(2)), 1.0, psi_smooth)[0][0]
        print(f"  lam={lam}: bag chi_F=1 F^2 weight per active pair (t = 1): smooth step engine {a: .10f}, closed form "
              f"Psi(0) - Psi(lam^2) = {(psi_smooth(0) - psi_smooth(lam*lam)).real: .10f};  heat kernel 1 - e^-lam^2 = {1 - exp(-lam*lam): .6f}")
