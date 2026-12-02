"""B2 core: exact boundary heat trace of a Dirac operator with a constant finite mass under the chiral-bag
boundary condition Pi_- psi = 0, chi = chi_M (x) chi_F, flat boundary, constant fields.

Reduction: at transverse momentum k, D^2 = -d_n^2 + k^2 + D_F^2 and the boundary conditions do not depend on k, so the
per-area boundary heat trace is (4 pi t)^{-3/2} x [1D boundary trace]. In 1D the Clifford pair (gamma^n, gamma5)
is (sigma_x, sigma_y) on 2 components (the 4-spinor is two copies), chi_M = i gamma^n gamma5 -> -sigma_z.
For one ACTIVE finite eigenvalue lam the 1D operator is D = i sigma_x d_x + lam sigma_y on [0, L] with
psi_1(0) = 0 (Pi_- at x=0) and psi_2(L) = 0 (mirror condition at x = L, inward normal reversed).

Prediction (second-order form: Pi_- Dirichlet, Pi_+ Robin psi' = S psi with S = lam; textbook half-line Robin trace
(1/2) e^{S^2 t} erfc(S sqrt t) - 1/4):  per end, per 2-component channel:  (1/2) erfc(lam sqrt t) - (1/2) e^{-t lam^2};
per +-lam pair and end: 1 - e^{-t lam^2} (x2 for the 4-spinor).  INERT channel (mass commuting with chi):
Dirichlet (+) Neumann -> 0 at all orders.

Check: independent shooting on the first-order ODE (no second-order boundary condition used), then compare
Tr e^{-t D^2}(interval) - L * bulk with 2 x prediction.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from math import erfc, sqrt, pi, exp
from scipy.linalg import expm
from scipy.optimize import brentq

def f_shoot(E, lam, L):
    # i sigma_x psi' + lam sigma_y psi = E psi  ->  psi' = -i sigma_x (E - lam sigma_y) psi
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]])
    M = -1j*sx@(E*np.eye(2) - lam*sy)
    v = expm(M*L) @ np.array([0, 1], complex)
    return v[1].real, v[1].imag

def spectrum(lam, L, Emax, dE=2e-3):
    pos = np.arange(dE, Emax, dE)
    Es = np.concatenate([-pos[::-1], [0.0], pos])  # exact 0 in grid: resolves exponentially split edge pairs
    vals = np.array([f_shoot(E, lam, L)[0] for E in Es])
    roots = []
    for i in range(len(Es)-1):
        if vals[i] == 0:
            roots.append(Es[i])
        elif vals[i]*vals[i+1] < 0:
            roots.append(brentq(lambda E: f_shoot(E, lam, L)[0], Es[i], Es[i+1], xtol=1e-13))
    return np.array(roots)

def pred_end(lam, t):
    return 0.5*erfc(lam*sqrt(t)) - 0.5*exp(-t*lam*lam)

if __name__ == "__main__":
    L = 14.0
    print("imag part of shooting function (should be 0):", max(abs(f_shoot(E, -0.7, L)[1]) for E in (0.1, 0.9, 2.3)))
    print("\nlam      t     [Tr(interval) - L*bulk]/2   prediction per end   (2-component channel)")
    for lam in (0.8, -0.8, 1.5, -1.5, 0.0):
        sp = spectrum(lam, L, Emax=9.0)
        for t in (0.25, 0.6, 1.2):
            tr = np.sum(np.exp(-t*sp**2))
            bulk = 2*(4*pi*t)**-0.5*exp(-t*lam*lam)   # 2 components
            print(f"{lam:5.2f}  {t:5.2f}      {(tr - L*bulk)/2: .6f}              {pred_end(lam, t): .6f}")
    # pairs
    print("\nper (+lam,-lam) pair and end, 2-component channel: numeric vs 1 - e^{-t lam^2}")
    for lam in (0.5, 1.0, 2.0):
        sp = np.concatenate([spectrum(lam, L, 9.0), spectrum(-lam, L, 9.0)])
        for t in (0.3, 1.0):
            tr = np.sum(np.exp(-t*sp**2)); bulk = 4*(4*pi*t)**-0.5*exp(-t*lam*lam)
            print(f"  lam={lam:4.2f} t={t:4.2f}:  {(tr-L*bulk)/2: .6f}   vs  {1-exp(-t*lam*lam): .6f}")
    # edge (zero) modes on the half-line: count states with |E| < 1e-3 for L large
    for lam in (-1.0, 1.0):
        sp = spectrum(lam, 20.0, 1.0, dE=1e-4)
        print(f"  lam={lam:+.1f}: near-zero eigenvalues on [0,20]:", np.round(sp[np.abs(sp) < 0.05], 6))
