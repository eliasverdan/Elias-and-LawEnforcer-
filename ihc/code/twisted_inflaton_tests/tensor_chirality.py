"""
Tensor chirality from the twisting coupling S_P = (1/4) int sqrt(-g) f(Phi/M) R R~, f = zeta_P Phi/M (paper 3, Prop. twist).
Dynamical Chern-Simons inflation (Alexander & Martin 2005; Satoh & Soda 2008): the two circular polarisations get
z_{L,R}^2 = a^2 (1 -+ k f_dot / (a M_P^2)), and the chirality at horizon crossing is
    Theta = (P_R - P_L)/(P_R + P_L) ~ (pi/2) H f_dot / M_P^2 = (pi/2) (H/M_P)^2 df/dN     (O(1) factor convention-dependent)
Here M = M_P (Einstein gauge). On the plateau Phi^2/M^2 = x/eta with x = eta Phi^2/M^2 the plateau variable; we take
x(N) and dphi/dN from the exact slow-roll background of paper 3's potential U = U0 (1 - 6 eta sinh^2(phi/sqrt6))^2.
Also: the ghost-free condition k_phys < M_P^2/f_dot (Alexander-Martin), i.e. Theta stays << 1 for a consistent EFT.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
U0 = 1.30e-10                    # M_P^4, paper 3 normalisation at N* = 51.2
H2 = U0/3                        # (H/M_P)^2 on the plateau
def background(eta, Nstar=51.2):
    U = lambda p: (1 - 6*eta*np.sinh(p/np.sqrt(6))**2)**2
    dU = lambda p: 2*(1 - 6*eta*np.sinh(p/np.sqrt(6))**2)*(-6*eta*2*np.sinh(p/np.sqrt(6))*np.cosh(p/np.sqrt(6))/np.sqrt(6))
    eps = lambda p: 0.5*(dU(p)/U(p))**2
    pv = np.sqrt(6)*np.arcsinh(1/np.sqrt(6*eta))
    pend = brentq(lambda p: eps(p) - 1, 0.01*pv, pv*0.9999)
    N = lambda p: quad(lambda q: -U(q)/dU(q), p, pend)[0]
    ps = brentq(lambda p: N(p) - Nstar, 1e-3, pend - 1e-6)
    Phi = np.sqrt(6)*np.sinh(ps/np.sqrt(6))                     # Phi/M
    dphidN = abs(dU(ps)/U(ps))                                  # |dphi/dN| = sqrt(2 eps) in Planck units
    dPhidN = np.cosh(ps/np.sqrt(6))*dphidN                      # d(Phi/M)/dN
    return Phi, dPhidN
print("eta        Phi*/M   d(Phi/M)/dN   Theta/zeta_P")
for eta in [1e-5, 1e-4, 1e-3, 2e-3]:
    Phi, d = background(eta)
    print(f"{eta:8.0e}  {Phi:7.2f}   {d:9.4f}     {np.pi/2*H2*d:.1e}")
print("\nTheta reaches 0.01 only for zeta_P ~ 1e8-1e9; Theta ~ 1 would put the Chern-Simons ghost at the Hubble scale"
      " (k_phys ~ M_P^2/f_dot ~ H), outside a consistent effective theory.")
