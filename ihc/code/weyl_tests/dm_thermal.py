"""
D3  Thermal production of the Weyl vector during reheating (freeze-in from the SM plasma).
Channels: (i) graviton exchange SM SM -> omega omega, (ii) the contact term (q^2/8) h^2 omega_c^2.
Rates: gamma(T) = T/(32 pi^4) * int_{4m^2}^inf ds sigma(s) s^{3/2} K1(sqrt(s)/T) * sqrt(1 - 4m^2/s)
  (i)  sigma ~ kappa s / M_P^4, kappa calibrated so that m -> 0 gives gamma = 2.3e-3 T^8/M_P^4 (vector DM, literature
       range 1e-4 - 3e-3; the result is exponentially insensitive to it)
  (ii) longitudinal enhancement: |M| ~ q^2 s/(4 m^2) = s/(4 c M^2), c = m^2/(q^2 M^2) = 3/2 + 1/(4 eta)
       sigma ~ 4 * s/(512 pi c^2 M^4)  (4 Higgs dof)
Reheating with the derived Gamma = 37 GeV: rho_phi, rho_R and n_omega integrated from the end of inflation;
T_max is reached early in reheating.
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import k1
MP = 2.435e18; GAM = 37.0; gs = 106.75; U0 = 1.30e-10
H_end = 0.5*np.sqrt(U0/3)*MP                    # GeV (H at the end of inflation ~ half the plateau value)
kappa = 2.3e-3*np.pi**4/24                      # calibrates the massless limit
def gamma(T, m, eta):
    c = 1.5 + 1/(4*eta)
    sig = lambda s: (kappa + 4/(512*np.pi*c*c))*s/MP**4
    x0 = 2*m/T
    f = lambda x: sig(T*T*x*x)*(T*x)**3*k1(x)*np.sqrt(max(1 - x0*x0/(x*x), 0))*2*T*T*x
    val, _ = quad(f, x0, x0 + 60, limit=200)
    return T/(32*np.pi**4)*val
def run(m, eta=1e-4):
    """Analytic reheating: rho_phi = 3 M^2 H_e^2 (a_e/a)^3, rho_R = (6/5) Gamma M^2 H_e (a_e/a)^{3/2}[1-(a_e/a)^{5/2}],
    valid until H ~ Gamma; then n a^3 = int gamma(T) a^2 / H da."""
    x = np.logspace(0, np.log10((H_end/GAM)**(2/3)), 3000)          # a/a_e up to H = Gamma
    H = H_end*x**-1.5
    rr = 1.2*GAM*MP**2*H_end*x**-1.5*(1 - x**-2.5)
    T = (30*np.clip(rr, 1e-300, None)/(np.pi**2*gs))**0.25
    Tmax = T.max()
    g = np.array([gamma(t, m, eta) if t > m/60 else 0.0 for t in T])
    na3 = np.trapezoid(g*x**2/H, x)                                   # comoving (a_e = 1)
    # at the end (H = Gamma): n = na3/x^3, s from rho_R
    s_end = 2*np.pi**2/45*gs*T[-1]**3
    Y = na3/x[-1]**3/s_end
    return Tmax, Y, 2.744e8*m*Y
print("=" * 78); print(" D3  THERMAL (FREEZE-IN) PRODUCTION DURING REHEATING"); print("=" * 78)
print(f"  Gamma = {GAM} GeV, T_rh = 5e9 GeV, H_end ~ {H_end:.1e} GeV")
for m in (1e12, 3e12, 1e13, 3e13, 1e14):
    Tmax, Y, Oh2 = run(m)
    print(f"  m_omega = {m:.0e} GeV: T_max = {Tmax:.2e} GeV, m/T_max = {m/Tmax:5.1f}, Omega h^2 (thermal) = {Oh2:.1e}")
print("""  => For the Weyl-vector masses in play (m_vac ~ 1e14 GeV) thermal production is exponentially negligible
     (m/T_max ~ 50): the abundance is set entirely by the non-thermal (gravitational + inflaton-modulation)
     production of D2.""")
