"""Self-consistent N*: U0 from A_s at the pivot, m and Gamma from U0, T_rh from Gamma, N* from T_rh; iterate.
Slow-roll A_s = V/(24 pi^2 eps) at phi*(N*); eta = 1e-4 (results eta-independent). Gamma = 4(1+6xi)^2 m^3/(192 pi M_P^2(1+6eta))."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
MP, As, gstar, eta = 2.435e18, 2.1e-9, 106.75, 1e-4
s6 = np.sqrt(6)
def run(xiH=0.0, inst=False, Tfix=None):
    U0 = 1.13e-10
    for _ in range(40):
        U = lambda p: U0*(1 - 6*eta*np.sinh(p/s6)**2)**2
        dU = lambda p: U0*2*(1 - 6*eta*np.sinh(p/s6)**2)*(-12*eta*np.sinh(p/s6)*np.cosh(p/s6)/s6)
        eps = lambda p: 0.5*(dU(p)/U(p))**2
        pv = s6*np.arcsinh(1/np.sqrt(6*eta))
        pe = brentq(lambda p: eps(p) - 1, 0.5, pv - 1e-6); rho_end = 1.5*U(pe)
        Nf = lambda p0: quad(lambda p: -U(p)/dU(p), p0, pe, limit=1000)[0]
        m = np.sqrt(U0*16*(1 + 6*eta)/12)*MP
        G = 4*(1 + 6*xiH)**2*m**3/(192*np.pi*MP**2*(1 + 6*eta))
        T = Tfix if Tfix else (90/(np.pi**2*gstar))**0.25*np.sqrt(G*MP)
        g = gstar if T > 200 else (10.75 if T < 0.1 else 61.75)
        N = 52.0
        for _ in range(20):
            ps = brentq(lambda p: Nf(p) - N, 1e-6, pe - 1e-6); Vs = U(ps)
            lnr = 0.0 if inst else np.log(np.pi**2/30*g*(T/MP)**4/rho_end)
            N = 66.89 - np.log(0.05/(67.3/2.998e5)) + 0.25*np.log(Vs**2/rho_end) + lnr/12 - np.log(g)/12
        ps = brentq(lambda p: Nf(p) - N, 1e-6, pe - 1e-6)
        As_now = U(ps)/(24*np.pi**2*eps(ps))
        U0 *= As/As_now
    return dict(N=N, U0=U0, beta=1/(16*U0), m=m, H=np.sqrt(U(ps)/3)*MP, G=G, T=T,
                ns=1 - 2/(N + 1.95), r=12/(N + 3.15)**2, nrun=-2/(N + 1.95)**2)
for lab, kw in [('xi_H = 0', {}), ('xi_H = 1', dict(xiH=1.0)), ('xi_H = 10', dict(xiH=10.0)),
                ('instantaneous', dict(inst=True)), ('BBN 4 MeV', dict(Tfix=4e-3))]:
    d = run(**kw)
    print(f"{lab:<14} N*={d['N']:.2f} ns={d['ns']:.4f} r={d['r']:.2e} as={d['nrun']:.1e} U0={d['U0']:.3e} beta={d['beta']:.2e} "
          f"H={d['H']:.2e} m={d['m']:.2e} Gamma={d['G']:.1f} Trh={d['T']:.2e}")
