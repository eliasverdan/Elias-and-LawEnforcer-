"""
Deriving reheating, and so N*, in the Weyl-gauged twisted-inflaton model (paper 3), 3 Oct 2026.

Two candidate channels, both built into the gauged theory:
  (1) Through the Weyl vector. The Higgs doublet H (4 real scalars h_i) has Weyl weight -1, like Phi, so its
      gauge-covariant kinetic term D h = (d - omega/2) h couples it to omega. Integrating out the massive omega
      leaves a derivative coupling between Phi and h. Fermions (no Weyl-vector coupling in Weyl geometry)
      and gauge fields (Weyl weight 0, conformal in 4D) do not couple at tree level.
  (2) Through the Higgs coupling to curvature, -1/2 xi_H |H|^2 R~ (Weyl-gauge invariant for any xi_H). In the
      Einstein gauge F = 4 beta chi + eta Phi^2 + xi_H h^2 = M^2, which puts a Phi^2 h^2 cross term into
      U = (M^2 - eta Phi^2 - xi_H h^2)^2 / (16 beta).
Both give a trilinear vertex delta-Phi h h about the vacuum. Their sum is computed exactly below.

Lorentzian, mostly plus. In the Einstein gauge (no approximation besides p^2 << m_omega^2 for the Weyl vector):
  L = 1/2 M^2 R - 1/2 (dPhi)^2 - 1/2 (dh)^2 - 1/2 m^2(Phi,h) omega^2 + 1/4 omega . d(Phi^2 + h^2) - U,
  m^2 = 3/2 M^2 + 1/4 (Phi^2 + h^2)        [3/2 M^2 from 1/2 M^2 R~, the rest from |D Phi|^2, |D h|^2].
"""
import os
import numpy as np, sympy as sp, json, os
from scipy.optimize import brentq
from scipy.integrate import quad

print("=" * 78); print(" R1  THE VERTEX, DERIVED SYMBOLICALLY"); print("=" * 78)
M, eta, beta, xi = sp.symbols('M eta beta xi_H', positive=True)
Phi, h = sp.symbols('Phi h', real=True)
# derivatives treated as independent symbols; dP.dP etc. are Lorentz products
dPdP, dPdh, dhdh, w2, wdP, wdh = sp.symbols('dPdP dPdh dhdh w2 wdP wdh')
# eliminate omega: L_w = -1/2 m2 w.w + 1/4 w.J,  J = 2 Phi dPhi + 2 h dh.  Stationary point w = J/(4 m2)
m2 = sp.Rational(3, 2)*M**2 + (Phi**2 + h**2)/4
JJ = 4*Phi**2*dPdP + 8*Phi*h*dPdh + 4*h**2*dhdh            # J.J
L_w = -sp.Rational(1, 2)*m2*(JJ/(16*m2**2)) + sp.Rational(1, 4)*JJ/(4*m2)
L_w = sp.simplify(L_w)
print("  after integrating out omega: L_omega =", L_w, " (= J.J / 32 m^2)")
L_kin = -sp.Rational(1, 2)*dPdP - sp.Rational(1, 2)*dhdh + L_w
U = (M**2 - eta*Phi**2 - xi*h**2)**2/(16*beta)
Kphi = sp.simplify(-2*sp.diff(L_kin, dPdP).subs(h, 0))
print("  inflaton kinetic coefficient K(Phi) =", sp.factor(Kphi), "  (paper 2: 6M^2/(6M^2+Phi^2))")
Pv = M/sp.sqrt(eta)
Kv = sp.simplify(Kphi.subs(Phi, Pv))
m_can2 = sp.simplify(sp.diff(U, Phi, 2).subs({h: 0, Phi: Pv})/Kv)
print("  vacuum Phi_v = M/sqrt(eta): K_v =", Kv, ";  canonical mass^2 m^2 =", sp.factor(m_can2))
# trilinear couplings: delta-Phi h h.  Derivative part: coefficient of dPdh (linear in h) * Phi_v -> A d(dPhi).d(h^2)
A = sp.simplify(sp.diff(L_kin, dPdh).subs(Phi, Pv).diff(h).subs(h, 0)/2)   # L ⊃ (2A h) dPhi.dh = A dPhi.d(h^2)
print("  derivative vertex: L ⊃ A d(dPhi).d(h^2),  A =", sp.factor(A))
# on shell (mostly plus): integrating by parts, A dPhi.d(h^2) -> -A (box dPhi) h^2 = -A m^2 dPhi h^2
V3 = sp.diff(U, Phi, h, h).subs({Phi: Pv, h: 0})/2               # U ⊃ V3 dPhi h^2
g_tot = sp.factor(sp.simplify(A*m_can2 + V3))                  # L ⊃ -g_tot dPhi h^2
print("  potential vertex: U ⊃ V3 dPhi h^2,  V3 =", sp.factor(V3))
print("  total: L ⊃ -g dPhi h^2,  g =", g_tot)
# canonical: dPhi = dphi/sqrt(K_v);  L ⊃ -(mu/2) dphi h^2 per real scalar; Gamma = mu^2/(32 pi m)
mu = 2*g_tot/sp.sqrt(Kv); mm = sp.sqrt(m_can2)
Gam1 = sp.simplify(mu**2/(32*sp.pi*mm))
ms = sp.Symbol('m', positive=True)
Gam1 = sp.factor(sp.simplify(Gam1.subs(beta, M**2*(1 + 6*eta)/(12*ms**2))))
print("  Gamma per real scalar =", Gam1)
claim = (1 + 6*xi)**2*ms**3/(192*sp.pi*M**2*(1 + 6*eta))
assert sp.simplify(Gam1 - claim) == 0
print("  check: equals (1 + 6 xi_H)^2 m^3 / (192 pi M^2 (1 + 6 eta)) exactly  [OK]")
print("""  => Gamma(phi -> h h) = N_h (1 + 6 xi_H)^2 m^3 / [192 pi M_P^2 (1 + 6 eta)],  N_h = 4 (the Higgs doublet).
     * xi_H = 0 (Higgs coupled to the geometry only through D, i.e. minimal coupling, the same rule as
       paper 3's equal energy for Phi): the whole rate comes from the Weyl-vector channel (1).
     * xi_H = -1/6 (conformal value in this convention) cancels it: channels (1) and (2) interfere.
     * eta -> 0 reproduces Starobinsky's scalaron decay exactly, as it must: the plateau IS the R~^2 sector.""")

print("\n" + "=" * 78); print(" R2  REHEATING TEMPERATURE"); print("=" * 78)
MP = 2.435e18; U0 = 1.132e-10                                  # paper 3 normalisation (Planck units)
eta_ = 1e-4
m = np.sqrt(U0*(1 + 6*eta_)*16/12)*MP                          # m^2 = M^2 (1+6 eta)/(12 beta), U0 = M^4/16 beta
print(f"  m = {m:.3e} GeV  (paper 3: 3.0e13)")
gstar = 106.75
def Gamma(xiH, Nh=4): return Nh*(1 + 6*xiH)**2*m**3/(192*np.pi*MP**2*(1 + 6*eta_))
def Trh(G): return (90/(np.pi**2*gstar))**0.25*np.sqrt(G*MP)

# the trace-anomaly channel (gluons etc.) is the floor if xi_H = -1/6; it is down by ~(b alpha/4 pi)^2.
# Standard estimate for a scalaron-like coupling: Gamma_anom ~ (b3 alpha_s / 8 pi)^2 * N_g * m^3/(96 pi M_P^2) ... use as order of magnitude
alpha_s, b3, Ng = 0.03, 7, 8
G_anom = (b3*alpha_s/(8*np.pi))**2*Ng*m**3/(96*np.pi*MP**2)

print(f"  {'case':<44}{'Gamma [GeV]':>14}{'T_rh [GeV]':>14}{'Gamma/H(end)':>14}")
H_end = np.sqrt(U0/3*0.4)*MP     # rough
rows = [('xi_H = 0 (minimal, Weyl channel only)', 0.0), ('xi_H = +1', 1.0), ('xi_H = -1', -1.0),
        ('xi_H = +10', 10.0)]
for lab, x in rows:
    G = Gamma(x); print(f"  {lab:<44}{G:>14.3e}{Trh(G):>14.3e}{G/H_end:>14.1e}")
print(f"  {'xi_H = -1/6 (conformal): anomaly floor, order of mag.':<44}{G_anom:>14.1e}{Trh(G_anom):>14.1e}")
print("  Gamma << H at the end of inflation in every case: perturbative reheating after a matter-like (w = 0) phase.")
print("  Preheating: the derivative coupling is gravitational strength; as in Starobinsky's model it is inefficient")
print("  for xi_H of order one (it matters only for xi_H >> 1, which only raises T_rh towards instantaneous).")

print("\n" + "=" * 78); print(" R3  N*, n_s AND r, COMPUTED FROM THE ACTUAL POTENTIAL"); print("=" * 78)
# canonical potential U0 (1 - 6 eta sinh^2(phi/sqrt6))^2, M = 1
Upot = lambda p: U0*(1 - 6*eta_*np.sinh(p/np.sqrt(6))**2)**2
dU = lambda p: U0*2*(1 - 6*eta_*np.sinh(p/np.sqrt(6))**2)*(-6*eta_*2*np.sinh(p/np.sqrt(6))*np.cosh(p/np.sqrt(6))/np.sqrt(6))
eps = lambda p: 0.5*(dU(p)/Upot(p))**2
pv = np.sqrt(6)*np.arcsinh(1/np.sqrt(6*eta_))
p_end = brentq(lambda p: eps(p) - 1, 0.5, pv - 1e-6)
rho_end = 1.5*Upot(p_end)                                        # epsilon = 1: kinetic = V/2
def phi_at(N):                                                   # slow-roll field N e-folds before the end
    f = lambda p0: quad(lambda p: -Upot(p)/dU(p), p0, p_end, limit=1000, epsabs=1e-9)[0] - N
    return brentq(f, 1e-6, p_end - 1e-6)
k_over = 0.05/(67.3/2.998e5)
def nstar(T):
    N = 52.0
    for _ in range(30):
        Vs = Upot(phi_at(N))
        if T is None: lnr, g = 0.0, gstar
        else:
            g = gstar if T > 200 else (10.75 if T < 0.1 else 61.75)
            lnr = np.log(np.pi**2/30*g*(T/MP)**4/rho_end)
        N = 66.89 - np.log(k_over) + 0.25*np.log(Vs**2/rho_end) + lnr/12 - np.log(g)/12
    return N
ns_of = lambda N: 1 - 2/(N + 1.95); r_of = lambda N: 12/(N + 3.15)**2
print(f"  check: instantaneous reheating N* = {nstar(None):.2f}, BBN limit N* = {nstar(4e-3):.2f}")
print("  (paper 3 quotes 55.7 and 42.1 from the slow-roll approximation V* = 0.965 U0, rho_end = 0.234 U0; computing")
print("   V* and rho_end from the potential itself lowers both by about 0.15. Used consistently below.)")
print(f"  {'case':<44}{'T_rh [GeV]':>12}{'N*':>8}{'n_s':>9}{'r':>10}")
res = {}
for lab, x in rows:
    T = Trh(Gamma(x)); N = nstar(T); res[lab] = (T, N, ns_of(N), r_of(N))
    print(f"  {lab:<44}{T:>12.2e}{N:>8.2f}{ns_of(N):>9.4f}{r_of(N):>10.2e}")
T = Trh(G_anom); N = nstar(T)
print(f"  {'xi_H = -1/6 (anomaly floor, order of mag.)':<44}{T:>12.1e}{N:>8.2f}{ns_of(N):>9.4f}{r_of(N):>10.2e}")
T0, N0, ns0, r0 = res['xi_H = 0 (minimal, Weyl channel only)']
dN_dlnG = (nstar(Trh(Gamma(0)*10)) - N0)/np.log(10)
print(f"  sensitivity: dN*/dln(Gamma) = {dN_dlnG:.3f}  (a factor 10 in Gamma moves N* by {dN_dlnG*np.log(10):.2f})")
print(f"  eta dependence: Gamma ∝ 1/(1+6 eta); for eta up to 2e-3 the shift in N* is < {abs(dN_dlnG*np.log(1+12e-3)):.3f}")

print("\n" + "=" * 78); print(" R4  AGAINST THE FULL-COVARIANCE CMB FITS (profile likelihoods of 3 Oct)"); print("=" * 78)
S = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'cmb_full_covariance', 'summary.json')))
names = {'PR4': 'Planck PR4', 'PR4_DESI': 'PR4 + DESI DR2', 'PACT': 'P-ACT', 'PACT_LB': 'P-ACT + DESI DR2'}
print(f"  derived (xi_H = 0): N* = {N0:.2f}, n_s = {ns0:.4f}, r = {r0:.2e}")
print(f"  {'data':<20}{'n_s (data)':>18}{'pull':>8}{'dchi2':>8}")
for ds, s in S.items():
    nsd, sd = s['profile_ns'], s['profile_sigma']
    print(f"  {names[ds]:<20}{nsd:>10.4f} ± {sd:.4f}{(ns0 - nsd)/sd:>+8.2f}{((ns0 - nsd)/sd)**2:>8.2f}")
print("""
  (dchi2 from the parabolic n_s profile; r and alpha_s have no effect on these TT/TE/EE likelihoods.)""")
json.dump({'N_star': N0, 'n_s': ns0, 'r': r0, 'T_rh': T0, 'Gamma': Gamma(0), 'dN_dlnGamma': dN_dlnG},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reheating_result.json'), 'w'), indent=1)
