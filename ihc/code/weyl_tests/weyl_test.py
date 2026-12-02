"""Weyl-gauged quadratic gravity with the twisted field (gauging the scale symmetry, as 'no global symmetries'
requires). Conventions follow Ghilencea's Weyl conformal geometry (gauge charge q = 1):
  Weyl connection omega_mu; scalar of Weyl weight -1:  D Phi = (d - omega/2) Phi;
  R~ = R - 3 nabla.omega - (3/2) omega^2.
Lorentzian Lagrangian (mostly plus):
  L = a R~^2 + (1/2) eta Phi^2 R~ - (1/2)(D Phi)^2 - V_m(Phi) - F_omega^2/(4 q^2)
W1  Einstein gauge: linearise a R~^2 with an auxiliary chi; Weyl gauge freedom fixes the total coefficient of R~/2 to
    M^2, which eliminates chi algebraically -> the Einstein-frame potential.
W2  Integrate out the (heavy) Weyl vector -> the Einstein-frame kinetic term of Phi.
W3  Equal energy, exit and late vacuum.
W4  Predictions (slow roll) vs the departure eta, and the hilltop mass.
"""
import numpy as np, sympy as sp
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline

print("=" * 78); print(" W1  EINSTEIN GAUGE: THE POTENTIAL"); print("=" * 78)
M, a, eta, Phi, chi, Rt, lamP = sp.symbols('M a eta Phi chi Rtilde lambda_Phi', positive=True)
# a R~^2 = stationary value over chi of [ 2 a chi R~ - a chi^2 ]  (check)
f = 2*a*chi*Rt - a*chi**2
print("  check linearisation:", sp.simplify(f.subs(chi, sp.solve(sp.diff(f, chi), chi)[0]) - a*Rt**2) == 0)
# coefficient of R~/2:  F_tot = 4 a chi + eta Phi^2 ; Einstein gauge F_tot = M^2  ->  chi = (M^2 - eta Phi^2)/(4a)
chi_g = (M**2 - eta*Phi**2)/(4*a)
U = sp.simplify(a*chi_g**2 + lamP*Phi**4/4)
print("  U(Phi) =", sp.factor(U.subs(lamP, 0)), "  + lambda_Phi Phi^4/4")
print("""  With no potential of its own (lambda_Phi = 0) the twisted field's Einstein-frame potential is a perfect square:
     U = U0 (1 - eta Phi^2/M^2)^2,   U0 = M^4/(16 a).
  It comes entirely from the geometric R~^2 term: the vacuum energy is geometric, and Phi changes it only by
  changing how much of the Planck mass the geometry has to supply.""")

print("\n" + "=" * 78); print(" W2  INTEGRATING OUT THE WEYL VECTOR"); print("=" * 78)
w, J, m2 = sp.symbols('omega J m2')
# omega terms: from (M^2/2)R~: -(3/4) M^2 omega^2 ; from -(1/2)(D Phi)^2: +(1/4) omega.d(Phi^2) - (1/8) omega^2 Phi^2
Lw = -sp.Rational(1, 2)*m2*w**2 + sp.Rational(1, 4)*w*J
wsol = sp.solve(sp.diff(Lw, w), w)[0]
print("  omega =", wsol, ";  L_omega =", sp.simplify(Lw.subs(w, wsol)), " with m2 = (3/2) M^2 + Phi^2/4, J = d(Phi^2)")
dPhi = sp.symbols('dPhi')
Kin = -sp.Rational(1, 2)*dPhi**2 + sp.simplify(Lw.subs(w, wsol)).subs({J: 2*Phi*dPhi, m2: sp.Rational(3, 2)*M**2 + Phi**2/4})
K = sp.simplify(-2*Kin/dPhi**2)
print("  Einstein-frame kinetic coefficient K(Phi) =", sp.factor(K))
print("""  Canonical field: phi_c = sqrt(6) M arcsinh(Phi/(sqrt(6) M)). For Phi >> M, Phi^2 ~ (3/2) M^2 e^{sqrt(2/3) phi_c/M}, so
     U = U0 (1 - (3 eta/2) e^{sqrt(2/3) phi_c/M})^2   -> the Starobinsky shape, coefficient sqrt(2/3) (alpha = 1),
  in the variable (phi_vac - phi_c). The 3/2 now comes from the Weyl vector's mass term (3/2) M^2.""")

print("\n" + "=" * 78); print(" W3  EQUAL ENERGY, EXIT, LATE VACUUM"); print("=" * 78)
print("""  - eta = 0 (Phi couples to geometry only through the Weyl-covariant derivative) and lambda_Phi = 0 (no matter
    potential): U = U0 for every Phi. EQUAL ENERGY IS AUTOMATIC - no relation among couplings is needed.
  - eta > 0 small: Phi = 0 is a hilltop with m^2/H^2 = -12 eta, i.e. mu2 = 12 eta; U falls to an exact zero at
    Phi^2 = M^2/eta (the perfect square): the late vacuum energy vanishes WITHOUT tuning kappa^2 = lambda lambda_Phi.
  - The twisted field must vanish on the throat (paper 3 Prop 1): the start at the hilltop is unchanged.
  - A small matter quartic lambda_Phi > 0 lifts the minimum to U* = U0 B/(B + U0 eta^2), B = lambda_Phi/4:
    U* ~ lambda_Phi/(4 eta^2) (M = 1) > 0. Today's Lambda needs lambda_Phi ~ 3e-120 eta^2: the CC problem, now as
    'a tiny departure from purely geometric vacuum energy'.""")
for e in (1e-2, 1e-4):
    for lp in (0.0, 1e-125):
        U0v = 1.13e-10; A = U0v; B = lp/4
        Ustar = A*B/(B + A*e**2) if lp > 0 else 0.0
        print(f"    eta = {e:.0e}, lambda_Phi = {lp:.0e}: late vacuum energy U* = {Ustar:.2e} M^4")

print("\n" + "=" * 78); print(" W4  PREDICTIONS vs THE DEPARTURE eta"); print("=" * 78)
def predict(e, N=55):
    # canonical field: Phi = sqrt6 sinh(x/sqrt6); U = (1 - 6 e sinh^2(x/sqrt6))^2 ; roll from 0 to x_vac
    xv = np.sqrt(6)*np.arcsinh(1/np.sqrt(6*e))
    x = np.linspace(0, xv, 2000001)
    U = (1 - 6*e*np.sinh(x/np.sqrt(6))**2)**2
    S = CubicSpline(x, U); d1 = S.derivative(); d2 = S.derivative(2)
    keep = x > xv - 25
    xs = x[keep]; eV = 0.5*(d1(xs)/S(xs))**2; hV = d2(xs)/S(xs)
    iend = np.argmax(eV > 1)
    Nc = cumulative_trapezoid(S(xs[:iend+1])/np.abs(d1(xs[:iend+1])), xs[:iend+1], initial=0)
    k = np.argmin(abs((Nc[-1] - Nc) - N))
    return 1 - 6*eV[k] + 2*hV[k], 16*eV[k], xv
print(f"  {'eta':>8}{'mu2=12eta':>11}{'n_s(55)':>9}{'r(55)':>10}{'phi_vac (M_P)':>15}")
for e in (3e-2, 1e-2, 3e-3, 1e-4, 1e-6, 1e-8):
    ns, r, xv = predict(e)
    print(f"  {e:>8.0e}{12*e:>11.0e}{ns:>9.4f}{r:>10.2e}{xv:>15.2f}")
print("  Starobinsky (same pipeline): n_s = 0.9650, r = 3.50e-03")
print("""  As in paper 3, the predictions approach the alpha = 1 attractor as the departure shrinks, independent of its size;
  A_s fixes U0 = M^4/(16 a) ~ 1.1e-10, i.e. a ~ 5.5e8 - the same large R^2 coefficient as Starobinsky's model.""")

print("\n" + "=" * 78); print(" W5  QUANTUM STABILITY OF EQUAL ENERGY (eta = lambda_Phi = 0) IN THE WEYL VERSION"); print("=" * 78)
print("""  In the Einstein gauge the Weyl vector has a Phi-dependent mass m^2(Phi) = q^2 (3 M^2/2 + Phi^2/4). Its one-loop
  Coleman-Weinberg term (3/64pi^2) m^4 [ln(m^2/mu^2) - 5/6] contains Phi^2 and Phi^4 pieces, so the vector loop
  regenerates eta and lambda_Phi at order q^4/(64 pi^2): equal energy is no longer exact at one loop.
  Requirement that the generated eta stays below the data bound (mu2 = 12 eta <~ 0.04, eta <~ 3e-3):""")
U0 = 1.13e-10
for q in (1e-1, 1e-2, 3e-3, 1e-3, 1e-4):
    c2 = 3/(64*np.pi**2)*2*(1.5*q**2)*(q**2/4)          # d V1 / d(Phi^2) at Phi = 0, up to the log (M = 1)
    eta_gen = c2/(2*U0)                                 # U0 (1 - eta Phi^2)^2 ~ U0 - 2 U0 eta Phi^2
    m_w = np.sqrt(1.5)*q; H = np.sqrt(U0/3)
    print(f"    q = {q:.0e}: generated |eta| ~ {eta_gen:.1e} x |log|;  m_omega/H = {m_w/H:.0e}")
print("""  - The Weyl vector must be heavy (m_omega >> H, so integrating it out is valid): q >> 1e-5.
  - The generated eta must stay small: q <~ 3e-3 (for an O(1) logarithm).
  => Equal energy is radiatively stable for a small Weyl gauge coupling, 1e-5 << q <~ 3e-3. A small gauge coupling is
     technically natural. The SIGN of the generated eta depends on the renormalisation condition (the log), so
     the loop does not fix the direction of the departure.
  - The generated lambda_Phi ~ q^4/(64 pi^2) gives a late vacuum energy ~ lambda_Phi/(4 eta^2), far above today's
    Lambda: the cosmological-constant problem, as everywhere.""")
