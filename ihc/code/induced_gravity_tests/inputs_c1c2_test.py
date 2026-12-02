"""
Inputs C1 and C2 of paper 2, Section 6.  (4 Oct 2026)

C2  Is eta = V_m = 0 a consistent point of the quantum theory, or must a departure exist?
C1  Can 'V_m = 0' be replaced by a condition (as for C^2), and is the zero vacuum energy stable?
Einstein gauge, M = M_Pl = 1. U(Phi) = (1 - eta Phi^2)^2/(16 beta) + lam Phi^4/4. Canonical field phi = sqrt6 arsinh(Phi/sqrt6).
Weyl-vector mass (q absorbed into the coupling): m_w^2(Phi) = q^2 (3/2 + Phi^2/4)   [paper, Lemma 3].
"""
import sympy as sp, numpy as np
Phi, ph, q, eta, beta, lam, z = sp.symbols('Phi phi q eta beta lambda z', positive=True)

print("=" * 78); print(" C2  IS eta = V_m = 0 CONSISTENT?"); print("=" * 78)
Phi_of_ph = sp.sqrt(6)*sp.sinh(ph/sp.sqrt(6))
U0 = (1 - 0*Phi**2)**2/(16*beta)
m2 = q**2*(sp.Rational(3, 2) + Phi**2/4)
print(f"  eta = V_m = 0:  U = {U0}  (constant),  kinetic term canonical in phi  ->  phi -> phi + c leaves the")
print(f"  scalar sector invariant: an exact GLOBAL shift symmetry of the scalar sector.")
print(f"  But the Weyl-vector mass in terms of phi: m_w^2 = {sp.simplify(m2.subs(Phi, Phi_of_ph))}")
print("""  depends on phi, so the full action is NOT shift symmetric: the gauge sector breaks it explicitly, at tree
  level. (Consistent with 'no exact global symmetries': the would-be symmetry is broken by the gauge field.)""")
L = sp.log(sp.Rational(3, 2)*q**2/z**2)
eta_loop = 9*beta*q**4/(32*sp.pi**2)*(sp.Rational(1, 3) - L)          # eta_sign_test.py, E2 (subtraction scale z M)
print(f"  The breaking is transmitted to the potential at one loop: eta_loop = (9 beta q^4/32 pi^2)[1/3 - ln(3q^2/2z^2)].")
print(f"  eta_loop > 0 (tachyonic hilltop, the direction inflation needs) for z > {float(sp.sqrt(sp.Rational(3,2))*sp.exp(-sp.Rational(1,6))):.2f} q:")
for qv in (1e-6, 1e-5, 1e-4):
    print(f"    q = {qv:.0e}, z = 1:  eta_loop = {float(eta_loop.subs({beta: 4.8e8, q: qv, z: 1})):.2e}")
print("""  => eta = 0 is not a consistent value of the quantum theory: the Weyl vector, whose mass depends on Phi,
     generates eta >= eta_loop > 0. The EXISTENCE and the SIGN of the departure are derived; its size is a
     parameter (the tree-level eta that paper 3 needs is >> eta_loop; eta_note_2026-10-03.md).""")

print("\n" + "=" * 78); print(" C1  'V_m = 0' AS A CONDITION, AND THE VACUUM ENERGY"); print("=" * 78)
# Loop quartic from the Weyl vector: (3/64 pi^2) m^4 ln(m^2/mu^2) -> Phi^4 coefficient 3 q^4 |ln| /(1024 pi^2)
c4_loop = 3*q**4/(1024*sp.pi**2)
c4_tree = eta**2/(16*beta)
bound = (sp.Rational(1024, 48)*sp.pi**2/(beta*sp.Symbol('Lg')))**sp.Rational(1, 4)
print("  Perfect-square quartic:  eta^2/(16 beta).  Weyl-loop quartic: (3 q^4/1024 pi^2) |ln|.")
print("  Shape preserved iff  q/sqrt(eta) << (1024 pi^2/(48 beta |ln|))^(1/4):")
for Lg in (20, 30):
    print(f"    |ln| = {Lg}: q/sqrt(eta) << {float((1024*np.pi**2/(48*4.8e8*Lg))**0.25):.1e}")
r = 7.6e-5          # dark-matter value of q/sqrt(eta), paper 3
for Lg in (20, 30):
    ratio = 3*r**4*Lg/(1024*np.pi**2)*16*4.8e8
    print(f"    paper-3 value q/sqrt(eta) = {r:.1e}: loop/tree quartic = {ratio:.1e}   (|ln| = {Lg})")
print("  => The SHAPE (perfect square, hilltop to vacuum) is radiatively stable: 'V_m = 0' can be replaced by the")
print("     condition |V_m| << eta^2/(16 beta), i.e. q/sqrt(eta) << 1e-2, which paper 3's value meets by ~1e8.")

print("\n  The vacuum energy. With V_m = lam Phi^4/4, minimise U(Phi):")
x = sp.symbols('x', positive=True)                 # x = Phi^2
Ux = (1 - eta*x)**2/(16*beta) + lam*x**2/4
xs = sp.solve(sp.diff(Ux, x), x)[0]
Umin = sp.simplify(Ux.subs(x, xs))
print(f"    Phi_v^2 = {sp.simplify(xs)},   U_min = {Umin}")
print("""    U_min = 0 only for lam = 0 exactly. Any lam > 0, including the loop-generated one, leaves a positive
    vacuum energy ~ lam/(4 eta^2) in Planck units.""")
for eta_v in (1e-4, 1e-3):
    qv = r*np.sqrt(eta_v)
    lam_eff = 4*3*qv**4*25/(1024*np.pi**2)          # 4 x loop Phi^4 coefficient, |ln| ~ 25
    print(f"    eta = {eta_v:.0e}, q = {qv:.1e}: loop lam_eff ~ {lam_eff:.1e} -> U_min ~ {lam_eff/(4*eta_v**2):.1e} M^4  "
          f"(observed today ~ 7e-121 M^4)")
print("""  => The ZERO of the vacuum energy is not radiatively stable. Keeping it needs lam tuned to cancel the loop
     term to ~1e-100 relative accuracy: this is the cosmological-constant problem, restated in dimensionless form.
     Weyl invariance forbids a constant counterterm, so the tuning is of the dimensionless lam (or eta).""")

print("\n" + "=" * 78); print(" SUMMARY"); print("=" * 78)
print("""  C2  DERIVED: eta = V_m = 0 is inconsistent at one loop, because the Weyl vector's mass depends on Phi and
      breaks the shift symmetry. A departure eta >= eta_loop > 0 must exist, with the inflationary sign.
      Its SIZE remains a parameter (paper 3 needs a tree-level eta >> eta_loop).
  C1  The perfect-square SHAPE is a condition, not an assumption: |V_m| << eta^2/(16 beta), met for
      q/sqrt(eta) << 1e-2 (paper 3: 7.6e-5). Replace 'V_m = 0' by this condition.
      The EXACT ZERO of the vacuum energy is a tree-level statement only: loops shift it by ~lam/(4 eta^2),
      ~1e-19 M^4 at paper 3's values. Paper 2's claim 'vanishes exactly at its minimum' must be qualified as
      tree level; the residual is the cosmological-constant problem, an input as before.""")
