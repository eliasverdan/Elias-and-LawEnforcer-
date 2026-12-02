"""Paper 3's Higgs normalisation: is xi_H's conformal value -1/6, and does the bound xi_H <~ -0.06 apply?

Paper 3, Prop. 6 states the Higgs terms as "|DH|^2 and -1/2 xi_H |H|^2 Rtilde", with h_i the four real
components, and then uses U = (M^2 - eta Phi^2 - xi_H h_i h_i)^2 / 16 beta and the omega current
J = d(Phi^2 + h_i h_i), m^2 = 3/2 M^2 + 1/4 (Phi^2 + h_i h_i). Those two formulas treat each h_i exactly like
Phi: kinetic 1/2 (D h_i)^2 and curvature term -1/2 xi_H h_i h_i Rtilde.

Two readings of the written terms:
  (P) per component, as the formulas use: 1/2 (D h_i)^2 and -1/2 xi_H h_i h_i Rtilde.
      In SM notation, with H^dag H = 1/2 h_i h_i: |DH|^2 and -xi_H |H|^2 Rtilde.
  (L) literal, with the standard H^dag H = 1/2 h_i h_i: |DH|^2 and -1/2 xi_H |H|^2 Rtilde
      = -1/4 xi_H h_i h_i Rtilde, i.e. per component xi = xi_H / 2.
This script derives the decay width and the saddle mass under both, and the conformal value.
"""
import sympy as sp

M, eta, beta, Phi, h2 = sp.symbols('M eta beta Phi h2', positive=True)
xi = sp.symbols('xi_H', real=True)
Phv = M / sp.sqrt(eta)
msq = M ** 2 * (1 + 6 * eta) / (12 * beta)                 # inflaton mass^2 (paper 3)

def vertex(xi_pc):
    """On-shell coefficient of delta Phi h^2 (per component h^2 = h_i h_i), for per-component coupling xi_pc."""
    # derivative channel: L_omega = J^2 / (32 m^2), cross term dPhi^2 . d(h^2) / (16 m^2)
    m2 = sp.Rational(3, 2) * M ** 2 + Phv ** 2 / 4
    c_der = 2 * Phv / (16 * m2)                             # coefficient of d(deltaPhi) . d(h^2)
    der = c_der * msq                                       # on shell, IBP: d a . d(bc) -> a m_phi^2 (massless h)
    # potential channel: U = (M^2 - eta Phi^2 - xi_pc h^2)^2 / 16 beta
    U = (M ** 2 - eta * Phi ** 2 - xi_pc * h2) ** 2 / (16 * beta)
    pot = sp.diff(U, Phi, h2).subs(Phi, Phv)
    return sp.simplify(der), sp.simplify(pot)

print("=== Decay vertex delta Phi h^2 on shell ===")
for label, xi_pc in [("(P) per component, xi = xi_H", xi), ("(L) literal, xi = xi_H/2", xi / 2)]:
    d, p = vertex(xi_pc)
    ratio = sp.simplify(p / d)
    print("  %-32s derivative %s, potential %s, ratio potential/derivative = %s"
          % (label, d, p, ratio))
    print("  %-32s => width proportional to (1 + %s)^2, vanishing at xi_H = %s"
          % ("", ratio, sp.solve(sp.Eq(1 + ratio, 0), xi)[0]))
print("  Paper 3's Eq. (gamma) has (1 + 6 xi_H)^2 and says the conformal value -1/6 cancels it: reading (P).\n")

print("=== Conformal value (Riemannian limit, omega = 0) ===")
print("  A canonical real scalar is conformal for S_E = 1/2 (d phi)^2 + (1/12) R phi^2.")
print("  Matching -1/2 xi R phi^2: xi = -1/6 per component. In reading (P) this is xi_H = -1/6; in (L), xi_H = -1/3.\n")

print("=== Higgs mass on the saddle and during inflation ===")
R = sp.symbols('R')
H = sp.symbols('H', positive=True)
m2h = sp.diff(-sp.Rational(1, 2) * xi * h2 * R, h2) * 2      # mass^2 of one component: d^2/dh^2 of -1/2 xi R h^2
print("  (P): m_h^2 = %s, with R = 12 H^2: m_h^2/H^2 = %s" % (m2h, sp.simplify(m2h.subs(R, 12 * H ** 2) / H ** 2)))
print("  Herranen et al. 2014 use L = -1/2 xi_HMNR R h^2 per canonical component (conformal +1/6), i.e. mass xi_HMNR R.")
print("  So xi_HMNR = -xi_H in reading (P), and their stability bound xi_HMNR >~ 0.06 is xi_H <~ -0.06.")
print("""
RESULT. Every number in paper 3 and paper 4 (the width with (1 + 6 xi_H)^2, T_rh, N*, the conformal value
-1/6, m_H^2/H^2 = -12 xi_H and the bound xi_H <~ -0.06) uses reading (P): xi_H is the per-component
coupling, normalised like eta for Phi. The scripts (weyl_tests/reheating_test.py, reheating_selfconsistent.py,
higgs_stability_xi_test.py) do the same. Only the words in paper 3's Prop. 6 are off by a factor 2:
"-1/2 xi_H |H|^2 Rtilde" with |DH|^2 should read "-xi_H |H|^2 Rtilde" (H^dag H = 1/2 h_i h_i), or equivalently
"1/2 (D h_i)^2 and -1/2 xi_H h_i h_i Rtilde". A notation fix for the journal version; no result changes.""")
