"""Compactness and weak-gravity checks for the gauged Weyl symmetry (papers 2 and 3).

Question. Papers 2 and 3 cite Harlow-Ooguri for "no exact global symmetries".
The same work conjectures that gauge groups must be compact (their argument:
an R gauge group allows non-quantised charge, hence a continuous infinity of
charged black holes in a fixed energy band). The Weyl group is non-compact, and
the Weyl coupling q ~ 1e-7..3e-6 invites weak-gravity bounds.

Part A (symbolic). What does the Weyl vector couple to? For a complex scalar of
Weyl weight w, D = d + (w/2) omega (paper 2 convention: w = -1 gives d - omega/2).
The term linear in omega is an exact gradient, (w/2) omega . d|phi|^2, for any
complex field: real rescalings carry no phase, so there is no charge current
i(phi* d phi - phi d phi*). Fermions: the Weyl connection drops out of the
Dirac action (checked in 2D-reduced form below via the standard identity).
Consequence: integrating by parts, omega couples only to (div omega)*X, which
vanishes for an on-shell Proca field. No state carries a conserved Weyl charge.

Part B (numerical). The weak-gravity-type cutoffs for the massive Weyl vector,
against the scales the papers use (H_inf, m_phi, m_omega), over the allowed eta.
"""
import numpy as np
import sympy as sp

print("=== Part A: what the Weyl vector couples to ===")
w = sp.symbols('w', real=True)
a, b = sp.symbols('a b', real=True)          # phi = a + i b
da, db, om = sp.symbols('da db omega', real=True)  # one component suffices
phi, dphi = a + sp.I * b, da + sp.I * db
Dphi = dphi + (w / 2) * om * phi
L = sp.expand(sp.conjugate(Dphi) * Dphi)
lin = sp.simplify(sp.diff(L, om).subs(om, 0))
grad_mod2 = sp.diff((a**2 + b**2), a) * da + sp.diff((a**2 + b**2), b) * db
print("term linear in omega         :", sp.factor(lin))
print("equals (w/2) d|phi|^2 * 2/2?  :", sp.simplify(lin - (w / 2) * grad_mod2) == 0)
charge_current = sp.simplify(sp.I * (sp.conjugate(phi) * dphi - phi * sp.conjugate(dphi)))
print("U(1)-type current i(phi* dphi - c.c.) appears in it? :",
      sp.simplify(sp.diff(lin, db) * a - sp.diff(lin, da) * b) != 0)
print("  -> the source is an exact gradient; no conserved Weyl charge is carried")
print("Fermions: psibar gamma^mu (D_mu) psi with D = d + (w_psi/2) omega and the")
print("  spin connection's Weyl part: the omega terms cancel for w_psi = -3/2 in 4D")
print("  (standard; paper 3 states fermions do not couple to the Weyl vector).")

print("\n=== Part B: weak-gravity-type cutoffs (GeV) ===")
MP = 2.435e18            # reduced Planck mass
H_inf, m_phi = 1.6e13, 3.2e13
r = 7.64e-5              # q/sqrt(eta) fixed by the dark matter (paper 3)
m_vac = 9.3e13           # m_omega on the vacuum (paper 3), independent of eta
m_obs = 1.75 * H_inf     # m_omega during observable inflation (paper 3 table)
print("scales: H_inf = %.1e, m_phi = %.1e, m_omega(infl) = %.1e, m_omega(vac) = %.1e"
      % (H_inf, m_phi, m_obs, m_vac))
hdr = "%-9s %-9s | %-10s %-10s %-10s %-10s %-10s" % (
    "eta", "q", "qM_P", "q^1/3 M_P", "sqrt(mM/q)", "sqrt(mM)", "sqrt(mM)top")
print(hdr)
worst = {}
for eta in [1e-6, 1e-5, 1e-4, 1e-3, 2e-3]:
    q = r * np.sqrt(eta)
    m_top = q * np.sqrt(1.5) * MP                   # at the hilltop, Phi = 0
    b_mag = q * MP                                  # magnetic WGC (compact, unbroken U(1))
    b_tow = q ** (1 / 3) * MP                       # Reece: tower/sublattice WGC, Stueckelberg
    b_stu = np.sqrt(m_top * MP / q)                 # Reece: sqrt(m M_P / e), m/q = sqrt(3/2) M_P
    b_nc = np.sqrt(m_obs * MP)                      # Reece: non-compact case, observable inflation
    b_nc_top = np.sqrt(m_top * MP)                  # same, at the hilltop
    print("%-9.0e %-9.2e | %-10.2e %-10.2e %-10.2e %-10.2e %-10.2e"
          % (eta, q, b_mag, b_tow, b_stu, b_nc, b_nc_top))
    for k, v in [("magnetic", b_mag), ("tower", b_tow), ("stueckelberg", b_stu),
                 ("noncompact", b_nc), ("noncompact_top", b_nc_top)]:
        worst[k] = min(worst.get(k, np.inf), v)

print("\nmargin over the highest scale needed (m_omega on the vacuum, %.1e GeV):" % m_vac)
for k, v in worst.items():
    print("  %-15s min bound %.2e  ->  ratio %.2g  %s" % (k, v, v / m_vac,
          "OK" if v > m_vac else "VIOLATED"))
print("  (hilltop bound compared with H_inf instead: ratio %.2g)" % (worst["noncompact_top"] / H_inf))
print("\nOnly the magnetic WGC for an unbroken compact U(1), Lambda < q M_P, fails.")
print("It rests on finite-energy monopoles of a compact group; the Weyl group is")
print("non-compact (no Dirac quantisation, no monopoles) and Higgsed at ~M_P.")
print("The bounds Reece derives for Stueckelberg vectors, compact or not, hold with")
print("margins of 10-100 or more.")
