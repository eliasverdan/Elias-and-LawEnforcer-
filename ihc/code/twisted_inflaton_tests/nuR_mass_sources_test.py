"""Which right-handed-neutrino mass sources are allowed, and which are light on the RP^4 saddle?
(paper 4, Prop. 5: l = number of nu_R much lighter than the saddle's Hubble rate H_s)

Rules: Weyl weight of the operator (sqrt g has +4, so a Lagrangian term needs weight -4); no dimensionful
constant (Principle S); invariance under the gauged reflection (CP on the SM; nu_R is a singlet, so only
the parity of the scalar and of the bilinear matter); couplings non-polynomial in sqrt F are admitted by the
same rule paper 3 uses for f(Phi/sqrt F) R Rtilde and paper 4 for c (Phi/sqrt F) G Gtilde.
Bilinears (nonthermal_N_test.py): Nbar N even, Nbar i g5 N odd (in the basis where the allowed mass is even).

On the saddle (Einstein gauge F = M^2): twisted fields have no constant mode and vanish (Phi = 0 at the
hilltop start, sigma = 0, paper 4 Section 8); sqrt F = M; the Higgs vanishes (no constant mode at xi_H < 0,
which gives it a positive mass).
"""
H_s = 1.6e13      # GeV, Hubble rate of the saddle (H_inf)
M = 2.435e18
sources = [
    # name, scalar, weight of scalar, parity of scalar, bilinear needed, value on saddle, value today (GeV)
    ("sqrt F (as in Phi/sqrt F)", "sqrt F", -1, +1, "Nbar N (even)", M, M),
    ("Phi (inflaton)", "Phi", -1, -1, "Nbar i g5 N (odd)", 0.0, 5.4e19),
    ("sigma (CP-odd scalar)", "sigma", -1, -1, "Nbar i g5 N (odd)", 0.0, 1e15),
    ("bare mass M_N", "-", 0, +1, "Nbar N", None, None),
    ("Phi^2/sqrt F", "Phi^2/sqrtF", -1, +1, "Nbar N (even)", 0.0, 5.4e19 ** 2 / M),
]
print("%-28s %-8s %-7s %-20s %-12s %-14s %s" % ("source", "weight", "parity", "bilinear", "allowed", "on saddle", "nu_R on saddle"))
for name, sc, w, par, bil, v_s, v_now in sources:
    allowed = (w == -1)            # -1 (scalar) - 3/2 - 3/2 = -4
    if name.startswith("bare"):
        print("%-28s %-8s %-7s %-20s %-12s %-14s %s" % (name, "0", "+", bil, "no (Principle S)", "-", "-"))
        continue
    light = "light (mass 0)" if v_s == 0 else "heavy if y >> %.0e" % (H_s / v_s)
    print("%-28s %-8d %-7s %-20s %-12s %-14s %s" % (name, w, "+" if par > 0 else "-", bil, "yes" if allowed else "no",
                                                   "%.1e" % v_s, light))
print("""
Reading.
 * A nu_R mass from a twisted field (Phi_v, as in the non-thermal leptogenesis route, or sigma) vanishes on the
   saddle: that nu_R counts as light in Prop. 5. A mass from sqrt F (or Phi^2/sqrt F) is allowed by the same
   rules, is reflection-even and equals y M on the saddle: that nu_R is heavy there if y >> 7e-6, i.e. if its
   mass today is >> ~1e13 GeV (sqrt F = M today too). Phi^2/sqrt F vanishes on the saddle like Phi.
 * So l = number of nu_R whose mass comes (mainly) from twisted vevs or that are lighter than ~1e13 GeV.
   Examples: (a) all three masses from sqrt F with M_N >> 1e13 GeV: l = 0, RP^4 survives for every counterterm;
   (b) N1 from Phi_v (the non-thermal route, M1 ~ 3e12) and N2, N3 heavy from sqrt F: l = 1, odd, RP^4 fails
   for one class of K mod 8; (c) N1 from Phi_v and a second light nu_R: l = 2, survives for every counterterm.
 * Seesaw with m_atm needs the heaviest M_N ~ 6e14 y_D^2 GeV: an O(1) Dirac Yukawa puts N3 well above H_s
   (heavy on the saddle if its mass is from sqrt F).
 * Nothing here fixes l; it is a choice of mass sources. Paper 4 can state the rule: l counts the nu_R whose
   Majorana mass on the saddle is small, which includes every mass that comes from a twisted vev.""")
