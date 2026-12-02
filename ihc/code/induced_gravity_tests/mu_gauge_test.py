"""
Adoption 3: 'quantisation in the Einstein gauge, mu fixed in Planck units'. Can it be derived?  (4 Oct 2026)

Model: the paper's scalar sector, with a Phi quartic added so Phi enters the loop. sigma^2 = 4 beta chi (Weyl weight -1), Phi (weight -1).
  F = sigma^2 + eta Phi^2 ,  V = sigma^4/(16 beta) + lambda Phi^4/4  (Prop. 7 with V_m = lambda Phi^4/4).
  Einstein gauge F = M^2 gives U = (M^2 - eta Phi^2)^2/(16 beta)  [paper Eq. (Uweyl)].
One-loop Coleman-Weinberg term V1 = sum_i m_i^4 [ln(m_i^2/mu^2) - 3/2]/(64 pi^2), m_i^2 = eigenvalues of the
field-space Hessian of V (flat-space toy: kinetic mixing and graviton loops left out; enough for the scaling question).

M1  Fixed mu breaks the symmetry; mu^2 = z^2 Omega (Omega a field of Weyl weight -2) keeps it.
M2  Gauge independence: compute the physical (gauge-invariant) potential U(r), r = Phi/sigma, in the Einstein gauge
    (F = M^2) and in a Jordan-like gauge (sigma = M): identical with field-dependent mu, different with fixed mu.
M3  Which Omega? Omega must be nowhere zero on the saddle (else ln mu diverges). A twisted Phi vanishes on a
    hypersurface, so Omega = Phi^2 is excluded; Omega must contain chi. Residual choice (F vs sigma^2) changes
    only finite one-loop terms, which vanish at Phi = 0 up to a constant shift of z.
"""
import sympy as sp, numpy as np
s, P, beta, eta, z, mu0, lam = sp.symbols('sigma Phi beta eta z mu0 lambda', positive=True)
F = s**2 + eta*P**2
lamq = sp.Rational(1, 10)            # Phi quartic, so that Phi enters the loop masses
V = s**4/(16*beta) + lamq*P**4/4
Hm = sp.hessian(V, (s, P))
print("=" * 78); print(" M1  WHAT A FIXED mu DOES"); print("=" * 78)
print(f"  Hessian of V: {Hm.tolist()}   (homogeneous of degree 2)")
def V1(Omega):        # one-loop potential, mu^2 = Omega (fixed mu: Omega = mu0^2)
    ev = [sp.simplify(e) for e in Hm.eigenvals().keys() if sp.simplify(e) != 0]
    return sum(e**2*(sp.log(e/Omega) - sp.Rational(3, 2)) for e in ev)/(64*sp.pi**2)
for name, Om in [("fixed mu", mu0**2), ("mu^2 = z^2 F", z**2*F), ("mu^2 = z^2 sigma^2", z**2*s**2)]:
    v = V1(Om)
    euler = sp.simplify(s*sp.diff(v, s) + P*sp.diff(v, P) - 4*v)      # = 0 iff homogeneous of degree 4 (scale invariant)
    print(f"  {name:22s}: Euler operator (sigma d_sigma + Phi d_Phi - 4) V1 = {euler}")
print("""  => With a fixed mu the one-loop potential is not scale invariant: the residual term is the trace anomaly,
     an explicit breaking of the symmetry by the regulator. In the GAUGED theory that is a gauge anomaly, which a
     consistent gauge theory cannot have. With mu^2 = z^2 Omega the breaking is absent at this order
     (Englert-Truffin-Gastmans 1976; Shaposhnikov-Zenhausern 2009; Ghilencea 2016, 2019).
  => A field-dependent mu is REQUIRED, by gauge consistency, and independently by Principle S applied to the
     quantum theory (a fixed mu is a dimensionful constant).""")

print("\n" + "=" * 78); print(" M2  GAUGE (FRAME) INDEPENDENCE OF THE PHYSICAL POTENTIAL"); print("=" * 78)
M = 1.0; bv = 1.0; ev_ = 0.1; zv = 1.0     # loop-sized couplings so the effect is visible (beta = 4.8e8 hides it)
def U_phys(r, gauge, Om_kind):
    # field values on the gauge orbit through ratio r = Phi/sigma
    if gauge == "Einstein":      # F = M^2
        sig = M/np.sqrt(1 + ev_*r**2); Ph = r*sig
    else:                         # Jordan-like: sigma = M
        sig = M; Ph = r*M
    subs = {s: sig, P: Ph, beta: bv, eta: ev_, z: zv, mu0: M}
    Om = {"fixed": mu0**2, "F": z**2*F, "sigma2": z**2*s**2}[Om_kind]
    Ftot = float(F.subs(subs))
    Vt = float((V + V1(Om)).subs(subs))
    return M**4*Vt/Ftot**2          # Einstein-frame (gauge-invariant) potential U = M^4 V/F^2
print(f"  {'r = Phi/sigma':>14s} {'regulator':>10s} {'U Einstein gauge':>20s} {'U Jordan gauge':>20s} {'rel. diff':>10s}")
for Omk in ("F", "fixed"):
    for r in (0.5, 5.0, 20.0):
        a = U_phys(r, "Einstein", Omk); b = U_phys(r, "Jordan", Omk)
        print(f"  {r:14.1f} {Omk:>10s} {a:20.10e} {b:20.10e} {abs(a-b)/abs(a):10.1e}")
print("""  => With mu^2 = z^2 F the two gauges give the same physical potential to machine precision: the choice of gauge
     is a choice of coordinates on the gauge orbit. With a fixed mu they differ: that is the Jordan/Einstein
     frame inequivalence of Kamenshchik-Steinwachs, which a field-dependent mu removes.""")

print("\n" + "=" * 78); print(" M3  WHICH FIELD SETS mu?"); print("=" * 78)
print("""  Omega must have Weyl weight -2 and be NOWHERE ZERO on the saddle, or ln(mu) diverges there.
    Omega = Phi^2 : a twisted Phi vanishes on a hypersurface of RP^4 (Prop. 3(ii)), and Phi = 0 on the saddle -> EXCLUDED.
    Omega must therefore contain chi:  Omega = a F + b Phi^2  with a > 0  (F = 4 beta chi + eta Phi^2 > 0 everywhere).
  Residual choice: compare Omega = F with Omega = sigma^2 (= F - eta Phi^2):""")
for r in (1e-6, 0.5, 5.0, 20.0):
    a = U_phys(r, "Einstein", "F"); b = U_phys(r, "Einstein", "sigma2"); tree = M**4*float((V/F**2).subs({s: M/np.sqrt(1+ev_*r**2), P: r*M/np.sqrt(1+ev_*r**2), beta: bv, eta: ev_}))
    print(f"    r = {r:7.1g}:  U(F) - U(sigma^2) = {a-b:+.3e}   relative to tree U: {(a-b)/tree:+.2e}")
print("""  => On the saddle (Phi = 0) the choices coincide: mu is fixed in Planck units with a dimensionless constant.
     Away from Phi = 0 they differ by a finite one-loop term, suppressed by the loop factor relative to the tree
     potential: a scheme choice that matters for the one-loop shape of the inflationary plateau (paper 3), not
     for any result of paper 2 (all of which are statements on the saddle or about scaling).""")

print("\n" + "=" * 78); print(" SUMMARY"); print("=" * 78)
print("""  - Fixed mu: an explicit breaking of the gauged Weyl symmetry by the regulator (a gauge anomaly), and a
    dimensionful constant forbidden by Principle S. Excluded on two independent grounds.
  - mu^2 = z^2 Omega with Omega of Weyl weight -2: keeps the symmetry, and makes the physical potential the same
    in every gauge. The Einstein gauge is then a convenience, not an assumption; the frame inequivalence is gone.
  - Omega must be nowhere zero on the saddle: a twisted Phi cannot set the scale, so Omega contains chi. In the
    Einstein gauge on the saddle every admissible choice is 'mu fixed in Planck units'.
  - What is left is a scheme choice (the coefficient b, and z) that shifts finite one-loop terms away from the
    saddle. No result of paper 2 depends on it.
  => Adoption 3 is DERIVED from gauge consistency (or Principle S) plus the twist, up to a scheme choice that
     paper 2 does not use. Caveat: flat-space toy for the matter loop; the graviton loop is not included, and
     the statement that Weyl-invariant regularisation is anomaly-free at higher loops is cited, not proved.""")
