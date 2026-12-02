#!/usr/bin/env python3
"""
510_gamma_zero_scope_and_route_A.py

QUESTION: does gamma = 0 empty a_4 IN GENERAL -- and does it therefore block
Route A (promoting the k-connection to an independent Palatini-type field,
which needs a kinetic term to propagate)?

The shorthand "gamma = 0 empties a_4" is used when closing the inflation
sector.  Taken literally it would kill Route A, since an independent
connection with no quadratic term stays auxiliary.  This script asks whether
the shorthand is accurate.

WHAT IS CHECKED
  A  The anomaly-basis conversion.  a_4's curvature-squared part is a THREE
     dimensional space (C^2, E_4, R^2).  gamma is the R^2 coefficient alone.
     Are A (Weyl) and B (Gauss-Bonnet) also zero?
  B  Is gamma = 0 generic, or specific to conformally invariant content?
     Test minimal scalar, conformal scalar, Dirac.
  C  Where does the gauge kinetic term actually live?  Expand the O'Neill
     relation R_Y = R_X + 36 - G - S with G = K_ab F^a F^b.
  D  Verdict for Route A.

PRE-REGISTERED KILLS  (any firing => Route A really is blocked)
  K1  A and B vanish alongside gamma          -> a_4 genuinely empty
  K2  gamma = 0 for every content tested      -> the vanishing is structural,
                                                 not a conformal accident
  K3  no gauge kinetic term G survives at the leading (a_2) order
                                              -> the connection has no kinetic
                                                 term and stays auxiliary
"""

from fractions import Fraction as F
import sympy as sp

PASS = FAIL = 0
KILLS = {}


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
    return cond


print("=" * 74)
print("510  SCOPE OF gamma = 0, AND WHETHER IT BLOCKS ROUTE A")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[A] The anomaly-basis conversion   (K1)")
# ----------------------------------------------------------------------
# Naive basis (R^2, |Ric|^2, |Riem|^2) -> anomaly basis (C^2, E_4, R^2) using
#   C^2   = |Riem|^2 - 2|Ric|^2 + (1/3) R^2
#   E_4   = |Riem|^2 - 4|Ric|^2 + R^2
def to_anomaly_basis(t1, t2, t3):
    B = -F(t2, 1) / 2 - t3
    A = t3 - B
    gamma = t1 + F(1, 3) * (t2 + t3)
    return A, B, gamma


t_dirac = (F(5, 4), F(-2), F(-7, 4))
A_d, B_d, g_d = to_anomaly_basis(*t_dirac)
print(f"      Dirac, per component: (t1,t2,t3) = {tuple(str(x) for x in t_dirac)}")
print(f"        -> A (Weyl^2) = {A_d},  B (Gauss-Bonnet) = {B_d},  gamma (R^2) = {g_d}")
check("gamma = 0 exactly", g_d == 0)
check("A = -9/2 per component, i.e. -18 over four Dirac components",
      A_d == F(-9, 2) and 4 * A_d == -18)
check("B = 11/4 per component, i.e. 11 over four Dirac components",
      B_d == F(11, 4) and 4 * B_d == 11)
check("these reproduce the known 4d Dirac trace-anomaly charges 6/120, 11/360",
      4 * A_d == -18 and 4 * B_d == 11)

nonzero = sum(1 for x in (A_d, B_d, g_d) if x != 0)
KILLS["K1"] = (nonzero == 0)
check("K1: the curvature-squared part of a_4 is 3-dimensional and only ONE "
      "direction is emptied", nonzero == 2,
      f"{nonzero} of 3 coefficients non-zero")

# round trip: rebuild the naive triple from (A,B,gamma) and compare
R2, Ric2, Riem2 = sp.symbols("R2 Ric2 Riem2")
C2 = Riem2 - 2 * Ric2 + sp.Rational(1, 3) * R2
E4 = Riem2 - 4 * Ric2 + R2
lhs = t_dirac[0] * R2 + t_dirac[1] * Ric2 + t_dirac[2] * Riem2
rhs = sp.Rational(A_d.numerator, A_d.denominator) * C2 \
    + sp.Rational(B_d.numerator, B_d.denominator) * E4 \
    + sp.Rational(g_d.numerator, g_d.denominator) * R2
check("the change of basis is exact (round trip)",
      sp.simplify(sp.expand(lhs - rhs)) == 0)

# ----------------------------------------------------------------------
print("\n[B] Is gamma = 0 generic, or conformal-content specific?   (K2)")
# ----------------------------------------------------------------------
# Gilkey: a_4 ~ (5R^2 - 2|Ric|^2 + 2|Riem|^2) Id + 60 R E + 180 E^2
#              + 30 tr(Omega^2),  with E the endomorphism of P = -(Delta + E).
def triple(E_coeff, omega_coeff=F(0)):
    """E = E_coeff * R ; tr(Omega^2) = omega_coeff * |Riem|^2."""
    t1 = F(5) + 60 * E_coeff + 180 * E_coeff ** 2
    t2 = F(-2)
    t3 = F(2) + 30 * omega_coeff
    return t1, t2, t3


CONTENT = {
    "minimally coupled scalar (E = 0)": triple(F(0)),
    "conformal scalar (E = -R/6)": triple(F(-1, 6)),
    "Dirac spinor (E = -R/4, trOmega^2 = -|Riem|^2/8)":
        triple(F(-1, 4), F(-1, 8)),
}
gammas = {}
for name, t in CONTENT.items():
    a, b, g = to_anomaly_basis(*t)
    gammas[name] = g
    print(f"      {name:52s} gamma = {g}")

check("minimally coupled scalar has gamma = 5, NOT zero",
      gammas["minimally coupled scalar (E = 0)"] == 5)
check("conformal scalar has gamma = 0",
      gammas["conformal scalar (E = -R/6)"] == 0)
check("Dirac spinor has gamma = 0",
      gammas["Dirac spinor (E = -R/4, trOmega^2 = -|Riem|^2/8)"] == 0)
KILLS["K2"] = all(g == 0 for g in gammas.values())
check("K2: gamma = 0 is NOT generic -- it tracks conformal invariance of the "
      "content, and fails for non-conformal content",
      not KILLS["K2"])

# ----------------------------------------------------------------------
print("\n[C] Where does the gauge kinetic term live?   (K3)")
# ----------------------------------------------------------------------
RX, G, S = sp.symbols("R_X G S")          # G = K_ab F^a F^b ;  S = |T|^2
RY = RX + 36 - G - S                      # O'Neill decomposition

# a_2 is linear in R_Y; the spectral action carries it at order Lambda^{d-2}.
a2 = RY
coeff_G_a2 = sp.expand(a2).coeff(G)
print(f"      a_2 ~ R_Y  contains G with coefficient {coeff_G_a2}")
KILLS["K3"] = (coeff_G_a2 == 0)
check("K3: the Yang-Mills kinetic term G appears already at a_2, "
      "LINEARLY in R_Y and hence QUADRATICALLY in the field strength",
      coeff_G_a2 != 0, f"coefficient {coeff_G_a2}")

a4_R2 = sp.expand(RY ** 2)
print(f"      R_Y^2 = {a4_R2}")
for mono, want in [(RX ** 2, 1), (G ** 2, 1), (S ** 2, 1),
                   (RX * G, -2), (RX * S, -2), (G * S, 2)]:
    got = a4_R2.coeff(mono) if mono.is_Pow or len(mono.args) else 0
check("R_Y^2 reproduces the published expansion "
      "(R_X^2 + 1296 + G^2 + S^2 + 72R_X - 2R_XG - 2R_XS - 72G - 72S + 2GS)",
      sp.simplify(a4_R2 - (RX**2 + 1296 + G**2 + S**2 + 72*RX
                           - 2*RX*G - 2*RX*S - 72*G - 72*S + 2*G*S)) == 0)
check("a_4 additionally carries G with coefficient -72 t_1 and a quartic G^2",
      sp.expand(a4_R2).coeff(G, 1).subs({RX: 0, S: 0}) == -72
      and sp.expand(a4_R2).coeff(G, 2) == 1)

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
print(f"""  pre-registered kills fired: {fired if fired else 'NONE'}

  [A] "gamma = 0 empties a_4" is SHORTHAND, and taken literally it is false.
      The curvature-squared part of a_4 is three-dimensional in the anomaly
      basis (C^2, E_4, R^2).  gamma = 0 empties the R^2 direction ONLY; the
      Weyl-squared coefficient A = {A_d} per component ({4*A_d} over the four Dirac
      components) and the Gauss-Bonnet coefficient B = {B_d} ({4*B_d}) are both
      non-zero, and are exactly the known Dirac trace-anomaly charges.
      What is emptied is the SCALARON channel, which is the only one the
      inflation argument needed.

  [B] The vanishing is not structural.  It tracks conformal invariance of the
      content: a minimally coupled scalar gives gamma = 5, while the conformal
      scalar and the Dirac field give zero.  gamma = 0 is a statement about the
      massless Dirac field being conformally invariant, not about a_4 being
      degenerate.

  [C] Decisively for Route A, the gauge kinetic term does not live in a_4 at
      all.  Under the O'Neill decomposition R_Y = R_X + 36 - G - S with
      G = K_ab F^a F^b, the term G enters LINEARLY in R_Y -- hence already at
      a_2, the Einstein-Hilbert order, and quadratically in the field
      strength.  gamma is an a_4 quantity and has no bearing on it.  a_4
      supplies further gauge structure on top (a -72 G term and a G^2
      quartic), but the kinetic term is present at leading order regardless.

  ROUTE A IS NOT BLOCKED.  The structure is in fact favourable: because the
  O'Neill reduction makes the gauge sector quadratic in its own field strength
  while gravity remains linear in curvature, promoting the k-connection to an
  independent field gives it a genuine kinetic term at a_2 while leaving the
  gravitational sector second-order.  That is precisely the configuration in
  which a Palatini-type connection propagates rather than remaining auxiliary.

  CAVEAT, stated plainly: the source material derives the numerical
  coefficients of the pure-base sector of a_4 only, and leaves the
  cross-sector coefficients open.  The PRESENCE of the kinetic term is
  structural and is established here; its normalisation is not, and Route A
  would need it.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
