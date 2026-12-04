"""I1/I2/I3 checks.

I1: Gilkey a4 R^2 coefficient for the Lichnerowicz operator: E = -R/4 (correct) versus E = +R/4 (the old sign).
I2: the a6 cross terms R_F x (R_X^2, Ric_X^2, Riem_X^2) on a product Y = X x F with constant R_F, from Gilkey/
    Vassilevich a6 (Phys. Rept. 388 (2003) eq. 4.29), compared with the factorised a2(F) x a4(X); then the
    dynamical R_X^2 coefficient gamma = t1 + (t2 + t3)/3 in the (C^2, E4, R^2) basis.
I3: the tower synthesis' A_s cap, A_s <= 6 N H_peak^2 / (24 pi^2 Mpl^2), at the record's H_peak.
"""
from fractions import Fraction as Fr
import math

# ---------------------------------------------------------------- I1
def a4_triple(Ecoef):
    # Gilkey a4 x 360: 5R^2 - 2Ric^2 + 2Riem^2 + 60 R E + 180 E^2 + 30 tr(Omega^2), with E = Ecoef * R and
    # tr Omega^2 = -(1/8) Riem^2 per spinor component
    t1 = 5 + 60 * Ecoef + 180 * Ecoef ** 2
    t2 = Fr(-2)
    t3 = 2 + 30 * Fr(-1, 8)
    return t1, t2, t3


for name, Ec in (("correct E = -R/4", Fr(-1, 4)), ("old sign E = +R/4", Fr(1, 4))):
    t1, t2, t3 = a4_triple(Ec)
    gamma = t1 + (t2 + t3) / 3
    print("I1 %-18s naive (R^2, Ric^2, Riem^2) = (%s, %s, %s); dynamical R^2 gamma = %s"
          % (name, t1, t2, t3, gamma))
print("   (the old c(R^2) = 125/4 is t1 at E = +R/4: %s)" % a4_triple(Fr(1, 4))[0])

# ---------------------------------------------------------------- I2
# cross terms linear in R_F, quadratic in base curvature; E = -(R_X + R_F)/4, Omega = Omega_X + Omega_F
# geometric part (weight 1/7!): 35/9 R^3 -> 3*35/9 R_F R_X^2; -14/3 R Ric^2 -> -14/3 R_F Ric_X^2;
#                                 +14/3 R Riem^2 -> +14/3 R_F Riem_X^2 (other cubic invariants have no cross terms)
geo = {"R2": Fr(35, 3), "Ric2": Fr(-14, 3), "Riem2": Fr(14, 3)}
# E/Omega part (weight 1/360):
#   5 R tr(Om^2): 5 R_F (-1/8) Riem_X^2
#   60 E^3: 60 * (-1/64) * 3 R_F R_X^2
#   30 E tr(Om^2): 30 (-1/4) R_F (-1/8) Riem_X^2
#   30 E^2 R: 30 (1/16) 3 R_F R_X^2
#   5 E R^2: 5 (-1/4) 3 R_F R_X^2
#   -2 E Ric^2: -2 (-1/4) R_F Ric_X^2
#   +2 E Riem^2: 2 (-1/4) R_F Riem_X^2
eom = {"R2": 60 * Fr(-1, 64) * 3 + 30 * Fr(1, 16) * 3 + 5 * Fr(-1, 4) * 3,
       "Ric2": -2 * Fr(-1, 4),
       "Riem2": 5 * Fr(-1, 8) + 30 * Fr(-1, 4) * Fr(-1, 8) + 2 * Fr(-1, 4)}
cross = {k: geo[k] / 5040 + eom[k] / 360 for k in geo}
print("\nI2 explicit a6 cross terms (coefficients of R_F x ...):",
      {k: str(v) for k, v in cross.items()})
# factorised: a2(F) per component = (R_F/6 + E_F) = -R_F/12 ; a4(X) = (1/360)(5/4, -2, -7/4)
fac = {k: Fr(-1, 12) * v / 360 for k, v in zip(("R2", "Ric2", "Riem2"), a4_triple(Fr(-1, 4)))}
print("   factorised a2(F) x a4(X):            ", {k: str(v) for k, v in fac.items()})
print("   agree:", all(cross[k] == fac[k] for k in cross))
gamma6 = cross["R2"] + (cross["Ric2"] + cross["Riem2"]) / 3
print("   dynamical R_X^2 coefficient of the a6 cross term: gamma = %s" % gamma6)
print("   the R_Y^3 piece alone (35/9 x 3 R_F R_X^2 / 7!) = %s is cancelled by the rest" % (geo["R2"] / 5040))

# ---------------------------------------------------------------- I3
Hpeak, Mpl = 5.828e13, 2.435e18
for N in (50, 57, 60):
    Mcap = Hpeak * math.sqrt(6.0 / N)
    As_max = N ** 2 * Mcap ** 2 / (24 * math.pi ** 2 * Mpl ** 2)
    Mneed = math.sqrt(2.10e-9 * 24 * math.pi ** 2 * Mpl ** 2) / N
    print("\nI3 N = %d: M_eff cap = %.3g GeV, A_s(max) = %.3g (target 2.10e-9, ratio %.2f); M_eff needed = %.3g GeV"
          % (N, Mcap, As_max, 2.10e-9 / As_max, Mneed))
print("   A_s(max) grows only linearly in N: closing the gap at the cap needs N = %.0f e-folds"
      % (57 * 2.10e-9 / (57 ** 2 * (Hpeak * math.sqrt(6 / 57.)) ** 2 / (24 * math.pi ** 2 * Mpl ** 2))))
