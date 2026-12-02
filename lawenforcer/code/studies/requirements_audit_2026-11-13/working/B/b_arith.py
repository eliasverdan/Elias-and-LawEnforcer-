"""Agent B, requirements audit 13 Nov 2026: small arithmetic checks only (no new physics computation).

(1) Input (v): what Newton's constant implies for f2 Lambda^2 and f2, using CCM hep-th/0610241 eq. (3.41):
    coefficient of int R sqrt(g) = (96 f2 Lambda^2 - f0 c)/(24 pi^2)  [L, read at source via ar5iv]
    and the |phi|^2 coefficient (-2 a f2 Lambda^2 + e f0)/pi^2, with the Higgs kinetic coefficient a f0/(2 pi^2)
    (standard CCM normalisation; the canonical mass^2 is then 2(-2a f2 L^2 + e f0)/(a f0) = -4 f2 L^2/f0 + 2 e/a).
    Gauge normalisation: f0 g^2/(2 pi^2) = 1/4 [I: canonical normalisation of the visible coefficient f0/(2 pi^2)].
    The f0 c term is dropped in the gravity coefficient (c ~ Tr Y_R^dag Y_R ~ M_R^2, negligible: checked below).
(2) Input (iv): the sign pattern of a multiplicative (mass-independent) Casimir flow
    m_R^2(t) = m_R^2(Lambda) (1 + kappa C2(R) |t|), kappa > 0, for common-sign and opposite-sign boundaries.
"""
import math

MPL_RED = 2.435e18          # reduced Planck mass, GeV (M_bar^2 = 1/(8 pi G))
cases = {"Test LR (Lambda=1.345e15, g=0.5345)": (1.345e15, 0.5345),
         "Test A (Lambda=1.2e15, g=0.531)": (1.2e15, 0.531)}

print("(1) Input (v): f2 Lambda^2 fixed by Newton's constant")
# (96 f2 L^2)/(24 pi^2) = M_bar^2/2  ->  f2 L^2 = pi^2 M_bar^2 / 8
f2L2 = math.pi**2 * MPL_RED**2 / 8.0
print(f"  f2 Lambda^2 = pi^2 Mbar^2/8 = {f2L2:.3e} GeV^2")
for name, (L, g) in cases.items():
    f2 = f2L2 / L**2
    f0 = math.pi**2 / (2.0 * g**2)
    m2_nat = 4.0 * f2L2 / f0           # magnitude of the canonical a2 mass^2 (per unit trace ratio)
    print(f"  {name}: f2 = {f2:.2e}; f0 = {f0:.2f}; sqrt(4 f2 L^2/f0) = {math.sqrt(m2_nat):.2e} GeV")
    # Higgs tuning in CCM form: 4 f2 L^2/f0 ~ 2 e/a, with e/a ~ M_R^2 x (y_nu^2/a) <= M_R^2 for y_nu^2 <= a
    MR_needed = math.sqrt(m2_nat / 2.0)
    print(f"    Higgs a2 term cancelled by 2e/a needs M_R ~ sqrt(2 f2 L^2/f0) ~ {MR_needed:.2e} GeV (y_nu^2/a ~ 1)")
    for MR in (4.52e13, 1.88e14):
        print(f"    with M_R = {MR:.2e} GeV: 2 e/a <~ 2 M_R^2 = {2*MR**2:.2e} GeV^2 vs 4 f2 L^2/f0 = {m2_nat:.2e} "
              f"(ratio {2*MR**2/m2_nat:.1e})")
    # f0 c correction to gravity: c ~ 3 M_R^2 at most (three heavy states at the cap)
    c = 3 * (1.88e14)**2
    print(f"    f0 c / (96 f2 L^2) = {f0*c/(96*f2L2):.1e} (negligible)")
    # radial Majorana vev if its mass came from the a2 term with f2 fixed by G_N: w^2 ~ m2_nat / (2 lambda_eff)
    for lam in (0.1, 1.0, 4*math.pi):
        print(f"    w from the a2 term alone, quartic {lam:.2f}: w ~ {math.sqrt(m2_nat/(2*lam)):.1e} GeV "
              f"(record: w = 1.18e14 GeV)")

print()
print("(2) Input (iv): sign pattern under a multiplicative Casimir flow, m^2(t) = m^2(L)(1 + k C2 |t|)")
C2 = {"(1,2,2)": 1.5, "(15,2,2)": 5.5, "(6,1,1)": 2.5, "(10,1,3)": 6.5}
k_t = 0.05   # k |t|, any positive value: only the sign pattern is read
def run(m2, c):
    return m2 * (1 + k_t * c)
for label, sD, sM in (("common positive", +1, +1), ("common tachyonic", -1, -1),
                      ("Dirac-type positive, Majorana-type tachyonic", +1, -1),
                      ("Dirac-type tachyonic, Majorana-type positive", -1, +1)):
    d1, d15 = run(sD, C2["(1,2,2)"]), run(sD, C2["(15,2,2)"])
    m6, m10 = run(sM, C2["(6,1,1)"]), run(sM, C2["(10,1,3)"])
    iv_ok = d15 > d1             # (iv): (15,2,2) heavier than (1,2,2)
    orient_ok = m6 > m10         # orientation: sextet above decuplet
    print(f"  {label:48s}: (iv) {'right' if iv_ok else 'WRONG'}; orientation {'right' if orient_ok else 'WRONG'}"
          f"  [m2: 1:{d1:+.3f} 15:{d15:+.3f} 6:{m6:+.3f} 10:{m10:+.3f}]")
