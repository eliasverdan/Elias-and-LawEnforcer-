"""One-loop gauge beta coefficients for Pati-Salam contents (TAF quick check, 28 Oct 2026).

beta(g) = -b g^3 / (16 pi^2), b = 11/3 C_A - 2/3 sum_Weyl T(R) - 1/3 sum_complex-scalar T(R)
(a real scalar counts 1/6 T(R)). b > 0 means asymptotically free.

Dynkin indices (fundamental T = 1/2):
  SU(4): T(4) = 1/2, T(6) = 1, T(10) = 3, T(15) = 4
  SU(2): T(2) = 1/2, T(3) = 2
"""
from fractions import Fraction as F

T4 = {1: F(0), 4: F(1, 2), 6: F(1), 10: F(3), 15: F(4)}
T2 = {1: F(0), 2: F(1, 2), 3: F(2)}
DIM4 = {1: 1, 4: 4, 6: 6, 10: 10, 15: 15}
DIM2 = {1: 1, 2: 2, 3: 3}


def b_coeffs(weyl, cscalars, rscalars=()):
    """weyl, cscalars, rscalars: lists of (d4, dL, dR, multiplicity)."""
    b4 = F(11, 3) * 4
    bL = F(11, 3) * 2
    bR = F(11, 3) * 2
    for fields, w in ((weyl, F(2, 3)), (cscalars, F(1, 3)), (rscalars, F(1, 6))):
        for d4, dL, dR, m in fields:
            b4 -= w * m * T4[d4] * DIM2[dL] * DIM2[dR]
            bL -= w * m * T2[dL] * DIM4[d4] * DIM2[dR]
            bR -= w * m * T2[dR] * DIM4[d4] * DIM2[dL]
    return b4, bL, bR


families = [(4, 2, 1, 3), (4, 1, 2, 3)]  # (4,2,1) + (4bar,1,2) per family, 3 families (4bar counts as 4)

cases = {
    "strict K2 minimal: (10,1,3)+(10,3,1)+(1,2,2) complex": [(10, 1, 3, 1), (10, 3, 1, 1), (1, 2, 2, 1)],
    "strict K2, no LR partner: (10,1,3)+(1,2,2)": [(10, 1, 3, 1), (1, 2, 2, 1)],
    "strict K2 + (15,2,2)": [(10, 1, 3, 1), (10, 3, 1, 1), (1, 2, 2, 1), (15, 2, 2, 1)],
    "product form (excluded by K2): (4,1,2)+(4,2,1)+(1,2,2)": [(4, 1, 2, 1), (4, 2, 1, 1), (1, 2, 2, 1)],
}

print("b > 0: asymptotically free.  Order: b_SU(4), b_SU(2)L, b_SU(2)R")
for name, cs in cases.items():
    b4, bL, bR = b_coeffs(families, cs)
    flag = "TAF possible (gauge)" if min(b4, bL, bR) > 0 else "NOT TAF: Landau pole"
    print(f"{name:58s}  b4 = {str(b4):>6s}  bL = {str(bL):>6s}  bR = {str(bR):>6s}   {flag}")

# Landau-pole scale for SU(2)_R in the strict-K2 minimal case, from g_R ~ 0.5 at m_R = 4.5e13 GeV
import math
_, _, bR = b_coeffs(families, cases["strict K2 minimal: (10,1,3)+(10,3,1)+(1,2,2) complex"])
inv_g2 = 1 / 0.5 ** 2
t_pole = inv_g2 / (2 * float(-bR) / (16 * math.pi ** 2))
print(f"\nSU(2)_R Landau pole (one loop, g_R(m_R) = 0.5): ln(mu/m_R) = {t_pole:.1f}, "
      f"mu ~ 10^{math.log10(4.5e13) + t_pole / math.log(10):.0f} GeV (far above M_Pl)")
