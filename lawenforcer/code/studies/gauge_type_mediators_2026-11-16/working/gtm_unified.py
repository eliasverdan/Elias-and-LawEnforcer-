"""Screen GTM, addendum: the coupling condition g_R^2 L_R > g_4^2 L_4 against the possible sources of the boost weight.

Leading log, one loop. Weights a_6 ~ int alpha_4 dt, a_R ~ (1/2) int alpha_R dt from m_R to the boundary (the common
m^2(mu) factor is dropped, as in the referee's check). Inputs at m_R from the record (two loop): 1/alpha_4 = 38.9368,
1/alpha_R = 42.9733. b-values of the record's four contents as in working/referee/ref_gtm.py.
"""
import math

mR, i4, iR = 4.518e13, 38.9368, 42.9733
CONTENTS = [(-4, 11 / 3, "bidoublet + two triplets + two sextets (benchmark)"),
            (-14 / 3, 11 / 3, "bidoublet + two triplets"),
            (2 / 3, 26 / 3, "benchmark + (15,2,2)"),
            (4 / 3, 26 / 3, "full one-family menu")]


def I(b, i0, T0, T1):
    """int alpha dt from T0 to T1, with 1/alpha(T) = i0 - b T / 2 pi."""
    if abs(b) < 1e-12:
        return (T1 - T0) / i0
    return -(2 * math.pi / b) * math.log((i0 - b * T1 / (2 * math.pi)) / (i0 - b * T0 / (2 * math.pi)))


print("R = int alpha_R / int alpha_4 (needs R > 1). One-family window for the boost weight: a6 < p < a6 (1 + R)/2,")
print("so its relative width is (R - 1)/2.")
for b4, bR, name in CONTENTS:
    Tc = (iR - i4) * 2 * math.pi / (bR - b4)
    Mc = mR * math.exp(Tc)
    ic = i4 - b4 * Tc / (2 * math.pi)
    print(f"\n{name}: g_4 = g_R at {Mc:.3e} GeV, 1/alpha = {ic:.2f}")
    print("  (A) Pati-Salam unifies there (an SO(10)-type completion: one coupling above the crossing).")
    for b10 in (-20.0, 0.0, 20.0):
        row = []
        for lam in (1.0, 10.0, 1e3):
            T1 = Tc + math.log(lam)
            if b10 > 0 and ic - b10 * T1 / (2 * math.pi) <= 0:
                row.append("pole")
                continue
            common = I(b10, ic + b10 * Tc / (2 * math.pi), Tc, T1) if lam > 1 else 0.0
            R = (I(bR, iR, 0, Tc) + common) / (I(b4, i4, 0, Tc) + common)
            row.append(f"{R:.3f}")
        print(f"      b_unified = {b10:+.0f}: R at boundary = 1, 10, 1000 x crossing: {', '.join(row)}")
    print("  (B) Pati-Salam continues above the crossing (no unification).")
    Tp = 2 * math.pi * iR / bR if bR > 0 else float("inf")
    row = []
    for mu in (1.235e15, 1e16, 4e16, 1e17, 2.435e18):
        T = math.log(mu / mR)
        if T < Tp:
            R = I(bR, iR, 0, T) / I(b4, i4, 0, T)
            row.append(f"{mu:.1e}: R = {R:.3f}, window {100 * (R - 1) / 2:+.1f} %")
    print("      " + "; ".join(row))

print("\nIn (A) R < 1 for every boundary and every b_unified: below the crossing alpha_4 > alpha_R, above it the two")
print("weights grow by the same amount. So the coupling condition and a unified origin of the boost weight (X vectors,")
print("or any field of an SO(10) phase) exclude each other at leading log.")
