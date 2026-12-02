"""Referee B, check 5 (9 Nov 2026): B secs. 2.3 (e) and 5.2 (TAF), and working/B/b2_taf_x_estimate.py.

(1) b = (b4, bL, bR) for the product-form content and the strict-K2 content, from the record's formula (crux l.2831).
(2) One-loop TAF ratio r = g4^2/gR^2 -> bR/b4.
(3) The X_R-only rescaled system of b2 (coefficients verified in r2_beta_functional.py): ALL complex fixed points, exactly
    (resultant in x), and whether any is real; nullcline statements.
(4) An extension b2 does not have (ESTIMATE, for the prior only): the singlet Yukawa y (psi^c_i . X_R) N_i, family-
    diagonal, with its own TAF fixed ratio eta = y^2/gR^2; the X quartic gets +12 eta (anomalous) and -6 eta^2 (box,
    alpha only; r2 (3)). The Yukawa's own one-loop beta: 16 pi^2 beta_y = y [c_y y^2 - 3 (15/8 g4^2 + 3/4 gR^2)], with
    c_y the sum of the three leg anomalous dimensions (gamma_X = 3 y^2, gamma_psi = y^2/2, gamma_N = 4 y^2 per 16 pi^2;
    vertex corrections vanish at one loop for a single Yukawa with a singlet leg) -> c_y = 7.5. A scan over c_y in [4, 12]
    brackets that bookkeeping.
Run: py -3.11 -B r5_taf_check.py > r5_taf_check_output.txt
"""
from fractions import Fraction as Fr
import numpy as np
import sympy as sp

print("(1) ONE-LOOP b, three families, b = (11/3) C2(G) - (2/3) sum T(Weyl) - (1/3) sum T(complex scalars)")
fam = Fr(4)                      # three families subtract 4 from each b_a (crux l.2832)


def b_of(scalars):
    b4 = Fr(44, 3) - fam - Fr(1, 3) * sum(s[0] for s in scalars)
    bL = Fr(22, 3) - fam - Fr(1, 3) * sum(s[1] for s in scalars)
    bR = Fr(22, 3) - fam - Fr(1, 3) * sum(s[2] for s in scalars)
    return b4, bL, bR


# T-indices (T4, TL, TR) of complex scalars
XR = (Fr(1), Fr(0), Fr(2))       # (4bar,1,2): 2 SU(4) fundamentals, 4 SU(2)_R doublets
XL = (Fr(1), Fr(2), Fr(0))
PHI = (Fr(0), Fr(1), Fr(1))
DR = (Fr(9), Fr(0), Fr(20))      # (10,1,3): T4(10)*3, TR = 10*T(3) = 20
DL = (Fr(9), Fr(20), Fr(0))
S15 = (Fr(16), Fr(15), Fr(15))   # (15,2,2): T4 = 4*4, TL = 15*2*(1/2)... per crux l.2833 conventions
for name, sc in (("product form X_R + X_L + Phi", [XR, XL, PHI]),
                 ("strict K2 Delta_R + Delta_L + Phi", [DR, DL, PHI]),
                 ("product form + (15,2,2)", [XR, XL, PHI, S15])):
    print(f"    {name:34s}: (b4, bL, bR) = {tuple(str(x) for x in b_of(sc))}")
b4, bL, bR = b_of([XR, XL, PHI])
print(f"(2) TAF ratio r* = g4^2/gR^2 -> bR/b4 = {bR / b4} = {float(bR / b4):.6f} (one loop; g_L = g_R by parity)")

# ---------------------------------------------------------------- (3) exact fixed points of b2's system
x, y = sp.symbols('x y')
r = sp.Rational(7, 30)
bRs = sp.Rational(7, 3)
lin = 2 * bRs - (sp.Rational(45, 2) * r + 9)
Fx = 48 * x**2 + 48 * x * y + 12 * y**2 + (sp.Rational(27, 32) * r**2 + sp.Rational(27, 8) * r + sp.Rational(9, 8)) + lin * x
Fy = 24 * x * y + 24 * y**2 + sp.Rational(9, 4) * r * (r - 1) + lin * y
res = sp.Poly(sp.resultant(Fx, Fy, y), x)
roots = [complex(z) for z in sp.Poly(res, x).nroots(n=30)]
print()
print("(3) b2's X_R-only TAF system at r = 7/30: all fixed points (resultant in x, then y)")
print(f"    lin = 2 bR - 12 C2 = {lin} = {float(lin):.6f}; resultant degree {res.degree()}")
nreal = 0
for xr in roots:
    ys = sp.Poly(Fy.subs(x, xr), y).nroots(n=30)
    for yr in ys:
        val = complex(Fx.subs({x: xr, y: yr}))
        if abs(val) < 1e-8:
            isreal = abs(xr.imag) < 1e-12 and abs(complex(yr).imag) < 1e-12
            nreal += isreal
            print(f"    x = {xr.real:+.6f}{xr.imag:+.6f}i, y = {complex(yr).real:+.6f}{complex(yr).imag:+.6f}i"
                  f"   real: {isreal}")
print(f"    real fixed points: {nreal}  -> b2's 'no real one-loop fixed flow' is exact for this subsystem (THEOREM-level, one loop)")

# ---------------------------------------------------------------- (4) with the singlet Yukawa
print()
print("(4) WITH THE SINGLET YUKAWA (ESTIMATE): fixed ratio eta* = y^2/gR^2, then the X_R quartic system")
for cy in (sp.Integer(4), sp.Rational(15, 2), sp.Integer(12)):
    # d eta/ds = eta [2 c_y eta - 2*3*(15/8 r + 3/4) + 2 bR]  (s: ds = gR^2 dt / 16 pi^2)
    eta = (6 * (sp.Rational(15, 8) * r + sp.Rational(3, 4)) - 2 * bRs) / (2 * cy)
    if eta <= 0:
        print(f"    c_y = {cy}: no positive Yukawa fixed ratio"); continue
    Fx2 = Fx - 6 * eta**2 + 12 * eta * x
    Fy2 = Fy + 12 * eta * y
    res2 = sp.Poly(sp.resultant(Fx2, Fy2, y), x)
    rr = [complex(z) for z in res2.nroots(n=30)]
    real_fp = []
    for xr in rr:
        if abs(xr.imag) > 1e-10:
            continue
        for yr in sp.Poly(Fy2.subs(x, xr.real), y).nroots(n=30):
            yc = complex(yr)
            if abs(yc.imag) < 1e-10 and abs(complex(Fx2.subs({x: xr.real, y: yc.real}))) < 1e-8:
                real_fp.append((xr.real, yc.real))
    print(f"    c_y = {cy}: eta* = {eta:.4f}; real fixed points of the quartics: {real_fp if real_fp else 'none'}")
print("    (the Yukawa raises the linear coefficient by 12 eta but lowers the gauge-box constant only by 6 eta^2)")
