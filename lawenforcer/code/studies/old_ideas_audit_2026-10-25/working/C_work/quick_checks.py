"""Back-of-envelope checks for the C_literature report (scratch only, nothing in the repo)."""
from fractions import Fraction as F
import math

def T_su2(j2):   # j2 = 2j ; Dynkin index of spin-j rep of SU(2)
    j = F(j2, 2)
    return j * (j + 1) * (2 * j + 1) / 3

# SU(4) indices
T4 = {'4': F(1, 2), '6': F(1), '10': F(3), '15': F(4), '20': F(13, 2)}

print("SU(2) indices: 2:", T_su2(1), " 3:", T_su2(2), " 5:", T_su2(4))

# one-loop b for SU(2)_L (b>0: not asymptotically free), convention beta = b g^3/16pi^2
Nf = 3
b_gauge = F(-22, 3)
b_ferm = F(2, 3) * T_su2(1) * 4 * Nf          # (4,2,1): 4 Weyl doublets per family
b_trip = F(1, 3) * T_su2(2) * 10              # complex (10,3,1)
b_bid_c = F(1, 3) * T_su2(1) * 2              # complex bidoublet = 2 complex doublets
b2L = b_gauge + b_ferm + b_trip + b_bid_c
print("b(SU2_L) minimal strict-K2 content, complex bidoublet:", b2L, float(b2L))
print("   with real bidoublet:", b_gauge + b_ferm + b_trip + F(1, 3) * T_su2(1) * 1)
b15 = F(1, 3) * T_su2(1) * 30                 # complex (15,2,2): 30 complex doublets
print("   plus complex (15,2,2):", b2L + b15)

# SU(4)
b4 = F(-44, 3) + F(2, 3) * T4['4'] * 4 * Nf + 2 * F(1, 3) * T4['10'] * 3
print("b(SU4) minimal:", b4, float(b4))

# Minimal-DM 5-plet embedded in odd-quadrality PS multiplets
db_452 = F(2, 3) * T_su2(4) * 4 * 2           # one Weyl (4,5,2)
db_432 = F(2, 3) * T_su2(2) * 4 * 2           # one Weyl (4,3,2)
print("Delta b_L one Weyl (4,5,2):", db_452, float(db_452), "; (4,3,2):", db_432, float(db_432))

# SM running of alpha_2^-1 to m_R
aMZ = 29.6
MZ = 91.19
mR = 4.52e13
Mbar = 2.435e18
a_mR = aMZ + (19 / 6) / (2 * math.pi) * math.log(mR / MZ)
print("alpha_2^-1(m_R) SM-only ~", round(a_mR, 1))
# with a light Majorana 5-plet at 11.5 TeV (b = -19/6 + 20/3)
M5 = 1.15e4
a_mR5 = aMZ + (19 / 6) / (2 * math.pi) * math.log(M5 / MZ) - (-19 / 6 + 20 / 3) / (2 * math.pi) * math.log(mR / M5)
print("alpha_2^-1(m_R) with light 5-plet ~", round(a_mR5, 1))
for label, a0 in (("no light 5-plet", a_mR), ("light 5-plet", a_mR5)):
    for nW, tag in ((1, "one Weyl (4,5,2)"), (2, "(4,5,2)+(4b,5,2)"), (4, "+ LR partners (4,2,5)-type")):
        if nW == 4:
            b = float(b2L) + 2 * float(db_452) + 2 * float(F(2, 3) * T_su2(1) * 4 * 5)
        else:
            b = float(b2L) + nW * float(db_452)
        lnLP = 2 * math.pi * a0 / b
        print(f"  {label:16s} {tag:28s} b={b:6.1f}  Landau pole at m_R*e^{lnLP:4.2f} = {mR*math.exp(lnLP):.2e} GeV"
              f"  (ln(Mbar/m_R) = {math.log(Mbar/mR):.1f})")

# Planck-suppressed decay estimates for accidental candidates
v = 174.0
def tau_s(m_mix, M, g2=0.03):
    theta = m_mix / M
    Gam = g2 * theta**2 * M       # GeV
    return 6.582e-25 / Gam        # seconds
print("triplet (4,3,2) dim-5 chi psi Phi Phi/Mbar: tau ~ %.1e s" % tau_s(v**2 / Mbar, 3.0e3))
print("5-plet dim-7 chi psi Phi^4/Mbar^3: tau ~ %.1e s" % tau_s(v**4 / Mbar**3, M5))
for vL in (1.0, 1e-6, 1e-9):
    print("5-plet dim-5 chi psi Delta_L Delta_L^dag/Mbar, v_L=%.0e GeV: tau ~ %.1e s" % (vL, tau_s(vL**2 / Mbar, M5)))

# PBH horizon mass at a PS-scale transition
for T, gs in ((1e13, 200.0), (mR, 200.0), (1e7, 200.0)):
    rho = math.pi**2 / 30 * gs * T**4
    H = math.sqrt(rho / (3 * Mbar**2))
    MH_GeV = 4 * math.pi * Mbar**2 / H
    MH_g = MH_GeV * 1.783e-24
    tau_evap_s = 1e64 * 3.156e7 * (MH_g / 1.989e33)**3
    print(f"T={T:.1e} GeV: horizon mass {MH_g:.1e} g, Hawking lifetime ~{tau_evap_s:.1e} s")
