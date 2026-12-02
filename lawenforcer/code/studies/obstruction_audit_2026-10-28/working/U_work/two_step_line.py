"""One-loop check of J2: the one-step PS matching versus a two-step chain PS -> G_3221 -> SM.

Conventions (the record's, checked against Test S's G_3221 b = (-7, -17/6, -17/6, 9/2)):
  beta(g) = b g^3 / (16 pi^2),  b = -(11/3) C2(G) + (2/3) sum_Weyl T(R) + (1/3) sum_complex-scalar T(R).
  1/alpha(mu) = 1/alpha(mu0) - (b / 2 pi) ln(mu/mu0).
  B-L coupling in SU(4) normalisation: generator T = sqrt(3/8)(B-L), so 1/alpha_Y = 1/alpha_R + (2/3)/alpha_t.
Everything is one loop with step thresholds; the record's own pipeline is two loop (its one-step crossing is
4.518e13 at two loops and 5.17e13 at one loop, Test S build report R2).
"""
from fractions import Fraction as Fr
import math

# ---- beta coefficients, exact -------------------------------------------------------------
def T_u1(bl):            # sum of t^2 for one component with B-L = bl, t = sqrt(3/8) bl
    return Fr(3, 8) * bl * bl

NF = 3
# fermions: per family the 16 = (4,2,1) + (4bar,1,2)
ferm_su3 = NF * 4 * Fr(1, 2)            # 4 Weyl triplets per family
ferm_su2 = NF * 4 * Fr(1, 2)            # 4 Weyl doublets per family under each SU(2)
ferm_bl = NF * (12 * T_u1(Fr(1, 3)) + 4 * T_u1(Fr(1)))   # 12 quark, 4 lepton Weyl components

def b_3221(scalars):
    """scalars: list of (dim_SU3, dim_L, dim_R, B-L) complex multiplets (SU3 singlets/triplets only)."""
    TSU2 = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}
    TSU3 = {1: Fr(0), 3: Fr(1, 2)}
    b3 = -11 + Fr(2, 3) * ferm_su3
    bL = -Fr(22, 3) + Fr(2, 3) * ferm_su2
    bR = -Fr(22, 3) + Fr(2, 3) * ferm_su2
    bt = Fr(2, 3) * ferm_bl
    for (d3, dL, dR, bl) in scalars:
        b3 += Fr(1, 3) * TSU3[d3] * dL * dR
        bL += Fr(1, 3) * TSU2[dL] * d3 * dR
        bR += Fr(1, 3) * TSU2[dR] * d3 * dL
        bt += Fr(1, 3) * T_u1(Fr(bl)) * d3 * dL * dR
    return b3, bL, bR, bt

# control: Test S's declared G_3221 content Phi + chi_L + chi_R (doublets, product form)
ctrl = b_3221([(1, 2, 2, 0), (1, 2, 1, -1), (1, 1, 2, -1)])
# strict-K2 minimal G_3221 content: Phi + Delta_L (1,3,1)_2 + Delta_R (1,1,3)_2
k2 = b_3221([(1, 2, 2, 0), (1, 3, 1, 2), (1, 1, 3, 2)])
# PS phase, strict K2 (record's TAF table): (10,1,3) + (10bar,3,1) + (1,2,2)
def b_ps():
    b4 = -Fr(44, 3) + Fr(2, 3) * (NF * 2) + Fr(1, 3) * (3 * 3 + 3 * 3)   # T(4)=1/2, T(10)=3
    bL = -Fr(22, 3) + Fr(2, 3) * ferm_su2 + Fr(1, 3) * (10 * 2 + 1)
    return b4, bL
bps = b_ps()

# ---- SM inputs at M_Z (MS-bar), one loop --------------------------------------------------
MZ = 91.1876
ainv_em, s2w, a_s = 127.951, 0.23121, 0.1179
inv2_Z = ainv_em * s2w
invY_Z = ainv_em * (1 - s2w)
inv3_Z = 1 / a_s
bY, b2, b3 = Fr(41, 6), -Fr(19, 6), Fr(-7)

def sm(mu):
    t = math.log(mu / MZ)
    return (invY_Z - float(bY) / (2 * math.pi) * t,
            inv2_Z - float(b2) / (2 * math.pi) * t,
            inv3_Z - float(b3) / (2 * math.pi) * t)

def one_step():
    # 1/aY = 1/a2 + (2/3)/a3 at m_R
    lo, hi = 1e10, 1e16
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        y, w, s = sm(mid)
        f = y - w - Fr(2, 3) * 0 - (2 / 3) * s
        if f > 0: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)

def two_step(mR, bvec):
    b3c, bLc, bRc, btc = (float(x) for x in bvec)
    y, w, s = sm(mR)
    inv_t = 1.5 * (y - w)          # parity: 1/a_R(m_R) = 1/a_L(m_R) = 1/a_2(m_R)
    gap = inv_t - s
    if gap < 0:
        return None
    slope = (btc - b3c) / (2 * math.pi)     # gap closes at this rate per e-fold
    L = gap / slope
    MC = mR * math.exp(L)
    inv3_MC = s - b3c / (2 * math.pi) * L
    invL_MC = w - bLc / (2 * math.pi) * L
    return MC, inv3_MC, invL_MC

def lam_after(MC, inv3_MC, invL_MC):
    """PS phase above M_C with the strict-K2 content: where 1/a_4 = 1/a_L (if above M_C)."""
    b4, bL = (float(x) for x in bps)
    d = inv3_MC - invL_MC          # 1/a4 - 1/aL at M_C
    rate = (bL - b4) / (2 * math.pi)   # d/dlnmu of (1/a4 - 1/aL) = -(b4 - bL)/2pi
    if abs(rate) < 1e-15:
        return None
    L = -d / rate
    return MC * math.exp(L) if L >= 0 else None

if __name__ == "__main__":
    print("b(G_3221), control Phi + chi_L + chi_R :", [str(x) for x in ctrl], " record: (-7, -17/6, -17/6, 9/2)")
    print("b(G_3221), strict-K2 Phi + Delta_L + Delta_R:", [str(x) for x in k2])
    print("b(PS), strict-K2 (10,1,3)+(10b,3,1)+(1,2,2): b4 =", bps[0], " bL = bR =", bps[1],
          " (record TAF table, AF-positive sign: 14/3 and -11/3)")
    mc = one_step()
    print(f"\none-step crossing m_R (1 loop) = {mc:.4e} GeV   (record: 5.17093e13 at 1 loop, 4.518e13 at 2 loops)")
    y, w, s = sm(mc)
    print(f"  1/a_L = 1/a_R = {w:.3f}, 1/a_4 = {s:.3f} at m_R")
    lam1 = lam_after(mc, s, w)
    print(f"  PS phase above: 1/a_4 = 1/a_L at Lambda = {lam1:.4e} GeV" if lam1 else "  no Lambda")
    print("\ntwo-step line with the strict-K2 minimal G_3221 content (Phi + Delta_L + Delta_R):")
    print(f"{'m_R':>10} {'M_C':>11} {'1/a3=1/at at M_C':>17} {'1/aL at M_C':>12} {'mismatch':>9} "
          f"{'Lambda (g4=gL, PS above M_C)':>30}")
    for e in [7.0, 7.3, 7.5, 8, 9, 10, 10.5, 11, 12, 13, 13.5]:
        mR = 10 ** e
        r = two_step(mR, k2)
        if r is None:
            print(f"{mR:10.2e}   no G_3221 window (m_R above the one-step crossing)")
            continue
        MC, i3, iL = r
        lam = lam_after(MC, i3, iL)
        lam_s = f"{lam:.3e}" if lam else "none (couplings diverge above M_C)"
        print(f"{mR:10.2e} {MC:11.3e} {i3:17.3f} {iL:12.3f} {100*(i3-iL)/i3:8.1f}% {lam_s:>30}")
    # the point where g3 = gt = gL meet at M_C (three-coupling meeting)
    lo, hi = 1e7, 4e13
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        MC, i3, iL = two_step(mid, k2)
        if i3 - iL > 0: lo = mid
        else: hi = mid
    mR3 = math.sqrt(lo * hi)
    MC3, i33, iL3 = two_step(mR3, k2)
    print(f"\nthree-coupling meeting (g3 = gt = gL = gR at M_C): m_R = {mR3:.3e}, M_C = {MC3:.3e}, "
          f"1/alpha = {i33:.2f} (g = {math.sqrt(4*math.pi/i33):.3f})")
