#!/usr/bin/env python3
"""
269_hosotani_smallp_largep_audit.py

Audits prop:small-p-instability (tab:small-p-competitors) and
prop:large-p-instability against the paper's OWN SM Wilson line
    W_SM = (diag(z,z,z,z^{p-3}), I, diag(z,z^{-1})),  z = e^{2 pi i / p}
(prop:su5-completeness), with NON-trivial W_R = diag(z,z^{-1}).

Potential (eq:Hosotani-potential):
    V(W) = [Re chi_adj(W) - 21] - r[n16(Re chi_16(W)-16) + n45(Re chi_45(W)-45)]
    A(W) = Re chi_adj(W) - 21
    B(W) = -[n16(Re chi_16(W)-16) + n45(Re chi_45(W)-45)]
    dA = A(W_C)-A(W_SM),  dB = B(W_C)-B(W_SM)

PS content:
    adj = (15,1,1)+(1,3,1)+(1,1,3)          dim 21
    16  = (4,2,1)+(4bar,1,2)                dim 16
    45  = (15,1,1)+(1,3,1)+(1,1,3)+(6,2,2)  dim 45
"""
import numpy as np
import cmath

N16, N45 = 3, 2  # committed content


def chi4(diag):        # SU(4) fundamental
    return sum(diag)
def chi4bar(diag):
    return sum(np.conj(diag))
def chi15(diag):       # adjoint of SU(4): |chi4|^2 - 1
    return abs(chi4(diag))**2 - 1
def chi6(diag):        # antisym^2 of 4:  (chi4^2 - chi4(W^2))/2
    c1 = chi4(diag)
    c2 = sum(d*d for d in diag)
    return (c1*c1 - c2)/2
def chi2(diag):        # SU(2) fundamental
    return sum(diag)
def chi3(diag):        # SU(2) adjoint: chi2^2 - 1
    return chi2(diag)**2 - 1


def chi_adj(W4, WL, WR):
    return chi15(W4) + chi3(WL) + chi3(WR)
def chi_16(W4, WL, WR):
    return chi4(W4)*chi2(WL) + chi4bar(W4)*chi2(WR)
def chi_45(W4, WL, WR):
    return chi15(W4) + chi3(WL) + chi3(WR) + chi6(W4)*chi2(WL)*chi2(WR)


def A_of(W):  return (chi_adj(*W)).real - 21
def B_of(W):  return -(N16*((chi_16(*W)).real - 16) + N45*((chi_45(*W)).real - 45))


def z(p, k=1):
    return cmath.exp(2j*cmath.pi*k/p)


def W_SM(p, wr_trivial=False):
    zp = z(p)
    W4 = [zp, zp, zp, z(p, p-3)]
    WL = [1.0, 1.0]
    WR = [1.0, 1.0] if wr_trivial else [zp, z(p, -1)]
    return (W4, WL, WR)


# tab:small-p-competitors, W_C SU(4) parts and W_R (W_L = I throughout)
def competitors(p):
    zp = z(p)
    tab = {
        5:  ([1, zp, z(p,-1), 1],                 [1,1]),
        6:  ([zp, zp, z(p,-1), z(p,-1)],          [1,1]),
        7:  ([1, z(p,2), z(p,-1), z(p,-1)],       [1,1]),
        8:  ([1, 1, z(p,2), z(p,-2)],             [1,1]),
        9:  ([zp, z(p,2), z(p,-2), z(p,-1)],      [1,1]),
        10: ([zp, z(p,2), z(p,-2), z(p,-1)],      [1,1]),
        11: ([zp, z(p,2), z(p,-2), z(p,-1)],      [z(p,-1), zp]),
    }
    W4, WR = tab[p]
    return (W4, [1,1], WR)


def large_p_WC(p):
    return ([1, z(p), z(p,2), z(p,p-3)], [1,1], [1,1])


# paper's tabulated (dA, dB) as closed forms evaluated numerically
def tabulated(p):
    t = np.cos(2*np.pi/p)
    F = {
        5:  (-5,               -20*(4*t+3)),
        6:  (-3,               -60.0),
        7:  (8*t*t+6*t-7,      -4*(11*t+3)),
        8:  (0,                12*np.sqrt(2)-40),
        9:  (2*(6*t*t+4*t-7),  2*(12*t*t-10*t-5)),
        10: (6*t-5,            4*(3*t-5)),
        11: (-8*(t-1)*(4*t**3+2*t**2-3*t-2), -4*(t-1)**2*(2*t+1)),
    }
    return F[p]


print("="*92)
print("SMALL-p: reproduce tab:small-p-competitors?  (dA,dB) at n16=3,n45=2")
print("="*92)
print(f"{'p':>3} | {'tabulated (dA,dB)':>22} | {'vs W_SM(WR=I)':>22} | {'vs true W_SM(WR!=I)':>24}")
print("-"*92)
for p in range(5, 12):
    WC = competitors(p)
    dA_I  = A_of(WC) - A_of(W_SM(p, wr_trivial=True))
    dB_I  = B_of(WC) - B_of(W_SM(p, wr_trivial=True))
    dA_T  = A_of(WC) - A_of(W_SM(p, wr_trivial=False))
    dB_T  = B_of(WC) - B_of(W_SM(p, wr_trivial=False))
    tA, tB = tabulated(p)
    print(f"{p:>3} | ({tA:>8.3f},{tB:>9.3f}) | ({dA_I:>8.3f},{dB_I:>9.3f}) | ({dA_T:>8.3f},{dB_T:>10.3f})")

print()
print("Legend: if the middle column matches the tabulated column but the right does not,")
print("the table was computed against W_SM with TRIVIAL W_R (the finding's claim).")
print()

# Does the physical conclusion survive at the derived r?
R_DERIVED = 25/106
print("="*92)
print(f"Does 'SM is not the minimum' survive at derived r = 25/106 = {R_DERIVED:.4f}, using the TRUE W_SM?")
print("="*92)
print(f"{'p':>3} | {'dA(true)':>10} {'dB(true)':>10} | {'dV=dA+r*dB':>12} | competitor beats SM?")
print("-"*92)
for p in range(5, 12):
    WC = competitors(p)
    dA = A_of(WC) - A_of(W_SM(p))
    dB = B_of(WC) - B_of(W_SM(p))
    dV = dA + R_DERIVED*dB
    print(f"{p:>3} | {dA:>10.4f} {dB:>10.4f} | {dV:>12.4f} | {'YES (dV<0)' if dV < -1e-9 else 'NO'}")

print()
print("="*92)
print("LARGE-p: prop:large-p-instability, delta_16 sign and dB at n45=0")
print("="*92)
print(f"{'p':>4} | {'dA':>10} {'dB(3,2)':>10} | {'delta16':>10} | {'dB at n45=0':>12}")
print("-"*92)
for p in [16, 17, 20, 24, 30, 60]:
    WC = large_p_WC(p)
    Wsm = W_SM(p)
    dA = A_of(WC) - A_of(Wsm)
    dB = B_of(WC) - B_of(Wsm)
    # delta_16 = -(dB contribution per n16). B = -(n16*b16 + n45*b45); dB = -(n16*db16+n45*db45)
    db16 = ((chi_16(*WC)).real-16) - ((chi_16(*Wsm)).real-16)
    db45 = ((chi_45(*WC)).real-45) - ((chi_45(*Wsm)).real-45)
    # paper's delta_16 is defined so that fermionic dB = -n16*delta16 - n45*delta45
    delta16 = db16
    dB_n45_0 = -(N16*db16)  # n45 = 0, n16 = 3
    print(f"{p:>4} | {dA:>10.4f} {dB:>10.4f} | {delta16:>10.4f} | {dB_n45_0:>12.4f}")
print()
print("If delta16 < 0 then dB at n45=0 is POSITIVE (with dA<0), so the SM wins for")
print("r > |dA|/dB and the 'for every n16>=1, n45>=0' universality fails.")
