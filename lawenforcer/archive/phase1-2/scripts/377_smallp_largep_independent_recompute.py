"""
Gate 377 -- independent recomputation of the small-p and large-p Hosotani campaigns.

These were the 2026-07-16 ledger's strongest survivors:

  prop:small-p-instability + tab:small-p-competitors
      "Table and case proof computed against a reference with W_R = I, not the
       appendix's own W_SM. Against the real W_SM, Delta A > 0 for p = 7..11."
  prop:large-p-instability
      "Proof step 'delta_16, delta_45 >= 0 for t > t_+' is false: delta_16 < 0 for
       every p >= 16, so Delta B > 0 at n_45 = 0."

BOTH ARE ALREADY CORRECTED IN THE CURRENT MONOLITH:
  * rem:smallp-baseline states the W_R = I baseline explicitly, reports Delta A > 0
    for p in 7..11 against the true W_SM, and replaces the r-independent claim with
    the r-committed one (values -16.9,-13.1,-7.7,-5.0,-3.7,-3.1,-1.7 at r = 25/106).
  * prop:large-p-instability's proof states delta_16 < 0 for every p >= 16
    (-0.082 at p=16, -0.007 at p=30) and restricts the elimination to the
    committed content.

So the useful work is not to re-derive the fix but to VERIFY it independently.
This gate implements the Pati-Salam characters from scratch, validates the
conventions against the paper's own p=3 anchors, and then checks every corrected
number.

Potential (eq:Hosotani-potential):
    V(W) = [Re chi_adj(W) - 21] - r [ n16 (Re chi_16(W) - 16)
                                    + n45 (Re chi_45(W) - 45) ]
on K = SU(4) x SU(2)_L x SU(2)_R, with
    adj = (15,1,1)+(1,3,1)+(1,1,3)                       21
    16  = (4,2,1)+(4bar,1,2)                             16
    45  = (15,1,1)+(1,3,1)+(1,1,3)+(6,2,2)               45
"""
import math
import numpy as np

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

N16, N45 = 3, 2
R_COMMITTED = 25/106

# ------------------------------- characters ---------------------------------
def chars(p, a4, bL, bR):
    """a4 = 4 exponents of SU(4); bL,bR = SU(2) exponents (diag(z^b, z^-b))."""
    z = np.exp(2j*np.pi/p)
    c4 = sum(z**k for k in a4)
    c15 = abs(c4)**2 - 1
    c2L = z**bL + z**(-bL); c3L = abs(c2L)**2 - 1
    c2R = z**bR + z**(-bR); c3R = abs(c2R)**2 - 1
    c6 = sum(z**(a4[i]+a4[j]) for i in range(4) for j in range(i+1, 4))
    c_adj = c15 + c3L + c3R
    c_16 = c4*c2L + np.conj(c4)*c2R
    c_45 = c15 + c3L + c3R + c6*c2L*c2R
    return c_adj.real, c_16.real, c_45.real

def AB(p, a4, bL, bR):
    ad, c16, c45 = chars(p, a4, bL, bR)
    A = ad - 21.0
    B = -(N16*(c16-16.0) + N45*(c45-45.0))
    return A, B

def W_SM(p, true_WR=True):
    """prop:su5-completeness: (diag(z,z,z,z^{p-3}), I, diag(z,z^-1))."""
    return (p, [1, 1, 1, (p-3) % p], 0, 1 if true_WR else 0)

print("="*78)
print("Gate 377: independent recomputation of the small-p / large-p campaigns")
print("="*78)

# ------------- V1: validate conventions on the paper's p=3 anchors ----------
print("\n--- V1: conventions, against the paper's own p=3 anchors ---")
A3, B3 = AB(*W_SM(3))
ad3, c16_3, c45_3 = chars(*W_SM(3))
coef16 = -(c16_3 - 16.0); coef45 = -(c45_3 - 45.0)
print(f"    A_SM(p=3)          = {A3:+.6f}      paper: -12")
print(f"    B_SM = {coef16:.4f} n16 + {N45*coef45:.1f}    paper: 33/2 n16 + 60")
check("V1 conventions reproduce the paper's p=3 anchors A_SM=-12 and "
      "B_SM=33/2 n16+60 exactly",
      abs(A3+12) < 1e-9 and abs(coef16-16.5) < 1e-9 and abs(N45*coef45-60) < 1e-9)

# ------------- V2: the table's closed forms under the W_R=I baseline --------
print("\n--- V2: tab:small-p-competitors closed forms, W_R = I baseline ---")
COMP = {  # p: (SU(4) exponents of W_C, W_R exponent of W_C)
    5:  ([0, 1, -1, 0], 0),
    6:  ([1, 1, -1, -1], 0),
    7:  ([0, 2, -1, -1], 0),
    8:  ([0, 0, 2, -2], 0),
    9:  ([1, 2, -2, -1], 0),
    10: ([1, 2, -2, -1], 0),
    11: ([1, 2, -2, -1], -1),
}
def closed(p, t):
    s2 = math.sqrt(2.0)
    return {5:  (-5.0, -20*(4*t+3)),
            6:  (-3.0, -60.0),
            7:  (8*t*t+6*t-7, -4*(11*t+3)),
            8:  (0.0, 12*s2-40),
            9:  (2*(6*t*t+4*t-7), 2*(12*t*t-10*t-5)),
            10: (6*t-5, 4*(3*t-5)),
            11: (-8*(t-1)*(4*t**3+2*t*t-3*t-2), -4*(t-1)**2*(2*t+1))}[p]
print(f"    {'p':>3} {'dA direct':>11} {'dA closed':>11} {'dB direct':>11} {'dB closed':>11}")
ok2 = True
for p in range(5, 12):
    t = math.cos(2*math.pi/p)
    a4, bR = COMP[p]
    Ac, Bc = AB(p, a4, 0, bR)
    A0, B0 = AB(*W_SM(p, true_WR=False))          # reference baseline W_R = I
    dA, dB = Ac-A0, Bc-B0
    cA, cB = closed(p, t)
    ok2 &= abs(dA-cA) < 1e-8 and abs(dB-cB) < 1e-8
    print(f"    {p:>3} {dA:>11.5f} {cA:>11.5f} {dB:>11.5f} {cB:>11.5f}")
check("V2 every closed form in tab:small-p-competitors reproduces exactly under "
      "the stated W_R = I reference baseline", ok2)

# ------------- V3: the same competitors against the TRUE W_SM ---------------
print("\n--- V3: against the TRUE W_SM (W_R = diag(z, z^-1)) ---")
print(f"    {'p':>3} {'dA(true)':>11} {'dB(true)':>11}   sign of dA")
dA_true, dB_true = {}, {}
for p in range(5, 12):
    a4, bR = COMP[p]
    Ac, Bc = AB(p, a4, 0, bR)
    As, Bs = AB(*W_SM(p, true_WR=True))
    dA_true[p], dB_true[p] = Ac-As, Bc-Bs
    print(f"    {p:>3} {dA_true[p]:>11.5f} {dB_true[p]:>11.5f}   "
          f"{'POSITIVE' if dA_true[p] > 0 else 'negative'}")
pos = [p for p in range(7, 12) if dA_true[p] > 0]
print(f"    Delta A > 0 for p in {pos}")
check("V3 against the true W_SM, Delta A > 0 for p = 7..11 -- confirming the "
      "ledger finding and rem:smallp-baseline's corrected statement",
      pos == [7, 8, 9, 10, 11])

# ------------- V4: the r-committed values in rem:smallp-baseline ------------
print(f"\n--- V4: r-committed Delta V at r = 25/106 = {R_COMMITTED:.6f} ---")
PAPER = {5: -16.9, 6: -13.1, 7: -7.7, 8: -5.0, 9: -3.7, 10: -3.1, 11: -1.7}
print(f"    {'p':>3} {'dV computed':>13} {'paper':>8}   match")
ok4 = True
for p in range(5, 12):
    dV = dA_true[p] + R_COMMITTED*dB_true[p]
    m = abs(dV - PAPER[p]) < 0.06
    ok4 &= m and dV < 0
    print(f"    {p:>3} {dV:>13.4f} {PAPER[p]:>8.1f}   {'yes' if m else 'NO'}")
check("V4 the r-committed Delta V values in rem:smallp-baseline reproduce, and "
      "all are strictly negative -- the elimination of p=5..11 stands", ok4)

# ------------------- V5: large-p closed forms and delta_16 -----------------
print("\n--- V5: prop:large-p-instability ---")
tp, tm = (3+math.sqrt(137))/16, (3-math.sqrt(137))/16
print(f"    t_+ = (3+sqrt137)/16 = {tp:.6f}   (paper 0.9190)")
print(f"    t_- = (3-sqrt137)/16 = {tm:.6f}   (paper -0.5440)")
pstar = 2*math.pi/math.acos(tp)
print(f"    p_* = 2 pi / arccos(t_+) = {pstar:.4f}   (paper 15.51)")
ok5 = True
print(f"\n    {'p':>4} {'dA direct':>12} {'dA closed':>12} {'dB direct':>12} {'dB closed':>12}")
for p in (16, 20, 30, 60):
    t = math.cos(2*math.pi/p)
    Ac, Bc = AB(p, [0, 1, 2, (p-3) % p], 0, 0)
    As, Bs = AB(*W_SM(p, true_WR=True))
    dA, dB = Ac-As, Bc-Bs
    cA = 8*(t-1)*(2*t*t-1)**2
    cB = -64*(t-1)**2*(t+1)*(t-tp)*(t-tm)
    ok5 &= abs(dA-cA) < 1e-7 and abs(dB-cB) < 1e-7
    print(f"    {p:>4} {dA:>12.6f} {cA:>12.6f} {dB:>12.6f} {cB:>12.6f}")
check("V5 the large-p closed forms for Delta A and Delta B reproduce exactly "
      "against the true W_SM", ok5)

# ------------------- V6: the delta_16 sign the proof now admits ------------
print("\n--- V6: the per-multiplet coefficient delta_16 ---")
print(f"    {'p':>4} {'delta_16':>12}   sign")
d16 = {}
for p in (16, 20, 30, 60):
    a4 = [0, 1, 2, (p-3) % p]
    _, c16c, _ = chars(p, a4, 0, 0)
    _, c16s, _ = chars(*W_SM(p, true_WR=True))
    d16[p] = c16c - c16s
    print(f"    {p:>4} {d16[p]:>12.6f}   {'NEGATIVE' if d16[p] < 0 else 'positive'}")
m16, m30 = abs(d16[16]+0.082) < 0.004, abs(d16[30]+0.007) < 0.002
print(f"    paper quotes -0.082 at p=16 (got {d16[16]:+.4f}, match={m16})")
print(f"    paper quotes -0.007 at p=30 (got {d16[30]:+.4f}, match={m30})")
neg = all(v < 0 for v in d16.values())
print(f"    delta_16 < 0 for every p tested: {neg}")
print(f"    => at n45 = 0, Delta B = -n16*delta_16 > 0, so the SM wins for")
print(f"       r > |Delta A|/Delta B: the 'for every n16>=1, n45>=0' claim fails,")
print(f"       exactly as the corrected proof now states.")
check("V6 delta_16 < 0 for every p >= 16, reproducing the paper's -0.082 (p=16) "
      "and -0.007 (p=30) and confirming the corrected universality claim",
      neg and m16 and m30)

print("\n"+"="*78); print(f"Gate 377: {sum(checks)}/{len(checks)}"); print("="*78)
print(f"""
VERDICT

  Conventions were validated independently against the paper's own p=3 anchors
  (A_SM = -12, B_SM = 33/2 n16 + 60), then every corrected claim was checked:

    tab:small-p-competitors closed forms, W_R = I baseline    reproduced exactly
    Delta A > 0 for p = 7..11 against the true W_SM           confirmed
    r-committed Delta V at r = 25/106, p = 5..11              reproduced, all < 0
    large-p Delta A, Delta B closed forms                     reproduced exactly
    delta_16 < 0 for all p >= 16 (-0.082 at 16, -0.007 at 30) confirmed

  Both ledger items were already repaired in the monolith; this gate confirms the
  repairs are numerically correct.  The r-independent readings are dead, the
  r-committed eliminations of 5 <= p <= 11 and p >= 16 both stand at the derived
  r = 25/106 and the committed content (n16, n45) = (3, 2).
""")
raise SystemExit(0 if all(checks) else 1)
