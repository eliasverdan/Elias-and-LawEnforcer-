# b1_channels.py  (Scoping CFL, LEAD B)  one-gauge-boson-exchange channel table, MAC over the coupling simplex,
# one-loop coefficients, and which channel goes critical first.
#
# EXPECTED OUTCOME (written before the first run; not edited afterwards):
#  E1  Fermi rule: a Lorentz-scalar bilinear of two left-handed Weyl fields is SYMMETRIC under exchange of all other
#      labels (gauge x family). So gauge-symmetric channels need a family-symmetric matrix (exist at k = 1), gauge-
#      antisymmetric channels a family-antisymmetric one (k >= 2). LR channels: no constraint.
#  E2  Delta C (= C2(R1)+C2(R2)-C2(Rc), per factor) expected:
#        RR (6,1,1)   +5/4 g4^2 + 3/2 gR^2  [fam sym]     RR (10,1,3)  -3/4 g4^2 - 1/2 gR^2  [fam sym]
#        RR (6,1,3)   +5/4 g4^2 - 1/2 gR^2  [fam anti]    RR (10,1,1)  -3/4 g4^2 + 3/2 gR^2  [fam anti]
#        LL the same with gL;   LR (1,2,2)  +15/4 g4^2 ;  LR (15,2,2)  -1/4 g4^2.
#  E3  (10,1,3) is never attractive anywhere on the simplex (max 0 at g4 = gR = 0) and never the MAC.
#  E4  MAC = (1,2,2) iff g4^2 >= (3/5) max(gL^2, gR^2); otherwise the sextet of the stronger SU(2). (10,1,1) is never
#      the strict MAC (ties the sextet only at g4 = 0). Equal couplings: (1,2,2), 15/4 against 11/4.
#  E5  b4 = 44/3 - 4k/3, bL = bR = 22/3 - 4k/3 (real bidoublet: bL, bR lower by 1/6). SU(4) runs fastest, so from equal
#      couplings at the top the bidoublet channel goes critical first for every k = 1..5. The sextet can come first
#      only if alpha_R starts well above alpha_4 (threshold ratio expected between 1.5 and 3).
#  E6  Step 2 after SU(4) -> Sp(4): Sp(4) x SU(2)_L channels of (4,2)x(4,2): MAC is the complete singlet,
#      5/2 g^2 + 3/2 gL^2, family-symmetric.
# Conventions: T(fund) = 1/2; channel "attractive" iff Delta C > 0; rainbow criticality  sum_a alpha_a DeltaC_a = 2 pi/3.
from fractions import Fraction as F
import math

def c2_su(N, lam):
    n = sum(lam)
    s = sum(F(l) * (l - 2 * (i + 1) + 1) for i, l in enumerate(lam))
    return (s + N * n - F(n * n, N)) / 2

C4 = {'1': F(0), '4': c2_su(4, [1]), '6': c2_su(4, [1, 1]), '10': c2_su(4, [2]), '15': c2_su(4, [2, 1, 1])}
C2 = {'1': F(0), '2': c2_su(2, [1]), '3': c2_su(2, [2])}
print("Casimirs SU(4):", {k: str(v) for k, v in C4.items()})
print("Casimirs SU(2):", {k: str(v) for k, v in C2.items()})

# channel: name, sector, (coef g4^2, coef gL^2, coef gR^2), gauge symmetry, dim
def d4(rc): return 2 * C4['4'] - C4[rc]
def d2(rc): return 2 * C2['2'] - C2[rc]
chan = []
for sec, pos in (('RR', 2), ('LL', 1)):
    for r4, sym4 in (('6', -1), ('10', +1)):
        for r2, sym2 in (('1', -1), ('3', +1)):
            co = [d4(r4), F(0), F(0)]
            co[pos] = d2(r2)
            rep = (r4, '1', r2) if sec == 'RR' else (r4 + 'b', r2, '1')
            fam = 'sym' if sym4 * sym2 > 0 else 'anti'
            chan.append((sec + ' (' + ','.join(rep) + ')', sec, tuple(co), fam))
# LR: SU(2)_L: 2 x 1 -> 2 : C2(2)+C2(1)-C2(2) = 0 ; same for R
chan.append(('LR (1,2,2)', 'LR', (2 * C4['4'] - C4['1'], F(0), F(0)), 'any'))
chan.append(('LR (15,2,2)', 'LR', (2 * C4['4'] - C4['15'], F(0), F(0)), 'any'))

print("\nTABLE  Delta C = a4 g4^2 + aL gL^2 + aR gR^2      family matrix    exists at k=1")
for nm, sec, co, fam in chan:
    print("  %-16s a4 = %5s  aL = %5s  aR = %5s   %-5s           %s"
          % (nm, co[0], co[1], co[2], fam, 'yes' if fam != 'anti' else 'no (k>=2)'))

def val(co, x): return sum(c * xi for c, xi in zip(co, x))

# simplex scan, exact rationals
n = 60
tally = {}
tally1 = {}
max10 = None
viol = 0
ties = 0
for i in range(n + 1):
    for j in range(n + 1 - i):
        x = (F(i, n), F(j, n), F(n - i - j, n))  # (g4^2, gL^2, gR^2) fractions
        for k1, tl in ((False, tally), (True, tally1)):
            vs = [(val(co, x), nm) for nm, sec, co, fam in chan if not (k1 and fam == 'anti')]
            m = max(v for v, _ in vs)
            win = sorted(nm for v, nm in vs if v == m)
            key = ' = '.join(win)
            tl[key] = tl.get(key, 0) + 1
            if not k1:
                if len(win) > 1: ties += 1
                # analytic prediction E4
                pred_bid = x[0] >= F(3, 5) * max(x[1], x[2])
                if pred_bid != ('LR (1,2,2)' in win): viol += 1
        v10 = max(val(chan[3][2], x), val(chan[7][2], x))
        assert chan[3][0] == 'RR (10,1,3)' and chan[7][0] == 'LL (10b,3,1)'
        vR = val(chan[3][2], x)
        max10 = vR if max10 is None else max(max10, vR)
npts = (n + 1) * (n + 2) // 2
print("\nSIMPLEX SCAN (step 1/%d, %d points; x = fractions of g4^2 : gL^2 : gR^2)" % (n, npts))
print(" k >= 2 (all channels):")
for kname, c in sorted(tally.items(), key=lambda t: -t[1]): print("   %-50s %5d" % (kname, c))
print(" k = 1 (family-antisymmetric channels absent):")
for kname, c in sorted(tally1.items(), key=lambda t: -t[1]): print("   %-50s %5d" % (kname, c))
print(" violations of 'MAC = (1,2,2) iff g4^2 >= (3/5) max(gL^2,gR^2)':", viol)
print(" max over the simplex of Delta C[RR (10,1,3)] =", max10, "(attained at g4 = gR = 0 only if 0)")
print(" (10,1,3) appears as a MAC or co-MAC label:", any('(10,1,3)' in s or '(10b,3,1)' in s for s in tally))
for lab, x in (("equal", (F(1), F(1), F(1))), ("SU(4) only", (F(1), F(0), F(0))), ("SU(2)_R only", (F(0), F(0), F(1))),
               ("gR^2 = 2 g4^2, gL = g4", (F(1), F(1), F(2))), ("gR^2 = 5/3 g4^2, gL=g4", (F(3), F(3), F(5)))):
    vs = sorted(((val(co, x), nm) for nm, sec, co, fam in chan), reverse=True)
    print(" %-26s " % lab + "  ".join("%s:%s" % (nm.split(' ', 1)[1], v) for v, nm in vs[:5]))

# one-loop coefficients, b = (11/3) C2(G) - (2/3) sum_Weyl T - (1/3) sum_complex-scalar T
print("\nONE-LOOP COEFFICIENTS (b > 0 = free)")
def bcoef(k, bid):
    b4 = F(11, 3) * 4 - F(2, 3) * (F(1, 2) * 2 * k + F(1, 2) * 2 * k)
    b2 = F(11, 3) * 2 - F(2, 3) * (F(1, 2) * 4 * k)
    if bid: b2 -= F(1, 3) * F(1, 2)      # real (1,2,2) = one complex doublet of each SU(2)
    return b4, b2, b2
for k in range(1, 6):
    print("  k=%d  no scalar: b4=%s bL=bR=%s    with real bidoublet: b4=%s bL=bR=%s"
          % (k, bcoef(k, 0)[0], bcoef(k, 0)[1], bcoef(k, 1)[0], bcoef(k, 1)[1]))

# criticality: 1/alpha_a(t) = 1/alpha_a0 - b_a t/(2 pi), t = ln(M/mu); channel critical when sum alpha_a DeltaC_a = 2pi/3
def tcrit(co, a0, b):
    lo, hi = 0.0, min(2 * math.pi / (bb * aa) for aa, bb in zip(a0, b)) * (1 - 1e-12)
    def f(t):
        return sum(float(c) / (1 / aa - float(bb) * t / (2 * math.pi)) for c, aa, bb in zip(co, a0, b)) - 2 * math.pi / 3
    if f(lo) > 0: return 0.0
    if f(hi) < 0: return None
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0: hi = mid
        else: lo = mid
    return hi
print("\nFIRST CRITICAL CHANNEL, equal couplings at the top (t = ln(M/mu) at criticality)")
for a0v in (0.02, 0.04):
    for k in (1, 3, 5):
        b = bcoef(k, 0)
        res = sorted((tcrit(co, (a0v,) * 3, b), nm) for nm, sec, co, fam in chan
                     if tcrit(co, (a0v,) * 3, b) is not None and not (k == 1 and fam == 'anti'))
        print("  alpha0=%.2f k=%d : " % (a0v, k) + " < ".join("%s t=%.2f" % (nm.split(' ', 1)[1], t) for t, nm in res[:3]))
print("\nTHRESHOLD  rho = alpha_R(M)/alpha_4(M) above which RR (6,1,1) goes critical before LR (1,2,2)  (alpha_L = alpha_4)")
co_b = chan[8][2]; co_s = chan[0][2]
assert chan[8][0] == 'LR (1,2,2)' and chan[0][0] == 'RR (6,1,1)'
for a0v in (0.02, 0.04):
    for k in (1, 3, 5):
        b = bcoef(k, 0)
        lo, hi = 1.0, 60.0
        for _ in range(80):
            mid = (lo + hi) / 2
            a0 = (a0v, a0v, a0v * mid)
            ts, tb = tcrit(co_s, a0, b), tcrit(co_b, a0, b)
            if ts is not None and (tb is None or ts < tb): hi = mid
            else: lo = mid
        a0 = (a0v, a0v, a0v * hi); t = tcrit(co_s, a0, b)
        a4 = 1 / (1 / a0v - float(b[0]) * t / (2 * math.pi)); aR = 1 / (1 / a0[2] - float(b[2]) * t / (2 * math.pi))
        print("  alpha_4(M)=%.2f k=%d : rho = %.2f   (at criticality t=%.2f, alpha_R/alpha_4 = %.3f; static boundary 5/3)"
              % (a0v, k, hi, t, aR / a4))

# step 2: Sp(4) x SU(2)_L on (4,2) x (4,2).  C2 = dim(G) T(R)/dim(R), T(4)=1/2, T(5)=1, T(10)=3
Csp = {'1': F(0), '4': F(10) * F(1, 2) / 4, '5': F(10) * 1 / 5, '10': F(10) * 3 / 10}
print("\nSTEP 2 (after SU(4) -> Sp(4)): Casimirs Sp(4):", {k: str(v) for k, v in Csp.items()})
for r, s4 in (('1', -1), ('5', -1), ('10', +1)):
    for r2, s2 in (('1', -1), ('3', +1)):
        print("  (%s,%s): Delta C = %s g_Sp^2 + %s gL^2   family %s"
              % (r, r2, 2 * Csp['4'] - Csp[r], 2 * C2['2'] - C2[r2], 'sym' if s4 * s2 > 0 else 'anti'))
print("  b_Sp(4) with k x (4,2) Weyl: ", [str(F(11, 3) * 3 - F(2, 3) * F(1, 2) * 2 * k) for k in range(1, 6)])
