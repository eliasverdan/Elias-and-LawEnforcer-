# Referee addendum: c = +1 scalars and rank-reducing vevs. EXPECTATIONS before the first run (hand, Gelfand-Tsetlin):
#  G1 c = +1 on (R,m,n) <=> quadrality even <=> m + n even. (4,1,2) has c = -1.
#  G2 SU(3) singlets under SU(4) -> SU(3) x U(1)_{B-L} occur only in R = [a,0,c], exactly once, with B-L = c - a.
#  G3 A vev invariant under SU(3) x SU(2)_L x U(1)_Y with B-L != 0 lives in ([a,0,c],1,n), a - c even nonzero,
#     n odd >= |a-c|+1; all such have c = +1 automatically. Smallest: (10,1,3), T_R = 20. Next by T_R: (10,1,5)
#     T_R = 100?, (45,1,3) T_R = 90, ... all >= 20.
#  G4 Hence b_R <= 22/3 - 4N/3 - 20/3 = 2/3 - 4N/3 < 0 for N >= 1: NO free c = +1 elementary sector. N = 0: 2/3.
#  G5 Weaker target (only SU(3) x U(1)_em preserved, L-nonsinglet vev allowed): (10,2,2) qualifies, T_R = 10.
import sys
from itertools import product, permutations
from fractions import Fraction as F
from ref_lib import *

out = open(sys.argv[1], "w")
def P(*a):
    print(*a, file=out); out.flush()

def evec(M):   # doubled D3 weight -> SU(4) epsilon coordinates (traceless), e0 = the lepton direction
    m1, m2, m3 = [F(x, 2) for x in M]
    return ((m1 + m2 + m3) / 2, (m1 - m2 - m3) / 2, (-m1 + m2 - m3) / 2, (-m1 - m2 + m3) / 2)

RHO3 = (1, 0, -1)
S3 = []
for p in permutations(range(3)):
    sg = 1
    for i in range(3):
        for j in range(i + 1, 3):
            if p[i] > p[j]:
                sg = -sg
    S3.append((p, sg))

def su3_singlets(lab):
    """dict B-L -> number of SU(3) singlets in the SU(4) irreducible lab."""
    W = {}
    for w, m in all_weights(su4_to_d3(lab)).items():
        W[evec(w)] = m
    res = {}
    for e0 in set(e[0] for e in W):
        base = -e0 / 3
        s = 0
        for p, sg in S3:
            v = tuple(base + RHO3[p[i]] - RHO3[i] for i in range(3))
            s += sg * W.get((e0,) + v, 0)
        assert s >= 0
        if s:
            res[-F(4, 3) * e0] = s
    return res

assert su3_singlets((1, 0, 0)) == {F(-1): 1} and su3_singlets((0, 0, 1)) == {F(1): 1}
assert su3_singlets((1, 0, 1)) == {F(0): 1} and su3_singlets((0, 1, 0)) == {}

SU4 = [lab for lab in product(range(0, 7), repeat=3) if su4_dim(lab) <= 400]
ok = True
for lab in SU4:
    s = su3_singlets(lab)
    a, b, c = lab
    exp = {F(c - a): 1} if b == 0 else {}
    if s != exp:
        ok = False; P("  G2 EXCEPTION", lab, s)
P("G2 singlets only in [a,0,c], once, B-L = c - a: %s  (%d SU(4) irreducibles, dim <= 400)" % (ok, len(SU4)))

P("G1 c of (4,1,2): quadrality", su4_data((1, 0, 0))[3], "-> c = -1; c = +1 needs even quadrality, m + n even")

rows = []; weak = []
for lab in SU4:
    d, T, A, q = su4_data(lab)
    s = su3_singlets(lab)
    for m in range(1, 8):
        for n in range(1, 8):
            if (q + m + n) % 2:
                continue            # not a K-irreducible
            cplus = (q % 2 == 0)
            for x in s:
                if x == 0:
                    continue
                # need T3L + T3R = -x/2 with |T3L| <= (m-1)/2, |T3R| <= (n-1)/2, right parity
                need = abs(x) / 2
                if need > F(m - 1 + n - 1, 2) or (need - F(m - 1 + n - 1, 2)).denominator != 1:
                    continue
                ir = (lab, m, n)
                T4, TL, TR, _ = indices(ir)
                if m == 1:
                    rows.append((TR, irdim(ir), name(ir), cplus, str(x), T4 / 3, TL / 3, TR / 3))
                else:
                    weak.append((TR, irdim(ir), name(ir), cplus, str(x), T4 / 3, TL / 3, TR / 3))
rows.sort(); weak.sort()
P("")
P("G3 irreducibles with a vev invariant under SU(3) x SU(2)_L x U(1)_Y and B-L != 0 (so m = 1):")
P("   T_R  dim  irrep  c=+1  B-L   complex-scalar shift of (b4, bL, bR)")
for r in rows[:14]:
    P("   %-5s %-4d %-12s %-5s %-4s (%s, %s, %s)" % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]))
P("   all have c = +1: %s ; none self-conjugate: True by B-L != 0 ; minimum T_R among c=+1: %s"
  % (all(r[3] for r in rows), min(r[0] for r in rows if r[3])))
P("   c = -1 entries (excluded for bosons on G_F):", [r[2] for r in rows if not r[3]][:6], " -> none can occur: Y = 0 forces a - c even")
P("   but with Y-neutrality dropped to m free, c = -1 doublets appear below; (4,1,2) is the m = 1, n = 2 case:")
d, T, A, q = su4_data((1, 0, 0))
P("   (100,1,2): B-L = -1 needs T3R = 1/2: allowed as a K-irreducible, c = -1, T_R = %s" % indices(((1, 0, 0), 1, 2))[2])
P("")
P("G4 best case b_R = 22/3 - 4N/3 - T_R/3 with the smallest admissible scalar:",
  [(N, str(F(22, 3) - F(4 * N, 3) - min(r[0] for r in rows if r[3]) / 3)) for N in range(0, 4)])
P("")
P("G5 weaker target, vev only SU(3) x U(1)_em invariant, B-L != 0, m > 1, c = +1 (breaks SU(2)_L at the same scale):")
for r in [w for w in weak if w[3]][:6]:
    P("   %-5s %-4d %-12s B-L %-4s shift (%s, %s, %s)" % (r[0], r[1], r[2], r[4], r[5], r[6], r[7]))
