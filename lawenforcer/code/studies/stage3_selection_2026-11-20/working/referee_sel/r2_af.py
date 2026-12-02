# Referee checks 3-6. EXPECTATIONS written before the first run (hand derivations):
#  F1 SU(4): T(4)=1/2,T(6)=1,T(10)=3,T(15)=4,T(20=[110])=13/2,T(20''=[300])=21/2,T(36=[201])=33/2;
#     A = 1,0,8,0,7,35,21.
#  F2 AF, fermions only, c=-1, chiral, A=0, all three b>0: exactly k x 16 / k x 16bar, k=1..5 (10 sets);
#     b>=0 gives the same 10. Admissible irreducibles: 12 = (R,2,1),(R,1,2), R in 4,4b,20,20b,20'',20''b.
#  F3 WITHOUT the premise c=-1 (any K-irreducible allowed): I expect NEW AF chiral anomaly-free sets, e.g.
#     (10b,1,1) + 4 (4,2,1)  [dim 42; T4 = 3+4 = 7, TL = 8, A = -8+8 = 0].  If found: c=-1 is load-bearing.
#  F4 L3 (m,n<=2, c=-1) to dim 96: non-family sets first at 80, exactly 4; L0 counts 2,16,90 at 16,32,48.
#  F5 minuscule K-irreducibles: 4 real + 4 complex; chiral A=0 sets = k x 16(bar).
#  F6 scalar sectors at N=3 (complex scalars unless 'r'): chi_R(4,1,2)+Phi(1,2,2): b=(31/3,3,7/3) ALL FREE.
#     Any set with a complex (10,1,3): b_R<0 for N>=1.  Phi+Delta_R: b_R = 1/3-4N/3.
#     record: b=(10/3-4N/3, -14/3-4N/3, -14/3-4N/3).
#  F7 Landau (1/alpha=40): thresholds -54.6,-27.3,-21.8,-18.2 at 1e2,1e4,1e5,1e6; dim-32 survivors 16 at all;
#     dim-48 survivors 90,90,48,48,48 at ratio 33,1e2,1e4,1e5,1e6 (authors' table).
import sys, math
from itertools import product
from fractions import Fraction as F
from ref_lib import *

out = open(sys.argv[1], "w")
def P(*a):
    print(*a, file=out); out.flush()

P("F1 SU(4) data from weights (dim, T, A, quadrality)")
for lab in [(1,0,0),(0,1,0),(2,0,0),(1,0,1),(1,1,0),(3,0,0),(2,0,1),(0,2,0),(4,0,0)]:
    P("  ", lab, su4_data(lab))

# all SU(4) irreps with dim <= 200
SU4 = [lab for lab in product(range(0, 8), repeat=3) if su4_dim(lab) <= 200]
P("  SU(4) irreps dim<=24:", sorted((su4_dim(l), l) for l in SU4 if su4_dim(l) <= 24))
P("  odd-quadrality irreps dim<=160 other than 4,4b: min |A| =",
  min(abs(su4_data(l)[2]) for l in SU4 if su4_data(l)[3] % 2 == 1 and su4_dim(l) > 4 and su4_dim(l) <= 160),
  " ; all dims divisible by 4:", all(su4_dim(l) % 4 == 0 for l in SU4 if su4_data(l)[3] % 2 == 1))

def kirreps(maxdimR, maxm, cminus=True):
    res = []
    for lab in SU4:
        if su4_dim(lab) > maxdimR:
            continue
        q = su4_data(lab)[3]
        for m in range(1, maxm + 1):
            for n in range(1, maxm + 1):
                if (q + m - 1 + n - 1) % 2:
                    continue
                if cminus and q % 2 == 0:
                    continue
                res.append((lab, m, n))
    return res

def search(irs, bound_fn, maxdim=None):
    """all multisets of irs with bound_fn(sums) True at every stage (sums monotone), yields dict."""
    irs = sorted(irs, key=irdim)
    idx = [indices(ir) for ir in irs]
    res = []
    def rec(i, cur, sums, dim):
        if i == len(irs):
            if cur:
                res.append((dict(cur), sums, dim))
            return
        rec(i + 1, cur, sums, dim)
        k = 0; s = sums; d = dim
        while True:
            k += 1
            s = (s[0] + idx[i][0], s[1] + idx[i][1], s[2] + idx[i][2], s[3] + idx[i][3])
            d += irdim(irs[i])
            if not bound_fn(s) or (maxdim and d > maxdim):
                break
            rec(i + 1, cur + [(irs[i], k)], s, d)
    rec(0, [], (F(0), F(0), F(0), 0), 0)
    return res

def fam_k(ms):
    S16 = {((1,0,0),2,1), ((0,0,1),1,2)}; S16b = {((0,0,1),2,1), ((1,0,0),1,2)}
    ks = set(ms.values())
    if len(ks) == 1 and (set(ms) == S16 or set(ms) == S16b):
        return ks.pop()
    return 0

def show(ms):
    return " + ".join(("%d" % k if k > 1 else "") + name(ir) for ir, k in ms.items())

def bvec(s, scal=(0, 0, 0)):
    return (F(44, 3) - F(2, 3) * s[0] - scal[0], F(22, 3) - F(2, 3) * s[1] - scal[1], F(22, 3) - F(2, 3) * s[2] - scal[2])

for strict in (True, False):
    for cminus in (True, False):
        if strict:
            bf = lambda s: s[0] < 22 and s[1] < 11 and s[2] < 11
        else:
            bf = lambda s: s[0] <= 22 and s[1] <= 11 and s[2] <= 11
        irs = [ir for ir in kirreps(200, 12, cminus) if bf(indices(ir) [:3] + (0,))]
        if not cminus:   # drop self-conjugate (real) irreducibles at once: they can never be in a chiral set
            irs = [ir for ir in irs if conj(ir) != ir]
        P("")
        P("F2/F3 AF search, strict=%s, c=-1 premise=%s: admissible irreducibles %d:" % (strict, cminus, len(irs)),
          " ".join(name(ir) for ir in sorted(irs, key=irdim)))
        sets = [(ms, s, d) for ms, s, d in search(irs, bf) if s[3] == 0 and is_chiral(ms)]
        fam = [x for x in sets if fam_k(x[0])]
        P("   chiral anomaly-free AF sets: %d ; family multiples: %d (k = %s)" % (len(sets), len(fam), sorted(fam_k(x[0]) for x in fam)))
        non = sorted([x for x in sets if not fam_k(x[0])], key=lambda x: x[2])
        P("   non-family sets: %d ; smallest:" % len(non))
        for ms, s, d in non[:12]:
            P("      dim %3d  b=%s   %s" % (d, tuple(str(x) for x in bvec(s)), show(ms)))

# SU(2)-only freedom
bf = lambda s: s[1] < 11 and s[2] < 11
irs = [ir for ir in kirreps(200, 12, True) if bf(indices(ir)[:3] + (0,))]
sets = [(ms, s, d) for ms, s, d in search(irs, bf) if s[3] == 0 and is_chiral(ms)]
P("")
P("SU(2)_L and SU(2)_R free only (c=-1): %d irreducibles, %d sets, non-family:" % (len(irs), len(sets)))
for ms, s, d in sets:
    if not fam_k(ms):
        P("      dim %3d  b=%s   %s" % (d, tuple(str(x) for x in bvec(s)), show(ms)))

# F4 L0 and L3 enumeration by dimension
P("")
big = lambda s: True
irs0 = kirreps(24, 12, True)
irs0 = [ir for ir in irs0 if irdim(ir) <= 40]
L0 = [(ms, s, d) for ms, s, d in search(irs0, big, 48) if s[3] == 0 and is_chiral(ms)]
P("F4 L0 counts by dim:", {d: sum(1 for x in L0 if x[2] == d) for d in sorted(set(x[2] for x in L0))},
  " family multiples per dim:", {d: sum(1 for x in L0 if x[2] == d and fam_k(x[0])) for d in (16, 32, 48)})
irs3 = [ir for ir in kirreps(48, 2, True) if irdim(ir) <= 88]
L3 = [(ms, s, d) for ms, s, d in search(irs3, big, 96) if s[3] == 0 and is_chiral(ms)]
P("   L3 counts by dim:", {d: sum(1 for x in L3 if x[2] == d) for d in sorted(set(x[2] for x in L3))})
for ms, s, d in L3:
    if d <= 80 and not fam_k(ms):
        P("      L3 rival dim %d: %s" % (d, show(ms)))

# F5 minuscule
mins = [(lab, m, n) for lab in [(0,0,0),(1,0,0),(0,1,0),(0,0,1)] for m in (1, 2) for n in (1, 2)
        if (su4_data(lab)[3] + m + n) % 2 == 0]
P("")
P("F5 minuscule K-irreducibles:", [(name(ir), "real" if conj(ir) == ir else "complex") for ir in mins])
cm = [ir for ir in mins if conj(ir) != ir]
ms_ = [(ms, s, d) for ms, s, d in search(cm, big, 160) if s[3] == 0 and is_chiral(ms)]
P("   chiral A=0 sets to dim 160: %d, all family multiples: %s" % (len(ms_), all(fam_k(x[0]) for x in ms_)))
# same for the UNQUOTIENTED group: minuscule irreps of SU(4)xSU(2)xSU(2)
P("   (unquotiented group: (4,1,1), (4,2,2), (1,2,1) ... are minuscule too; e.g. (4,2,2)+4(4b,1,1) has A=0: K is needed)")

# F6 scalar sectors. complex scalar: b -= T/3 ; real scalar (real irreducible): b -= T/6
def sc(ir, real=False):
    T4, TL, TR, _ = indices(ir)
    f = F(1, 6) if real else F(1, 3)
    return (f * T4, f * TL, f * TR)

def tot(lst):
    return tuple(sum(x[i] for x in lst) for i in range(3)) if lst else (0, 0, 0)

S = {"DR": ((2,0,0),1,3), "DL": ((2,0,0),3,1), "Phi": ((0,0,0),2,2), "Sig": ((1,0,1),2,2), "chiR": ((1,0,0),1,2),
     "chiL": ((1,0,0),2,1), "six": ((0,1,0),1,1), "adjR": ((0,0,0),1,3), "adj4": ((1,0,1),1,1)}
def fermb(N, scal):
    return tuple(str(x) for x in bvec((2 * N, 2 * N, 2 * N), scal))
P("")
P("F6 scalar sectors, b = (b4, bL, bR); complex scalars unless marked r (real field in a real irreducible)")
cases = [
 ("record benchmark DR+DL+Phi+Sig", [sc(S["DR"]), sc(S["DL"]), sc(S["Phi"]), sc(S["Sig"])]),
 ("Phi+DR (minimal of the record)", [sc(S["Phi"]), sc(S["DR"])]),
 ("DR alone", [sc(S["DR"])]),
 ("chiR + Phi", [sc(S["chiR"]), sc(S["Phi"])]),
 ("chiR + chiL + Phi", [sc(S["chiR"]), sc(S["chiL"]), sc(S["Phi"])]),
 ("chiR + chiL + 2 Phi", [sc(S["chiR"]), sc(S["chiL"]), sc(S["Phi"]), sc(S["Phi"])]),
 ("chiR + Phi + Sig(r)", [sc(S["chiR"]), sc(S["Phi"]), sc(S["Sig"], True)]),
 ("chiR + Phi(r) + Sig(r)", [sc(S["chiR"]), sc(S["Phi"], True), sc(S["Sig"], True)]),
 ("chiR + Phi + Sig(complex)", [sc(S["chiR"]), sc(S["Phi"]), sc(S["Sig"])]),
 ("chiR + Phi + adj4(r)", [sc(S["chiR"]), sc(S["Phi"]), sc(S["adj4"], True)]),
 ("adj4(r) + adjR(r) + Phi  [breaks only to 3-2-1-1]", [sc(S["adj4"], True), sc(S["adjR"], True), sc(S["Phi"])]),
]
for nm, lst in cases:
    t = tot(lst)
    P("   %-48s shift %-22s N=0 %-24s N=1 %-24s N=3 %s" % (nm, tuple(str(x) for x in t), fermb(0, t), fermb(1, t), fermb(3, t)))
P("   record formula check N=0..5:", [fermb(N, tot(cases[0][1])) for N in range(6)])
P("   scalar budget at N=3 (complex-scalar index sums must be below): T4 < %s, TL < %s, TR < %s"
  % (3 * (F(44,3) - 4), 3 * (F(22,3) - 4), 3 * (F(22,3) - 4)))
P("   complex (10,1,3): (T4,TL,TR) =", tuple(str(x) for x in indices(S["DR"])[:3]), "; complex (4,1,2):",
  tuple(str(x) for x in indices(S["chiR"])[:3]), "; (15,2,2):", tuple(str(x) for x in indices(S["Sig"])[:3]))

# F7 Landau
P("")
P("F7 Landau thresholds on b for 1/alpha=40:", [(r, round(-2 * math.pi * 40 / math.log(r), 2)) for r in (33, 1e2, 1e4, 1e5, 2.7e5, 1e6)])
for d in (32, 48):
    row = []
    for r in (33, 1e2, 1e4, 1e5, 1e6):
        thr = -2 * math.pi * 40 / math.log(r)
        surv = [x for x in L0 if x[2] == d and all(float(b) > thr for b in bvec(x[1]))]
        row.append("%d/%d" % (len(surv), sum(1 for x in surv if not fam_k(x[0]))))
    P("   dim %d survivors (all/non-family) at 33,1e2,1e4,1e5,1e6: %s" % (d, "  ".join(row)))
    rs = (F(34, 3), F(12), F(12))
    row = []
    for r in (33, 1e2, 1e4, 1e5, 2.7e5, 1e6):
        thr = -2 * math.pi * 40 / math.log(r)
        surv = [x for x in L0 if x[2] == d and all(float(b) > thr for b in bvec(x[1], rs))]
        row.append("%d/%d" % (len(surv), sum(1 for x in surv if not fam_k(x[0]))))
    P("   dim %d with record scalars, at 33,1e2,1e4,1e5,2.7e5,1e6: %s" % (d, "  ".join(row)))
for ms, s, d in L0:
    if d == 32 and not fam_k(ms):
        b = bvec(s); bm = min(b)
        P("      %-40s b=%s  max ratio %.2e" % (show(ms), tuple(str(x) for x in b), math.exp(2 * math.pi * 40 / abs(float(bm)))))
