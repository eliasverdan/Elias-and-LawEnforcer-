"""S3-b (vacuum-bit loop, iteration 3), step 4: the Dirac-index K-types of the 16's infinitesimal character, and the
sector they favour.

Post-hoc scoping computation, not pre-registered. Observation behind it: 8 of the 16 B-unique fermionic K-types of
s3b_fermion_rungs.py have gamma + rho_c in the Weyl orbit of rho + w16 or rho + w16bar (|gamma + rho_c|^2 = 165/4).
Those are the K-types gamma = w(rho + w16) - rho_c that carry the Dirac index I(16) (H8 NOTE Proposition 4 item 1):
K-types of X (x) S (S the spin module of p), the zero modes of Parthasarathy's D in towers with the 16's infinitesimal
character, NOT K-types of the towers X themselves.
Question: summed over the 20 index K-types (and with the 16bar's 20 for a vector-like set), which sector is the
twist maximum, and does such content (massless bulk 7D Dirac fermions, n = 1 each) give a B-I-I minimum at the
record's carriers (NGE's table, standard orientation)?
Index K-types: split {9/2, 7/2, 5/2, 3/2, 1/2} into an so(6) triple y1 > y2 > y3 and an so(4) pair y4 > y5; signs on
(y3, y5) both + or both - for the 16 (an even number of sign changes), mixed for the 16bar; gamma = y - rho_c with
rho_c = (2, 1, 0; 1, 0). SU(4) labels a1 = x2 + x3, a2 = x1 - x2, a3 = x2 - x3; j_L = (x4 + x5)/2, j_R = (x4 - x5)/2.
"""
import os
import sys
import itertools
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
NGE = os.path.normpath(os.path.join(HERE, '..', '..', 'ng_v5_sector_energetics_2026-10-15', 'working'))
sys.path.insert(0, NGE)
import nge_common as N          # noqa: E402
import nge_sectors as S         # noqa: E402
import cmath                    # noqa: E402

checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


# ---- twist counts (copied from s3b_fermion_scan.py, unchanged)
def ssyt_contents(shape, nmax):
    cells = [(i, j) for i, row in enumerate(shape) for j in range(row)]
    out = []
    T = {}

    def rec(k):
        if k == len(cells):
            c = [0] * nmax
            for v in T.values():
                c[v - 1] += 1
            out.append(tuple(c))
            return
        i, j = cells[k]
        lo = 1
        if j > 0:
            lo = max(lo, T[(i, j - 1)])
        if i > 0:
            lo = max(lo, T[(i - 1, j)] + 1)
        for v in range(lo, nmax + 1):
            T[(i, j)] = v
            rec(k + 1)
        T.pop((i, j), None)
    rec(0)
    return out


SU4W = {}


def Tcount(rep, sec):
    lab, tl, tr = rep
    if lab not in SU4W:
        SU4W[lab] = ssyt_contents([lab[0] + lab[1] + lab[2], lab[1] + lab[2], lab[2]], 4)
    e, fl, fr = N.SU4[sec[0]], N.SU2[sec[1]], N.SU2[sec[2]]
    p4 = [sum(n * x for n, x in zip(c, e)) % 3 for c in SU4W[lab]]
    pl = [((tl - k) * fl[0] + k * fl[1]) % 3 for k in range(tl + 1)]
    pr = [((tr - k) * fr[0] + k * fr[1]) % 3 for k in range(tr + 1)]
    c4, cl, cr = ([p.count(k) for k in range(3)] for p in (p4, pl, pr))
    untw = sum(c4[i] * cl[j] * cr[k] for i in range(3) for j in range(3) for k in range(3) if (i + j + k) % 3 == 0)
    return len(p4) * len(pl) * len(pr) - untw


def dimrep(rep):
    lab, tl, tr = rep
    a1, a2, a3 = lab
    return (a1 + 1) * (a2 + 1) * (a3 + 1) * (a1 + a2 + 2) * (a2 + a3 + 2) * (a1 + a2 + a3 + 3) // 12 * (tl + 1) * (tr + 1)


NAMES = {(2, 0, 1): '36', (1, 0, 2): '36b', (1, 2, 0): '60', (0, 2, 1): '60b', (1, 1, 0): '20', (0, 1, 1): '20b',
         (3, 0, 0): '20"', (0, 0, 3): '20"b', (1, 0, 0): '4', (0, 0, 1): '4b'}


def rname(rep):
    lab, tl, tr = rep
    return f"({NAMES.get(lab, str(list(lab)))},{tl + 1},{tr + 1})"


H = Fr(1, 2)
VALS = [Fr(9, 2), Fr(7, 2), Fr(5, 2), Fr(3, 2), Fr(1, 2)]
RHOC = (Fr(2), Fr(1), Fr(0), Fr(1), Fr(0))


def index_ktypes(even):
    out = []
    for trip in itertools.combinations(VALS, 3):
        pair = [v for v in VALS if v not in trip]
        y6 = sorted(trip, reverse=True)
        y4 = sorted(pair, reverse=True)
        for s3, s5 in ((1, 1), (-1, -1)) if even else ((1, -1), (-1, 1)):
            y = (y6[0], y6[1], s3 * y6[2], y4[0], s5 * y4[1])
            x = tuple(a - b for a, b in zip(y, RHOC))
            a1, a2, a3 = x[1] + x[2], x[0] - x[1], x[1] - x[2]
            jl, jr = (x[3] + x[4]) / 2, (x[3] - x[4]) / 2
            assert all(v.denominator == 1 and v >= 0 for v in (a1, a2, a3)) and jl >= 0 and jr >= 0, (y, x)
            omega = cmath.exp(1j * cmath.pi * float(sum(x)))
            out.append(((int(a1), int(a2), int(a3)), int(2 * jl), int(2 * jr), omega, sum(v * v for v in y)))
    return out


I16, I16b = index_ktypes(True), index_ktypes(False)
check("X1 twenty index K-types each for the 16 and the 16bar, all K-dominant, all at |gamma + rho_c|^2 = 165/4",
      len(I16) == 20 and len(I16b) == 20 and all(t[4] == Fr(165, 4) for t in I16 + I16b))
check("X2 the 16's index K-types have omega = +i and the 16bar's omega = -i (genuine, the two classes)",
      all(abs(t[3] - 1j) < 1e-9 for t in I16) and all(abs(t[3] + 1j) < 1e-9 for t in I16b))
check("X3 (4,2,1)-type control: none of them is a family K-type (H8 Prop. 4 item 4)",
      not any((t[0], t[1], t[2]) in (((1, 0, 0), 1, 0), ((0, 0, 1), 0, 1)) for t in I16 + I16b))

BII = ('B', 'I', 'I')
for label, ks in (("16", I16), ("16bar", I16b)):
    print(f"\nindex K-types of the {label} (twist maximum; B-unique marked *):")
    for t in ks:
        rep = (t[0], t[1], t[2])
        Ts = {s: Tcount(rep, s) for s in N.SECTORS}
        m = max(Ts.values())
        am = [N.sname(s) for s in N.SECTORS if Ts[s] == m]
        uniq = am == ['B-I-I']
        print(f"   {rname(rep):18s} dim {dimrep(rep):5d}  T(B-I-I) {Ts[BII]:5d}  max {m:5d} at {', '.join(am)}"
              + ("   *" if uniq else ""))
nu16 = sum(1 for t in I16 if [s for s in N.SECTORS if Tcount((t[0], t[1], t[2]), s) ==
                             max(Tcount((t[0], t[1], t[2]), s2) for s2 in N.SECTORS)] == [BII])
check("X4 four of the 16's twenty index K-types are B-unique (the 36 and 84' types with spins (5/2,1), (1,5/2), "
      "(3/2,1), (1,3/2))", nu16 == 4, f"{nu16}")

DF0 = -0.002711403687
carriers = [c for src in ('tsn', 'tst_z2') for c in S.load_carriers(src) if c['sigma'] >= S.SIGMA_HI]
tables = []
for c in carriers:
    for kL in (1.0, 2.0):
        for bid in (False, True):
            tab = S.sector_table(c['sigma'], c['rho'], c['gR'], c['g4'], orient=+1, kappaL=kL, tip='T1',
                                 bidoublet=bid, xl='portal')
            tables.append((c['sigma'], {s: tab[s]['E'] for s in N.SECTORS}))
for label, ks in (("the 16's 20", I16), ("16 + 16bar (40, vector-like)", I16 + I16b)):
    Ttot = {s: sum(Tcount((t[0], t[1], t[2]), s) for t in ks) for s in N.SECTORS}
    order = sorted(N.SECTORS, key=lambda s: -Ttot[s])
    wins = 0
    mins = {}
    for sig, E in tables:
        k = 8.0 * abs(DF0) * (2.0 * sig / 3.0) ** 2
        Es = {s: E[s] - k * Ttot[s] for s in N.SECTORS}
        b = min(N.SECTORS, key=lambda s: Es[s])
        wins += b == BII
        mins[N.sname(b)] = mins.get(N.sname(b), 0) + 1
    print(f"\n{label}: twisted totals, top four: " + ", ".join(f"{N.sname(s)} {Ttot[s]}" for s in order[:4])
          + f"; B-I-I {Ttot[BII]} (rank {order.index(BII) + 1})")
    print(f"   massless, one 7D Dirac multiplet each: B-I-I the minimum in {wins} of {len(tables)} cases; minima {mins}")
print(f"\n{sum(checks)}/{len(checks)} checks passed")
