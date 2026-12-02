"""S3-b (vacuum-bit loop, iteration 3), step 2: which sector do light bulk fermions favour? Twist counts of every
genuine (fermionic) Pati-Salam K-type over the 16 Z3 holonomy sectors of L(3,1).

Post-hoc scoping computation, not pre-registered. Step 1 (s3b_spinor_twist.py, run 3, 15/15) found the spin-1/2 twist
coefficient Delta_F(a) < 0 for every bulk mass checked: a twisted fermionic degree of freedom LOWERS the sector energy,
by 0.21 to 0.35 times the scalar |Delta_S(a)|. So light bulk fermions in a PS irrep r add
    Delta E(s) = - y_r T_r(s),   y_r = n_r |Delta_F(a_r)| >= 0,
to sector s, T_r(s) = the number of twisted complex components of r in s (the untwisted part is sector-independent).
The H8 towers (door_h8_unitary_reps_2026-10/NOTE.md §5) leave every rung mass free, so y_r >= 0 is free for each r.

Question. Can any non-negative combination of fermionic K-types favour W_B = B-I-I over every other sector? That needs
y >= 0 with sum_r y_r (T_r(B-I-I) - T_r(s)) > 0 for all 15 other sectors s (then a large enough multiple beats any
finite NGE margin). If not, Farkas gives a mixture of other sectors that every fermion lowers at least as much as
B-I-I, and the bulk fermions cannot select W_B against it on their own.

Fermionic K-types under strict K2: SU(4) quadrality t odd (c = -1) and 2j_L + 2j_R odd (well defined on
Spin(6) x Spin(4)/Z2; H8 NOTE §3.1). Weights by semistandard tableaux; a weight with content (n_1..n_4) carries the
phase sum n_i e_i (NGE's SU4 exponents, lepton = index 3), and an SU(2) spin-j weight with content (n_1, n_2) carries
n_1 f_1 + n_2 f_2 (NGE's SU2 exponents).
"""
import os
import sys
import itertools
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
NGE = os.path.normpath(os.path.join(HERE, '..', '..', 'ng_v5_sector_energetics_2026-10-15', 'working'))
sys.path.insert(0, NGE)
import nge_common as N          # noqa: E402
import numpy as np              # noqa: E402
from scipy.optimize import linprog   # noqa: E402

checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def ssyt_contents(shape, nmax):
    """contents (n_1..n_nmax) of all semistandard tableaux of the partition shape with entries 1..nmax."""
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


def su4_weights(a1, a2, a3):
    return ssyt_contents([a1 + a2 + a3, a2 + a3, a3], 4)


def su4_dim(a1, a2, a3):
    return Fr((a1 + 1) * (a2 + 1) * (a3 + 1) * (a1 + a2 + 2) * (a2 + a3 + 2) * (a1 + a2 + a3 + 3), 12)


def su2_weights(twoj):
    return [(twoj - k, k) for k in range(twoj + 1)]


SU4W = {}


def phases4(lab, X):
    if lab not in SU4W:
        SU4W[lab] = su4_weights(*lab)
    e = N.SU4[X]
    return [sum(n * x for n, x in zip(c, e)) % 3 for c in SU4W[lab]]


def phases2(twoj, Y):
    f = N.SU2[Y]
    return [(c[0] * f[0] + c[1] * f[1]) % 3 for c in su2_weights(twoj)]


def T(rep, sec):
    """twisted complex components of the PS irrep rep = (su4 label, 2j_L, 2j_R) in sector sec."""
    lab, tl, tr = rep
    p4 = phases4(lab, sec[0])
    pl = phases2(tl, sec[1])
    pr = phases2(tr, sec[2])
    c4 = [p4.count(k) for k in range(3)]
    cl = [pl.count(k) for k in range(3)]
    cr = [pr.count(k) for k in range(3)]
    untw = sum(c4[i] * cl[j] * cr[k] for i in range(3) for j in range(3) for k in range(3) if (i + j + k) % 3 == 0)
    return len(p4) * len(pl) * len(pr) - untw


def quad(lab):
    return (lab[0] + 2 * lab[1] + 3 * lab[2]) % 4


NAMES = {(1, 0, 0): '4', (0, 0, 1): '4b', (0, 1, 0): '6', (2, 0, 0): '10', (0, 0, 2): '10b', (1, 0, 1): '15',
         (1, 1, 0): '20', (0, 1, 1): '20b', (0, 2, 0): "20'", (3, 0, 0): '20"', (0, 0, 3): '20"b', (2, 0, 1): '36',
         (1, 0, 2): '36b', (1, 2, 0): '60', (0, 2, 1): '60b', (2, 1, 0): '45', (0, 1, 2): '45b', (1, 1, 1): '64'}


def rname(rep):
    lab, tl, tr = rep
    return f"({NAMES.get(lab, str(list(lab)))},{tl + 1},{tr + 1})"


BII = ('B', 'I', 'I')
SECS = N.SECTORS
OTHER = [s for s in SECS if s != BII]

# ---------------------------------------------------------------- controls
ok = all(len(su4_weights(*lab)) == su4_dim(*lab) for lab in itertools.product(range(4), repeat=3))
check("K1 tableau counts equal the Weyl dimension for every SU(4) label up to [3,3,3]", ok)
tab = {(0, 1, 0): (0, 6, 4, 2), (2, 0, 0): (0, 9, 6, 6), (0, 2, 0): (0, 12, 14, 10), (2, 0, 1): (0, 27, 24, 24),
       (1, 2, 0): (0, 42, 40, 44)}
ok = all(tuple(T((lab, 0, 0), (X, 'I', 'I')) for X in 'ABCD') == v for lab, v in tab.items())
check("K2 ITER_02's t(A..D) for 6, 10, 20', 36, 60 (r1_twist_counts.py) reproduced", ok)
s3d = dict(zip([N.sname(s) for s in SECS], [0, 0, 20, 20, 27, 27, 20, 20, 18, 18, 20, 20, 18, 18, 20, 20]))
ok = all(T(((0, 0, 2), 2, 0), s) == s3d[N.sname(s)] for s in SECS)
check("K3 S3-d's (10bar,3,1) counts in all 16 sectors reproduced", ok)
ok = all(T(((1, 0, 0), 1, 0), s) == N.xl_twist_count(s) for s in SECS)
check("K4 NGE's X_L (4,2,1) counts (xl_twist_count) reproduced", ok)

# ---------------------------------------------------------------- the fermionic K-types
reps = []
for lab in itertools.product(range(5), repeat=3):
    if sum(lab) > 4 or quad(lab) % 2 == 0:
        continue
    for tl in range(0, 6):
        for tr in range(0, 6):
            if (tl + tr) % 2 == 1:
                reps.append((lab, tl, tr))
print(f"\nfermionic K-types enumerated: {len(reps)} (SU(4) labels with a1 + a2 + a3 <= 4, t odd; 2j_L, 2j_R <= 5, "
      f"2j_L + 2j_R odd)")
Tm = {r: {s: T(r, s) for s in SECS} for r in reps}


def argmax(r):
    m = max(Tm[r].values())
    return [s for s in SECS if Tm[r][s] == m], m


uniq_b = [r for r in reps if argmax(r)[0] == [BII]]
in_b = [r for r in reps if BII in argmax(r)[0]]
print(f"K-types with B-I-I the unique twist maximum: {len(uniq_b)}; with B-I-I among the maxima: {len(in_b)}")

# H8's family towers: the bottom layers and level-one rungs (NOTE §3.2 table), and 36/60-type K-types
h8 = [((1, 0, 0), 1, 0), ((0, 0, 1), 0, 1), ((0, 0, 1), 2, 1), ((1, 1, 0), 0, 1), ((1, 1, 0), 2, 1)]
print("\nH8 family-tower K-types (bottom layer, level one): twist maxima")
for r in h8:
    am, m = argmax(r)
    print(f"   {rname(r):12s} dim {len(SU4W[r[0]]) * (r[1] + 1) * (r[2] + 1):4d}  T(B-I-I) = {Tm[r][BII]:4d}  "
          f"max {m:4d} at {', '.join(N.sname(s) for s in am)}")
print("36- and 60-type K-types (spins up to 5/2): twist maxima")
for r in reps:
    if r[0] in ((2, 0, 1), (1, 0, 2), (1, 2, 0), (0, 2, 1)) and r[1] + r[2] <= 5:
        am, m = argmax(r)
        print(f"   {rname(r):12s} T(B-I-I) = {Tm[r][BII]:4d}  max {m:4d} at {', '.join(N.sname(s) for s in am)}")

doublet = [r for r in reps if r[1] == 1 or r[2] == 1]
ok = all(Tm[r][('A', 'w', 'I')] == Tm[r][('A', 'w', 'I')] for r in doublet) and \
    all(max(Tm[r][('A', 'w', 'I')], Tm[r][('A', 'I', 'w')]) == len(SU4W[r[0]]) * (r[1] + 1) * (r[2] + 1)
        for r in doublet)
check("K5 every fermionic K-type with an SU(2) doublet is fully twisted in A-w-I or A-I-w", ok)

# ---------------------------------------------------------------- the cone question (LP)
R = len(reps)
A = np.array([[Tm[r][BII] - Tm[r][s] for r in reps] for s in OTHER], dtype=float)
# maximise t subject to A y >= t, 0 <= y <= 1
c = np.zeros(R + 1)
c[-1] = -1.0
A_ub = np.hstack([-A, np.ones((len(OTHER), 1))])
b_ub = np.zeros(len(OTHER))
bounds = [(0, 1)] * R + [(None, None)]
res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method='highs')
tstar = -res.fun
print(f"\nLP: max over 0 <= y <= 1 of min_s sum_r y_r (T_r(B-I-I) - T_r(s)) = {tstar:.6g}")
# Farkas: a mixture lambda of the other sectors with sum_s lambda_s A_{s r} <= 0 for all r
res2 = linprog(np.zeros(len(OTHER)), A_ub=A.T, b_ub=np.zeros(R), A_eq=np.ones((1, len(OTHER))), b_eq=[1.0],
               bounds=[(0, None)] * len(OTHER), method='highs')
if res2.status == 0:
    lam = res2.x
    sup = [(N.sname(OTHER[i]), lam[i]) for i in range(len(OTHER)) if lam[i] > 1e-9]
    print("Farkas mixture (every fermionic K-type twists at least as much here as in B-I-I):",
          ", ".join(f"{n} {v:.4f}" for n, v in sup))
    # exact verification with rational weights
    lamF = [Fr(v).limit_denominator(1000) for v in lam]
    tot = sum(lamF)
    lamF = [x / tot for x in lamF]
    worst = max(sum(lamF[i] * (Tm[r][BII] - Tm[r][OTHER[i]]) for i in range(len(OTHER))) for r in reps)
    check("K6 the mixture verified exactly (rational weights): max_r sum_s lambda_s (T_r(B-I-I) - T_r(s)) <= 0",
          worst <= 0, f"max = {worst}")
else:
    print("no Farkas mixture: some combination of fermionic K-types favours B-I-I over every other sector")
check("K7 the LP and its dual agree", (tstar <= 1e-9) == (res2.status == 0), f"t* = {tstar:.3g}, dual status "
      f"{res2.status}")

# single-sector dominance, for the reading
dom = [s for s in OTHER if all(Tm[r][s] >= Tm[r][BII] for r in reps)]
print("sectors that twist every fermionic K-type at least as much as B-I-I:",
      ", ".join(N.sname(s) for s in dom) if dom else "none")
print(f"\n{sum(checks)}/{len(checks)} checks passed")
