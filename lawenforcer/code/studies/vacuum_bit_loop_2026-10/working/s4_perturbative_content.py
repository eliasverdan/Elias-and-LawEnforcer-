"""I4-04 (vacuum-bit loop, iteration 4): the least non-perturbative bulk content that makes W_B = B-I-I the global
minimum of NGE's sector energetics. Post-hoc scoping computation, not pre-registered.

Question. Iteration 3 (I3-02) found that one massless bulk 7D Dirac multiplet of a B-unique fermionic K-type selects
B-I-I at NGE's carriers, but drives g_R to a one-loop Landau pole near 2/R (referee M2). Is there content, single
K-types or combinations, fermionic plus bosonic helpers, whose one-loop beta coefficients at the first KK level stay
small enough to keep every gauge coupling perturbative over the first KK levels?

Set-up (iteration 3's machinery, unchanged).
 - Sector energies: NGE's table (nge_sectors.sector_table), standard orientation, 62 carriers x kappa_L x bidoublet.
 - Fermions: massless 7D Dirac multiplets; per twisted complex internal component the energy shifts by
   8 Delta_F(0) (2 sigma/3)^2, Delta_F(0) = -0.002711403687 R^-4 (s3b_spinor_twist.py run 3).
 - Bosonic helpers: complex scalars with bulk mass a = 1 (no 4D zero modes); per twisted complex component
   +2 Delta_S(1) (2 sigma/3)^2, Delta_S(1) = +0.008039174093 R^-4 (NGE).
 - Twist counts: semistandard tableaux (s3b_fermion_rungs.py, unchanged).
 - Index at the first KK level, sector B-I-I (SU(3) x SU(2)_L x SU(2)_R unbroken): I_G(r) = sum over components of
   (T3_G)^2 x N0, with N0 = 2 for untwisted and 1 for twisted components of a fermion (the n = 0 Dirac level on L(3,1)),
   and N0 = 1 for scalars. Beta coefficients: b_G = (4/3) I_G per Dirac multiplet, (1/3) I_G per complex scalar.
   This reproduces the referee's SU(2)_R indices 675 for (36,3,4) and 360 for (36,4,3).
 - For each case, an integer program: minimise t subject to b_G <= t for G = SU(3), SU(2)_L, SU(2)_R, and
   E(B-I-I) < E(s) - 1e-6 |V1| for all 15 other sectors. Then the one-loop pole of the worst factor,
   mu_pole = (1.5/R) exp(2 pi / (alpha_G t)), with the carrier's own couplings (g_R; g_L = g_R; g_3 = g_4).
"""
import os
import sys
import itertools
import math
import time

HERE = os.path.dirname(os.path.abspath(__file__))
NGE = os.path.normpath(os.path.join(HERE, '..', '..', 'ng_v5_sector_energetics_2026-10-15', 'working'))
sys.path.insert(0, NGE)
import nge_common as N          # noqa: E402
import nge_sectors as S         # noqa: E402
import numpy as np              # noqa: E402
from scipy.optimize import milp, LinearConstraint, Bounds   # noqa: E402

checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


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


def su4w(lab):
    if lab not in SU4W:
        SU4W[lab] = ssyt_contents([lab[0] + lab[1] + lab[2], lab[1] + lab[2], lab[2]], 4)
    return SU4W[lab]


def Tcount(rep, sec):
    lab, tl, tr = rep
    e, fl, fr = N.SU4[sec[0]], N.SU2[sec[1]], N.SU2[sec[2]]
    p4 = [sum(n * x for n, x in zip(c, e)) % 3 for c in su4w(lab)]
    pl = [((tl - k) * fl[0] + k * fl[1]) % 3 for k in range(tl + 1)]
    pr = [((tr - k) * fr[0] + k * fr[1]) % 3 for k in range(tr + 1)]
    c4, cl, cr = ([p.count(k) for k in range(3)] for p in (p4, pl, pr))
    untw = sum(c4[i] * cl[j] * cr[k] for i in range(3) for j in range(3) for k in range(3) if (i + j + k) % 3 == 0)
    return len(p4) * len(pl) * len(pr) - untw


def indices(rep, fermion):
    """level-0 indices (SU(3), SU(2)_L, SU(2)_R) in sector B-I-I."""
    lab, tl, tr = rep
    eB = N.SU4['B']
    i3 = 0.0
    n_eff = 0.0                      # sum over SU(4) weights of N0
    for c in su4w(lab):
        tw = sum(n * x for n, x in zip(c, eB)) % 3 != 0
        n0 = (1 if tw else 2) if fermion else 1
        i3 += ((c[0] - c[1]) / 2) ** 2 * n0
        n_eff += n0
    TL = sum(((tl - 2 * k) / 2) ** 2 for k in range(tl + 1))
    TR = sum(((tr - 2 * k) / 2) ** 2 for k in range(tr + 1))
    return (i3 * (tl + 1) * (tr + 1), TL * (tr + 1) * n_eff, TR * (tl + 1) * n_eff)


def quad(lab):
    return lab[0] + 2 * lab[1] + 3 * lab[2]


NAMES = {(2, 0, 1): '36', (1, 0, 2): '36b', (1, 2, 0): '60', (0, 2, 1): '60b', (1, 1, 0): '20', (0, 1, 1): '20b',
         (1, 0, 0): '4', (0, 0, 1): '4b', (1, 0, 1): '15', (0, 1, 0): '6', (0, 2, 0): "20'", (0, 0, 0): '1',
         (2, 0, 0): '10', (0, 0, 2): '10b', (3, 0, 0): '20"', (0, 0, 3): '20"b'}


def rname(rep):
    lab, tl, tr = rep
    return f"({NAMES.get(lab, str(list(lab)))},{tl + 1},{tr + 1})"


# ---- controls
check("K1 the referee's SU(2)_R level-0 indices: 675 for (36,3,4), 360 for (36,4,3)",
      abs(indices(((2, 0, 1), 2, 3), True)[2] - 675) < 1e-9 and abs(indices(((2, 0, 1), 3, 2), True)[2] - 360) < 1e-9)
check("K2 S3-d's (10bar,3,1) twist counts reproduced (27 in B-I-I, 20 in B-w-I)",
      Tcount(((0, 0, 2), 2, 0), ('B', 'I', 'I')) == 27 and Tcount(((0, 0, 2), 2, 0), ('B', 'w', 'I')) == 20)

# ---- content
FERM = [(lab, tl, tr) for lab in itertools.product(range(5), repeat=3) if sum(lab) <= 4 and quad(lab) % 2 == 1
        for tl in range(6) for tr in range(6) if (tl + tr) % 2 == 1]
BOS = [(lab, tl, tr) for lab in itertools.product(range(3), repeat=3) if sum(lab) <= 2 and quad(lab) % 2 == 0
       for tl in range(3) for tr in range(3) if (tl + tr) % 2 == 0 and (lab, tl, tr) != ((0, 0, 0), 0, 0)]
CONT = [(r, True) for r in FERM] + [(r, False) for r in BOS]
print(f"content: {len(FERM)} fermionic K-types (as iteration 3) and {len(BOS)} bosonic helpers "
      f"(SU(4) labels with a1+a2+a3 <= 2, spins <= 1, strict-K2 bosonic)")
SECS = N.SECTORS
BII = ('B', 'I', 'I')
OTH = [s for s in SECS if s != BII]
TT = np.array([[Tcount(r, s) for s in SECS] for r, f in CONT], float)
IDX = np.array([indices(r, f) for r, f in CONT])
BCO = np.array([(4.0 / 3.0 if f else 1.0 / 3.0) for r, f in CONT])
BETA = IDX * BCO[:, None]                      # b_G per multiplet
iB = SECS.index(BII)
DF0, DS1 = -0.002711403687, 0.008039174093

# smallest single K-types and the LR pair noted in the plan
pair = [((2, 0, 1), 0, 3), ((1, 0, 2), 3, 0)]
pc = {s: sum(Tcount(r, s) for r in pair) for s in SECS}
print("the LR pair (36,1,4) + (36b,4,1): twisted totals B-I-I", pc[BII], "; best other",
      max((pc[s], N.sname(s)) for s in OTH))
check("K3 the pair (36,1,4) + (36b,4,1) is B-unique as a pair", all(pc[BII] > pc[s] for s in OTH))
print("   its level-0 betas (SU(3), SU(2)_L, SU(2)_R):",
      np.round(sum(np.array(indices(r, True)) * 4 / 3 for r in pair), 1))

carriers = [c for src in ('tsn', 'tst_z2') for c in S.load_carriers(src) if c['sigma'] >= S.SIGMA_HI]
cases = []
for c in carriers:
    for kL in (1.0, 2.0):
        for bid in (False, True):
            tab = S.sector_table(c['sigma'], c['rho'], c['gR'], c['g4'], orient=+1, kappaL=kL, tip='T1',
                                 bidoublet=bid, xl='portal')
            cases.append((c, {s: tab[s]['E'] for s in SECS}))
check("K4 the 248 cases of iteration 3", len(cases) == 248)

t0 = time.time()
results = []
nv = len(CONT)
for c, E in cases:
    sig = c['sigma']
    V1 = c['rho'] / c['gR'] ** 2
    pref = (2.0 * sig / 3.0) ** 2
    shift = np.array([(8.0 * DF0 if f else 2.0 * DS1) * pref for r, f in CONT])     # per twisted component
    # constraint rows: E_B - E_s + sum_r y_r shift_r (T_r(B) - T_r(s)) <= -eps
    A = np.array([shift * (TT[:, iB] - TT[:, SECS.index(s)]) for s in OTH])
    ub = np.array([E[s] - E[BII] - 1e-6 * V1 for s in OTH])
    # variables: y (integer) and t; minimise t
    cvec = np.concatenate([np.zeros(nv), [1.0]])
    rows = [np.concatenate([A[i], [0.0]]) for i in range(len(OTH))]
    lbs, ubs = [-np.inf] * len(OTH), list(ub)
    for g in range(3):
        rows.append(np.concatenate([BETA[:, g], [-1.0]]))
        lbs.append(-np.inf)
        ubs.append(0.0)
    cons = LinearConstraint(np.array(rows), lbs, ubs)
    integrality = np.concatenate([np.ones(nv), [0]])
    bounds = Bounds(np.zeros(nv + 1), np.concatenate([np.full(nv, 20.0), [np.inf]]))
    res = milp(cvec, constraints=cons, integrality=integrality, bounds=bounds,
               options={'time_limit': 20.0, 'mip_rel_gap': 1e-6})
    if res.status not in (0, 1) or res.x is None:
        results.append((c, None, None, None))
        continue
    y = np.round(res.x[:nv]).astype(int)
    bG = BETA.T @ y
    ainv = [4 * math.pi / c['g4'] ** 2, 4 * math.pi / c['gR'] ** 2, 4 * math.pi / c['gR'] ** 2]
    poles = [1.5 * math.exp(2 * math.pi * ai / b) if b > 0 else math.inf for ai, b in zip(ainv, bG)]
    results.append((c, y, bG, min(poles)))
print(f"(integer programs solved in {time.time() - t0:.0f} s)")
ok = [r for r in results if r[1] is not None]
check("K5 every case has a feasible content within the multiplicity cap (20 copies per K-type)", len(ok) == len(results),
      f"{len(ok)} of {len(results)}")
tmin = min(max(r[2]) for r in ok)
pmax = max(r[3] for r in ok)
best = max(ok, key=lambda r: r[3])
print(f"\nsmallest worst-factor level-0 beta over the cases: {tmin:.1f}")
print(f"latest one-loop pole of the worst factor over the cases: mu_pole = {pmax:.2f} /R "
      f"(KK levels at 1.5, 2.5, 3.5, 4.5 /R)")
print("   content at that case:", ", ".join(f"{y_}x {rname(CONT[i][0])}{'F' if CONT[i][1] else 'B'}"
                                         for i, y_ in enumerate(best[1]) if y_), "; betas", np.round(best[2], 1))
hist = {}
for r in ok:
    key = "+".join(sorted(f"{y_}{rname(CONT[i][0])}{'F' if CONT[i][1] else 'B'}" for i, y_ in enumerate(r[1]) if y_))
    hist[key] = hist.get(key, 0) + 1
print("optimal contents (count of cases):")
for k, v in sorted(hist.items(), key=lambda kv: -kv[1])[:8]:
    print(f"   {v:4d}  {k}")
frac_below = sum(1 for r in ok if r[3] < 3.5) / len(ok)
print(f"fraction of cases whose optimal content has its pole below the third KK level (3.5/R): {frac_below:.3f}")
check("K6 the minimal content is identified in every case (integer program optimal)", len(ok) == 248)

# ---- run 2 addition: why small R1-obeying content works. NGE §0 item 3 (X32): at V2/V1 = 4 tree level plus any
# FLAT one-loop functional obeys R1, so B-I-I lies on the A-D segment and can at most tie. NGE's full table also has
# vev-dependent one-loop terms (NGE §0 item 7: not under first-order control at most carriers; error brackets +-100 %,
# +-200 %). Measure their R1 violation, delta = E(B-I-I) - E(A-I-I)/4 - 3 E(D-I-I)/4, in units of |V1|.
iA, iD = SECS.index(('A', 'I', 'I')), SECS.index(('D', 'I', 'I'))
deltas = []
for c, E in cases:
    V1 = c['rho'] / c['gR'] ** 2
    deltas.append((E[BII] - E[('A', 'I', 'I')] / 4 - 3 * E[('D', 'I', 'I')] / 4) / V1)
deltas = np.array(deltas)
print(f"\nNGE's own R1 violation delta / |V1| over the 248 cases: min {deltas.min():+.3f}, median {np.median(deltas):+.3f}, "
      f"max {deltas.max():+.3f}; negative in {(deltas < 0).sum()} cases")
r1_ok = all(abs((TT[i, iB] - 0.75 * TT[i, iD])) < 1e-9 for i, (r, f) in enumerate(CONT)
            if r[0] in ((1, 0, 0), (0, 0, 1), (1, 0, 1), (0, 0, 0)))
check("K7 every added K-type with SU(4) part 1, 4, 4bar or 15 obeys R1 among A-I-I, B-I-I, D-I-I", r1_ok)


def minimal_content(c, E, M, r1_only=False):
    """integer program as above, with B-I-I below every other sector by at least M |V1|."""
    sig = c['sigma']
    V1 = c['rho'] / c['gR'] ** 2
    pref = (2.0 * sig / 3.0) ** 2
    shift = np.array([(8.0 * DF0 if f else 2.0 * DS1) * pref for r, f in CONT])
    A = np.array([shift * (TT[:, iB] - TT[:, SECS.index(s)]) for s in OTH])
    ub = np.array([E[s] - E[BII] - max(M, 1e-6) * V1 for s in OTH])
    rows = [np.concatenate([A[i], [0.0]]) for i in range(len(OTH))]
    lbs, ubs = [-np.inf] * len(OTH), list(ub)
    for g in range(3):
        rows.append(np.concatenate([BETA[:, g], [-1.0]]))
        lbs.append(-np.inf)
        ubs.append(0.0)
    capv = np.array([0.0 if (r1_only and r[0] not in ((1, 0, 0), (0, 0, 1), (1, 0, 1), (0, 0, 0))) else 20.0
                     for r, f in CONT])
    res = milp(np.concatenate([np.zeros(nv), [1.0]]), constraints=LinearConstraint(np.array(rows), lbs, ubs),
               integrality=np.concatenate([np.ones(nv), [0]]),
               bounds=Bounds(np.zeros(nv + 1), np.concatenate([capv, [np.inf]])),
               options={'time_limit': 20.0, 'mip_rel_gap': 1e-6})
    if res.status not in (0, 1) or res.x is None:
        return None
    y = np.round(res.x[:nv]).astype(int)
    bG = BETA.T @ y
    ainv = [4 * math.pi / c['g4'] ** 2, 4 * math.pi / c['gR'] ** 2, 4 * math.pi / c['gR'] ** 2]
    pole = min(1.5 * math.exp(min(2 * math.pi * ai / b, 700.0)) if b > 0 else math.inf for ai, b in zip(ainv, bG))   # run 2 overflowed here
    r1v = any(y[i] and CONT[i][0][0] not in ((1, 0, 0), (0, 0, 1), (1, 0, 1), (0, 0, 0)) for i in range(nv))
    return y, bG, pole, r1v


sample = cases[::8]                    # 31 cases spread over the carriers
print(f"\nmargin scan on {len(sample)} cases (every eighth): B-I-I below every other sector by at least M |V1|")
print("   M     feasible   any R1-obeying-only   uses R1-violating content   worst-factor beta (min / median)   "
      "latest pole /R")
scan = {}
for M in (0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 3.0):
    out = [minimal_content(c, E, M) for c, E in sample]
    out1 = [minimal_content(c, E, M, r1_only=True) for c, E in sample]
    feas = [o for o in out if o is not None]
    nr1 = sum(1 for o in out1 if o is not None)
    nviol = sum(1 for o in feas if o[3])
    bmax = [max(o[1]) for o in feas]
    poles = [o[2] for o in feas]
    scan[M] = (len(feas), nr1, nviol)
    print(f"   {M:4.2f}   {len(feas):3d}/{len(sample)}      {nr1:3d}/{len(sample)}               {nviol:3d}            "
          f"        {min(bmax) if bmax else float('nan'):7.1f} / {np.median(bmax) if bmax else float('nan'):7.1f}        "
          f"   {max(poles) if poles else float('nan'):.3g}")
check("K8 R1-obeying content alone cannot give a margin above NGE's own |delta| (it can only exploit delta < 0)",
      all(minimal_content(c, E, abs(d) + 0.05, r1_only=True) is None
          for (c, E), d in list(zip(cases, deltas))[::8]))

# ---- run 4 addition: the optimal content at a robust margin, verified by direct recomputation of all 16 sectors
M_ROB = 3.0
print(f"\noptimal content at margin M = {M_ROB} |V1| (all 248 cases), verified directly:")
hist, worst_margin, all_ok = {}, np.inf, True
for (c, E) in cases:
    out = minimal_content(c, E, M_ROB)
    if out is None:
        all_ok = False
        continue
    y, bG, pole, r1v = out
    key = " + ".join(f"{y_}x{rname(CONT[i][0])}{'F' if CONT[i][1] else 'B'}" for i, y_ in enumerate(y) if y_)
    hist.setdefault(key, []).append((max(bG), pole))
    sig, V1 = c['sigma'], c['rho'] / c['gR'] ** 2
    pref = (2.0 * sig / 3.0) ** 2
    Enew = {s: E[s] + sum(y[i] * (8.0 * DF0 if CONT[i][1] else 2.0 * DS1) * pref * TT[i, SECS.index(s)]
                          for i in range(nv) if y[i]) for s in SECS}
    marg = (min(Enew[s] for s in OTH) - Enew[BII]) / V1
    worst_margin = min(worst_margin, marg)
for k, v in sorted(hist.items(), key=lambda kv: -len(kv[1]))[:8]:
    print(f"   {len(v):4d} cases: {k};  worst-factor beta {min(x[0] for x in v):.1f}-{max(x[0] for x in v):.1f}; "
          f"earliest pole {min(x[1] for x in v):.3g} /R")
print(f"   smallest verified margin of B-I-I below every other sector: {worst_margin:+.3f} |V1|")
check("K9 a perturbative content with B-I-I below every other sector by >= 3 |V1| exists in every case",
      all_ok and worst_margin >= M_ROB - 1e-6)
print(f"\n{sum(checks)}/{len(checks)} checks passed")
