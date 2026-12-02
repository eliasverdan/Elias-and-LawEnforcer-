"""S3-b (vacuum-bit loop, iteration 3), step 3: how much light bulk fermion content makes W_B the global minimum at
the record's carriers?

Post-hoc scoping computation, not pre-registered. Inputs:
  - s3b_spinor_twist.py (run 3): Delta_F(a) per real on-shell degree of freedom (units R^-4), a = m^2 R^2;
  - s3b_fermion_rungs.py (run 2): the 16 fermionic K-types with B-I-I the unique twist maximum;
  - NGE's sector table (nge_sectors.sector_table, unchanged), standard orientation (the computed bosonic sign), at the
    62 carriers with sigma >= sigma_hi, kappa_L in {1, 2}, bidoublet off or massless (as in S3-d).
Content added: n copies of a 7D Dirac fermion in one K-type r, bulk mass a fixed (not condensate-dependent). Per
twisted complex component it shifts the sector energy by 8 Delta_F(a) (2 sigma/3)^2 (8 real on-shell d.o.f. per
complex internal component; units M_eff^4, as nge_common.mode_energy). For a B-unique r every other sector s has
T_r(B-I-I) > T_r(s), so B-I-I is the minimum iff n > n_min = max_s (E(B-I-I) - E(s)) / (k (T_r(B-I-I) - T_r(s))),
k = 8 |Delta_F(a)| (2 sigma/3)^2. Reported: n_min over the 248 cases, per K-type and mass.
"""
import os
import sys
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
NGE = os.path.normpath(os.path.join(HERE, '..', '..', 'ng_v5_sector_energetics_2026-10-15', 'working'))
sys.path.insert(0, NGE)
import nge_common as N          # noqa: E402
import nge_sectors as S         # noqa: E402

checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


# ---- twist counts (copied from s3b_fermion_rungs.py, unchanged)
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


NAMES = {(2, 0, 1): '36', (1, 0, 2): '36b', (1, 2, 0): '60', (0, 2, 1): '60b', (2, 1, 0): '45', (0, 1, 2): '45b'}


def rname(rep):
    lab, tl, tr = rep
    return f"({NAMES.get(lab, str(list(lab)))},{tl + 1},{tr + 1})"


BII = ('B', 'I', 'I')
reps = [(lab, tl, tr) for lab in itertools.product(range(5), repeat=3)
        if sum(lab) <= 4 and (lab[0] + 2 * lab[1] + 3 * lab[2]) % 2 == 1
        for tl in range(6) for tr in range(6) if (tl + tr) % 2 == 1]
uniq = []
for r in reps:
    Ts = {s: Tcount(r, s) for s in N.SECTORS}
    if all(Ts[BII] > Ts[s] for s in N.SECTORS if s != BII):
        uniq.append((r, Ts))
check("U1 the 16 B-unique fermionic K-types of s3b_fermion_rungs.py (run 2) recovered", len(uniq) == 16)
print("B-unique K-types (dim; T(B-I-I); runner-up sector and its T):")
for r, Ts in uniq:
    dim = len(SU4W[r[0]]) * (r[1] + 1) * (r[2] + 1)
    ru = max((s for s in N.SECTORS if s != BII), key=lambda s: Ts[s])
    print(f"   {rname(r):14s} dim {dim:5d}  T(B-I-I) {Ts[BII]:5d}  runner-up {N.sname(ru)} {Ts[ru]:5d}")

# ---- Delta_F(a) per real on-shell d.o.f., units R^-4 (s3b_spinor_twist.py run 3, method G)
DF = {0.0: -0.002711403687, 1.0: -0.001939034821, 4.0: -0.0008126977031, 16.0: -6.080322256e-5}

carriers = [c for src in ('tsn', 'tst_z2') for c in S.load_carriers(src) if c['sigma'] >= S.SIGMA_HI]
check("U2 the 62 carriers of S3-d", len(carriers) == 62)
tables = []
for c in carriers:
    sig, rho, gR, g4 = c['sigma'], c['rho'], c['gR'], c['g4']
    for kL in (1.0, 2.0):
        for bid in (False, True):
            tab = S.sector_table(sig, rho, gR, g4, orient=+1, kappaL=kL, tip='T1', bidoublet=bid, xl='portal')
            tables.append((sig, rho / gR ** 2, {s: tab[s]['E'] for s in N.SECTORS}))
base_min = {}
for _, _, E in tables:
    b = min(N.SECTORS, key=lambda s: E[s])
    base_min[N.sname(b)] = base_min.get(N.sname(b), 0) + 1
print(f"\nNGE standard orientation, no added content: minimum sectors over {len(tables)} cases: {base_min}")

print("\nn_min = light 7D Dirac multiplets of one K-type needed for a B-I-I minimum (over the 248 cases):")
print("   K-type          a = m^2 R^2   n_min: min    median      max     sector setting the max")
summary = []
for r, Ts in uniq:
    for a, dF in DF.items():
        ns = []
        setter = {}
        for sig, V1, E in tables:
            k = 8.0 * abs(dF) * (2.0 * sig / 3.0) ** 2
            vals = [((E[BII] - E[s]) / (k * (Ts[BII] - Ts[s])), s) for s in N.SECTORS if s != BII]
            v, s = max(vals)
            ns.append(max(v, 0.0))
            setter[N.sname(s)] = setter.get(N.sname(s), 0) + 1
        ns.sort()
        summary.append((r, a, ns[0], ns[len(ns) // 2], ns[-1]))
        if a in (0.0, 16.0):
            top = max(setter.items(), key=lambda kv: kv[1])
            print(f"   {rname(r):14s}   {a:5.1f}      {ns[0]:9.3g}  {ns[len(ns) // 2]:9.3g}  {ns[-1]:9.3g}   "
                  f"{top[0]} ({top[1]})")
best = min(summary, key=lambda t: t[4])
print(f"\nsmallest worst-case n_min: {rname(best[0])} at a = {best[1]:g}: n_min <= {best[4]:.3g} in every case "
      f"(median {best[3]:.3g})")
# a one-multiplet benchmark: does a single light multiplet of any B-unique K-type do it in some case?
one = sum(1 for t in summary if t[2] <= 1.0)
print(f"(K-type, mass) pairs where ONE multiplet suffices in at least one case: {one} of {len(summary)}")
check("U3 the scan ran over every B-unique K-type and mass", len(summary) == 16 * len(DF))


def cases_one(r, Ts, dF):
    n1 = 0
    for sig, V1, E in tables:
        k = 8.0 * abs(dF) * (2.0 * sig / 3.0) ** 2
        Es = {s: E[s] - k * Ts[s] for s in N.SECTORS}
        n1 += min(N.SECTORS, key=lambda s: Es[s]) == BII
    return n1


print("\none massless multiplet (n = 1, a = 0): cases of 248 with a B-I-I minimum")
for r, Ts in uniq:
    print(f"   {rname(r):14s} {cases_one(r, Ts, DF[0.0]):4d}")

# ---- run 2 addition: the natural H8 content. The family towers' rungs through level 2 as H8's h8_candidates.py
# (run 3) lists them, multiplicity one each, both parity partners, every rung massless (a = 0). Which sector wins?
L36, L60, L20, L4 = (2, 0, 1), (1, 2, 0), (1, 1, 0), (1, 0, 0)
B36, B60, B20, B4 = (1, 0, 2), (0, 2, 1), (0, 1, 1), (0, 0, 1)
towerL = [(L4, 1, 0), (L20, 0, 1), (L20, 2, 1), (L36, 1, 0), (L36, 1, 2), (L60, 1, 0), (L36, 3, 0), (L60, 1, 2),
          (L60, 3, 2)]
towerR = [(B4, 0, 1), (B20, 1, 0), (B20, 1, 2), (B36, 0, 1), (B36, 2, 1), (B60, 0, 1), (B36, 0, 3), (B60, 2, 1),
          (B60, 2, 3)]
for name, content in (("left tower, levels 0-2", towerL), ("right tower, levels 0-2", towerR),
                      ("parity pair, levels 0-2", towerL + towerR)):
    Ttot = {s: sum(Tcount(r, s) for r in content) for s in N.SECTORS}
    order = sorted(N.SECTORS, key=lambda s: -Ttot[s])
    wins = 0
    for sig, V1, E in tables:
        k = 8.0 * abs(DF[0.0]) * (2.0 * sig / 3.0) ** 2
        for n in (1, 3, 10, 100):
            Es = {s: E[s] - n * k * Ttot[s] for s in N.SECTORS}
            wins += min(N.SECTORS, key=lambda s: Es[s]) == BII
    print(f"\n{name}: twisted totals, top four: "
          + ", ".join(f"{N.sname(s)} {Ttot[s]}" for s in order[:4]) + f"; B-I-I {Ttot[BII]} (rank "
          f"{order.index(BII) + 1})")
    print(f"   B-I-I the minimum with n = 1, 3, 10, 100 massless copies: {wins} of {4 * len(tables)} (case, n) pairs")
    if name.startswith("parity"):
        check("U4 the natural H8 content (family-tower rungs through level 2) never gives a B-I-I minimum", wins == 0)
print(f"\n{sum(checks)}/{len(checks)} checks passed")
