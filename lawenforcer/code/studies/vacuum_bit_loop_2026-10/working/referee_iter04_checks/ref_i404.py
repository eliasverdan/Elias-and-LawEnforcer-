"""Referee (iteration 4), I4-04: independent recomputation of the least non-perturbative bulk content.

Independent pieces (the draft uses semistandard tableaux and per-weight sums):
 - twist counts by the WEYL CHARACTER FORMULA det[x_i^(lambda_j + 4 - j)] / det[x_i^(4 - j)] at the holonomies,
   regularised by a tiny generic perturbation in mpmath (80 digits); SU(2) characters by sin((2j+1)th/2)/sin(th/2);
 - level-0 Dynkin indices in B-I-I by second derivatives of class-projected characters,
   I_k = -d^2/dth^2 (1/3) sum_m w^(-mk) chi(B^m exp(i th T3)) at th = 0, not by enumerating weights;
 - NGE's sector table itself is imported unchanged (nge_sectors.sector_table), as the draft does;
 - the integer programs are re-solved with these counts and indices, with a secondary objective (fewest multiplets at
   the optimal worst beta) and an LR-symmetric variant;
 - robustness: NGE's own control flag (PLAN sec. 3: vev-dependent one loop above |V1| = OUT-OF-CONTROL), NGE's U2
   brackets reversed (B-I-I at its upper end, competitors at their lower end) and NGE's U1 resummed model, all with the
   content held fixed;
 - running: one-loop thresholds over the KK TOWER (the iteration-3 referee's method), not the first level alone.
Writes nothing but its own output (stdout).
"""
import os
import sys
import math
import time
import cmath
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
NGEW = os.path.join(SR, "studies/ng_v5_sector_energetics_2026-10-15/working")
sys.path.insert(0, NGEW)
import nge_common as N          # noqa: E402  (inserts SR/scripts/_deps)
import nge_sectors as S         # noqa: E402
import numpy as np              # noqa: E402
import mpmath as mp             # noqa: E402
from scipy.optimize import milp, LinearConstraint, Bounds   # noqa: E402

T0 = time.time()
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


mp.mp.dps = 160          # run 1 used 80 digits with EPS 1e-25: the Vandermonde ratio lost precision at A (assert)
W = mp.exp(2j * mp.pi / 3)
PERT = [mp.mpf('0.31'), mp.mpf('1.17'), mp.mpf('2.53'), mp.mpf('3.91')]
EPS = mp.mpf('1e-15')


def _weyl_at(lam, xs, eps):
    ys = [xs[i] * mp.exp(1j * eps * PERT[i]) for i in range(4)]
    num = mp.matrix(4, 4)
    den = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            num[i, j] = ys[i] ** (lam[j] + 3 - j)
            den[i, j] = ys[i] ** (3 - j)
    return mp.det(num) / mp.det(den)


def weyl_chi4(lab, xs):
    """SU(4) character at diag(xs) by the Weyl character formula, perturbed off degeneracies and Richardson-extrapolated
    in the perturbation (run 2 had an O(eps) bias at non-trivial holonomies)."""
    a1, a2, a3 = lab
    lam = [a1 + a2 + a3, a2 + a3, a3, 0]
    return 2 * _weyl_at(lam, xs, EPS) - _weyl_at(lam, xs, 2 * EPS)


def dim4(lab):
    a1, a2, a3 = lab
    return (a1 + 1) * (a2 + 1) * (a3 + 1) * (a1 + a2 + 2) * (a2 + a3 + 2) * (a1 + a2 + a3 + 3) // 12


def chi2(twoj, hol):
    if hol == 'I':
        return mp.mpf(twoj + 1)
    th2 = 2 * mp.pi / 3                     # e^{i th/2} = w
    return mp.sin((twoj + 1) * th2) / mp.sin(th2)


_C4 = {}


def chi4_sector(lab, X):
    key = (lab, X)
    if key not in _C4:
        xs = [W ** e for e in N.SU4[X]]
        _C4[key] = weyl_chi4(lab, xs)
    return _C4[key]


def T_weyl(rep, s):
    lab, tl, tr = rep
    d = dim4(lab) * (tl + 1) * (tr + 1)
    c = chi4_sector(lab, s[0]) * chi2(tl, s[1]) * chi2(tr, s[2])
    v = 2 * (d - mp.re(c)) / 3
    r = int(mp.nint(v))
    assert abs(v - r) < 1e-20, (rep, s, v)
    return r


def su3_index_classes(lab):
    """(I_untw, I_tw): sums of T3(w)^2 over SU(4) weights untwisted / twisted by B = (w, w, w, 1)."""
    eB = N.SU4['B']
    h = mp.mpf('1e-12')

    def Zk(th, k):
        tot = mp.mpc(0)
        for m in range(3):
            xs = [W ** (m * eB[0]) * mp.exp(1j * th / 2), W ** (m * eB[1]) * mp.exp(-1j * th / 2), W ** (m * eB[2]),
                  W ** (m * eB[3])]
            tot += W ** (-m * k) * weyl_chi4(lab, xs)
        return tot / 3

    out = []
    for k in range(3):
        d2 = (Zk(h, k) - 2 * Zk(0, k) + Zk(-h, k)) / h ** 2
        out.append(float(mp.re(-d2)))
    return out[0], out[1] + out[2]


def n_classes(lab):
    d = dim4(lab)
    c = chi4_sector(lab, 'B')
    nun = int(mp.nint((d + 2 * mp.re(c)) / 3))
    return nun, d - nun


def TSU2(twoj):
    j = twoj / 2
    return j * (j + 1) * (2 * j + 1) / 3


def indices_ref(rep, fermion):
    lab, tl, tr = rep
    Iu, It = su3_index_classes(lab)
    nun, ntw = n_classes(lab)
    if fermion:
        i3, neff = 2 * Iu + It, 2 * nun + ntw
    else:
        i3, neff = Iu + It, nun + ntw
    return (i3 * (tl + 1) * (tr + 1), TSU2(tl) * (tr + 1) * neff, TSU2(tr) * (tl + 1) * neff)


# ---------------------------------------------------------------- COPIED from s4_perturbative_content.py for comparison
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


def Tcount_draft(rep, sec):
    lab, tl, tr = rep
    e, fl, fr = N.SU4[sec[0]], N.SU2[sec[1]], N.SU2[sec[2]]
    w4 = ssyt_contents([lab[0] + lab[1] + lab[2], lab[1] + lab[2], lab[2]], 4)
    p4 = [sum(n * x for n, x in zip(c, e)) % 3 for c in w4]
    pl = [((tl - k) * fl[0] + k * fl[1]) % 3 for k in range(tl + 1)]
    pr = [((tr - k) * fr[0] + k * fr[1]) % 3 for k in range(tr + 1)]
    c4, cl, cr = ([p.count(k) for k in range(3)] for p in (p4, pl, pr))
    untw = sum(c4[i] * cl[j] * cr[k] for i in range(3) for j in range(3) for k in range(3) if (i + j + k) % 3 == 0)
    return len(p4) * len(pl) * len(pr) - untw


def indices_draft(rep, fermion):
    lab, tl, tr = rep
    eB = N.SU4['B']
    i3 = 0.0
    n_eff = 0.0
    for c in ssyt_contents([lab[0] + lab[1] + lab[2], lab[1] + lab[2], lab[2]], 4):
        tw = sum(n * x for n, x in zip(c, eB)) % 3 != 0
        n0 = (1 if tw else 2) if fermion else 1
        i3 += ((c[0] - c[1]) / 2) ** 2 * n0
        n_eff += n0
    TL = sum(((tl - 2 * k) / 2) ** 2 for k in range(tl + 1))
    TR = sum(((tr - 2 * k) / 2) ** 2 for k in range(tr + 1))
    return (i3 * (tl + 1) * (tr + 1), TL * (tr + 1) * n_eff, TR * (tl + 1) * n_eff)
# ---------------------------------------------------------------- end of copy


def quad(lab):
    return lab[0] + 2 * lab[1] + 3 * lab[2]


FERM = [(lab, tl, tr) for lab in itertools.product(range(5), repeat=3) if sum(lab) <= 4 and quad(lab) % 2 == 1
        for tl in range(6) for tr in range(6) if (tl + tr) % 2 == 1]
BOS = [(lab, tl, tr) for lab in itertools.product(range(3), repeat=3) if sum(lab) <= 2 and quad(lab) % 2 == 0
       for tl in range(3) for tr in range(3) if (tl + tr) % 2 == 0 and (lab, tl, tr) != ((0, 0, 0), 0, 0)]
CONT = [(r, True) for r in FERM] + [(r, False) for r in BOS]
SECS = N.SECTORS
BII = ('B', 'I', 'I')
iB = SECS.index(BII)
OTH = [s for s in SECS if s != BII]
NAMES = {(2, 0, 1): '36', (1, 0, 2): '36b', (1, 0, 0): '4', (0, 0, 1): '4b', (1, 0, 1): '15', (0, 0, 0): '1',
         (0, 1, 0): '6', (2, 0, 0): '10', (0, 0, 2): '10b', (0, 2, 0): "20'", (1, 1, 0): '20', (0, 1, 1): '20b'}


def rname(rep, f):
    lab, tl, tr = rep
    return f"({NAMES.get(lab, str(list(lab)))},{tl + 1},{tr + 1}){'F' if f else 'B'}"


t1 = time.time()
TT = np.array([[T_weyl(r, s) for s in SECS] for r, f in CONT], float)
TD = np.array([[Tcount_draft(r, s) for s in SECS] for r, f in CONT], float)
check("T1 twist counts by the Weyl character formula equal the draft's tableau counts for all 317 K-types x 16 sectors",
      np.array_equal(TT, TD), f"({time.time() - t1:.0f} s; max difference {np.max(np.abs(TT - TD)):.0f})")
t1 = time.time()
IDX = np.array([indices_ref(r, f) for r, f in CONT])
IDD = np.array([indices_draft(r, f) for r, f in CONT])
check("T2 level-0 indices (SU(3), SU(2)_L, SU(2)_R) in B-I-I by character derivatives equal the draft's for all 317",
      np.allclose(IDX, IDD, atol=1e-6), f"({time.time() - t1:.0f} s; max difference {np.max(np.abs(IDX - IDD)):.1e})")
i36 = CONT.index((((2, 0, 1), 0, 1), True))
print(f"   (36,1,2) fermion: twist counts B-I-I {TT[i36, iB]:.0f}, A-I-I {TT[i36, SECS.index(('A', 'I', 'I'))]:.0f}, "
      f"D-I-I {TT[i36, SECS.index(('D', 'I', 'I'))]:.0f}, A-I-w {TT[i36, SECS.index(('A', 'I', 'w'))]:.0f}; "
      f"level-0 indices {np.round(IDX[i36], 3)}; betas {np.round(IDX[i36] * 4 / 3, 3)}")
for nm, rep in (('(1,1,3)', ((0, 0, 0), 0, 2)), ('(1,2,2)', ((0, 0, 0), 1, 1)), ('(1,3,1)', ((0, 0, 0), 2, 0))):
    i = CONT.index((rep, False))
    print(f"   {nm} scalar: twist counts B-I-I {TT[i, iB]:.0f}, A-I-w {TT[i, SECS.index(('A', 'I', 'w'))]:.0f}, "
          f"A-w-I {TT[i, SECS.index(('A', 'w', 'I'))]:.0f}; betas {np.round(IDX[i] / 3, 4)}")
check("T3 strict K2: every fermionic K-type has odd quadrality and odd 2jL + 2jR (c = -1), every boson even (c = +1)",
      all(quad(r[0]) % 2 == 1 and (r[1] + r[2]) % 2 == 1 for r, f in CONT if f) and
      all(quad(r[0]) % 2 == 0 and (r[1] + r[2]) % 2 == 0 for r, f in CONT if not f))
BCO = np.array([(4.0 / 3.0 if f else 1.0 / 3.0) for r, f in CONT])
BETA = IDX * BCO[:, None]
DF0 = -0.002711403687              # Delta_F(0) (iteration 3; the iteration-3 referee's heat-kernel images confirm it)
DS1 = N.Ecached('S', 1, 1.0) - N.Ecached('S', 0, 1.0)
print(f"   Delta_S(1) from NGE's machinery: {DS1:.12f}")

# ---------------------------------------------------------------- the cases, with NGE's vev-dependent parts
carriers = [c for src in ('tsn', 'tst_z2') for c in S.load_carriers(src) if c['sigma'] >= S.SIGMA_HI]
cases = []
for c in carriers:
    for kL in (1.0, 2.0):
        for bid in (False, True):
            tab = S.sector_table(c['sigma'], c['rho'], c['gR'], c['g4'], orient=+1, kappaL=kL, tip='T1', bidoublet=bid,
                                 xl='portal')
            V1 = c['rho'] / c['gR'] ** 2
            E = {s: tab[s]['E'] for s in SECS}
            vev = {}
            for s in SECS:
                r = tab[s]['rank']
                fl = tab[s]['loop'] if r == 0 else S.flat_loop(s, c['sigma'], c['rho'], c['gR'], bid)
                vev[s] = tab[s]['loop'] - fl
            ctl = max(abs(vev[s]) for s in SECS if tab[s]['rank'] > 0) / V1
            cases.append(dict(c=c, kL=kL, bid=bid, E=E, vev=vev, rank={s: tab[s]['rank'] for s in SECS}, V1=V1,
                              ctl=ctl))
check("C1 the 248 cases (62 carriers x kappa_L 1, 2 x bidoublet off/on), standard orientation", len(cases) == 248)
dl = np.array([(cs['E'][BII] - cs['E'][('A', 'I', 'I')] / 4 - 3 * cs['E'][('D', 'I', 'I')] / 4) / cs['V1'] for cs in cases])
print(f"   delta/|V1|: min {dl.min():+.3f}, median {np.median(dl):+.3f}, max {dl.max():+.3f}; negative in {(dl < 0).sum()}; "
      f"|delta| > 3 in {(np.abs(dl) > 3).sum()}; |delta| > 1 in {(np.abs(dl) > 1).sum()}")
ctl = np.array([cs['ctl'] for cs in cases])
print(f"   NGE's control ratio ctl (largest vev-dependent one loop / |V1|): min {ctl.min():.2f}, median {np.median(ctl):.2f},"
      f" max {ctl.max():.2f}; ctl > 1 (OUT-OF-CONTROL under NGE PLAN sec. 3) in {(ctl > 1).sum()} of 248")


def solve_ip(cs, M, lr=False, secondary=False, cap=20):
    V1 = cs['V1']
    pref = (2.0 * cs['c']['sigma'] / 3.0) ** 2
    shift = np.array([(8.0 * DF0 if f else 2.0 * DS1) * pref for r, f in CONT])
    nvv = len(CONT)
    A = np.array([shift * (TT[:, iB] - TT[:, SECS.index(s)]) for s in OTH])
    ub = np.array([cs['E'][s] - cs['E'][BII] - max(M, 1e-6) * V1 for s in OTH])
    rows = [np.concatenate([A[i], [0.0]]) for i in range(len(OTH))]
    lbs, ubs = [-np.inf] * len(OTH), list(ub)
    for g in range(3):
        rows.append(np.concatenate([BETA[:, g], [-1.0]]))
        lbs.append(-np.inf)
        ubs.append(0.0)
    if lr:
        for i, (r, f) in enumerate(CONT):
            lab, tl, tr = r
            partner = ((lab[2], lab[1], lab[0]), tr, tl)
            j = CONT.index((partner, f))
            if j > i:
                row = np.zeros(nvv + 1)
                row[i], row[j] = 1, -1
                rows.append(row)
                lbs.append(0.0)
                ubs.append(0.0)
    cons = LinearConstraint(np.array(rows), lbs, ubs)
    integ = np.concatenate([np.ones(nvv), [0]])
    bnds = Bounds(np.zeros(nvv + 1), np.concatenate([np.full(nvv, float(cap)), [np.inf]]))
    res = milp(np.concatenate([np.zeros(nvv), [1.0]]), constraints=cons, integrality=integ, bounds=bnds,
               options={'time_limit': 30.0, 'mip_rel_gap': 1e-6})
    if res.x is None:
        return None
    y = np.round(res.x[:nvv]).astype(int)
    tstar = max(BETA.T @ y)
    if secondary:
        rows2 = rows + [np.concatenate([BETA[:, g], [0.0]]) for g in range(3)]
        lbs2 = lbs + [-np.inf] * 3
        ubs2 = ubs + [tstar + 1e-6] * 3
        res2 = milp(np.concatenate([np.ones(nvv), [0.0]]), constraints=LinearConstraint(np.array(rows2), lbs2, ubs2),
                    integrality=integ, bounds=bnds, options={'time_limit': 30.0, 'mip_rel_gap': 1e-6})
        if res2.x is not None:
            y = np.round(res2.x[:nvv]).astype(int)
    return y


def energies(cs, y):
    pref = (2.0 * cs['c']['sigma'] / 3.0) ** 2
    sh = np.array([(8.0 * DF0 if f else 2.0 * DS1) * pref for r, f in CONT])
    return {s: cs['E'][s] + float(np.sum(y * sh * TT[:, SECS.index(s)])) for s in SECS}, sh


def label(y):
    return " + ".join(f"{v}x{rname(*CONT[i])}" for i, v in enumerate(y) if v)


# ---------------------------------------------------------------- M = 3: the draft's robust content, re-solved
t1 = time.time()
res3 = []
for cs in cases:
    y = solve_ip(cs, 3.0)
    y2 = solve_ip(cs, 3.0, secondary=True)
    res3.append((y, y2))
print(f"\nM = 3 |V1| integer programs ({time.time() - t1:.0f} s)")
feas = [r for r in res3 if r[0] is not None]
check("I1 every case is feasible at M = 3 (cap 20 copies)", len(feas) == 248, f"{len(feas)}/248")
hist, hist2, nsc, nsc2, wb = {}, {}, [], [], []
fermset = {}
margins = []
for cs, (y, y2) in zip(cases, res3):
    if y is None:
        continue
    k = label(y)
    hist[k] = hist.get(k, 0) + 1
    k2 = label(y2)
    hist2[k2] = hist2.get(k2, 0) + 1
    nsc.append(int(sum(v for i, v in enumerate(y) if not CONT[i][1])))
    nsc2.append(int(sum(v for i, v in enumerate(y2) if not CONT[i][1])))
    wb.append(max(BETA.T @ y))
    fs = tuple(sorted(rname(*CONT[i]) for i, v in enumerate(y) if v and CONT[i][1]))
    fermset[fs] = fermset.get(fs, 0) + 1
    Ey, _ = energies(cs, y)
    margins.append((min(Ey[s] for s in OTH) - Ey[BII]) / cs['V1'])
print(f"   distinct optimal contents (minimax beta only): {len(hist)}; fermion parts: "
      f"{dict(sorted(fermset.items(), key=lambda kv: -kv[1]))}")
print(f"   scalars in the content: {min(nsc)}-{max(nsc)} (minimax objective); {min(nsc2)}-{max(nsc2)} with the secondary "
      "objective (fewest multiplets at the optimal worst beta)")
print(f"   worst-factor level-0 beta: {min(wb):.2f}-{max(wb):.2f}; verified margins {min(margins):+.3f} to {max(margins):+.3f} |V1|")
print("   most frequent contents with the secondary objective:")
for k, v in sorted(hist2.items(), key=lambda kv: -kv[1])[:8]:
    print(f"      {v:4d}  {k}")

# ---------------------------------------------------------------- robustness of the M = 3 windows
print("\nrobustness of the M = 3 content (held fixed) against NGE's own uncertainty:")
out_ctl = sum(1 for cs in cases if cs['ctl'] > 1)
u2 = {1.0: [], 2.0: []}
u1 = []
for cs, (y, y2) in zip(cases, res3):
    if y is None:
        continue
    Ey, _ = energies(cs, y2)
    V1 = cs['V1']
    for F in (1.0, 2.0):
        Eb = {s: Ey[s] + (F * abs(cs['vev'][s]) if s == BII else -F * abs(cs['vev'][s])) for s in SECS}
        u2[F].append((min(Eb[s] for s in OTH) - Eb[BII]) / V1)
    # U1 (NGE nge_resummed.resummed, orientation +1): flat + resummed condensate, c2 re-tuned to keep B-I-I's vacuum
    xB = cs['vev'][BII] / V1
    EU = {}
    for s in SECS:
        r = cs['rank'][s]
        flat = cs['E'][s] - (-(V1) * r * r) - cs['vev'][s]
        if r == 0:
            EU[s] = flat
            continue
        x = cs['vev'][s] / (r * r * V1) - xB
        g = (1 - x / 2.0) ** 2 if x < 2 else 0.0
        EU[s] = flat - r * r * V1 * g
    EU[BII] = cs['E'][BII] + V1 - cs['vev'][BII] - V1
    pref = (2.0 * cs['c']['sigma'] / 3.0) ** 2
    sh = np.array([(8.0 * DF0 if f else 2.0 * DS1) * pref for r, f in CONT])
    EU = {s: EU[s] + float(np.sum(y2 * sh * TT[:, SECS.index(s)])) for s in SECS}
    u1.append((min(EU[s] for s in OTH) - EU[BII]) / V1)
u2a, u2b, u1a = np.array(u2[1.0]), np.array(u2[2.0]), np.array(u1)
print(f"   NGE PLAN sec. 3 control flag: {out_ctl} of 248 cases have vev-dependent one-loop terms above |V1| "
      "(OUT-OF-CONTROL: 'not counted as a window')")
print(f"   U2 reversed (+-100 %): B-I-I still the minimum in {(u2a > 0).sum()} of {len(u2a)} (margins {u2a.min():+.2f} to "
      f"{u2a.max():+.2f}); (+-200 %): {(u2b > 0).sum()} of {len(u2b)} (margins {u2b.min():+.2f} to {u2b.max():+.2f})")
print(f"   U1 resummed radial model: B-I-I the minimum in {(u1a > 0).sum()} of {len(u1a)} (margins {u1a.min():+.2f} to "
      f"{u1a.max():+.2f})")
inctl = [i for i, cs in enumerate(cases) if cs['ctl'] <= 1]
print(f"   cases in control (ctl <= 1): {len(inctl)}; of these, U2 +-200 % survivors: "
      f"{sum(1 for i in inctl if u2b[i] > 0)}")
sig = np.array([cs['c']['sigma'] for cs in cases])
print(f"   sigma of the in-control cases: {sorted(set(np.round(sig[inctl], 3)))}")

# ---------------------------------------------------------------- LR-symmetric content (the record keeps LR parity)
t1 = time.time()
lr = [solve_ip(cs, 3.0, lr=True) for cs in cases]
ok = [y for y in lr if y is not None]
wlr = [max(BETA.T @ y) for y in ok]
print(f"\nLR-symmetric content at M = 3 ({time.time() - t1:.0f} s): feasible in {len(ok)} of 248; worst beta "
      f"{min(wlr) if wlr else float('nan'):.2f}-{max(wlr) if wlr else float('nan'):.2f}")
if ok:
    hl = {}
    for y in ok:
        hl[label(y)] = hl.get(label(y), 0) + 1
    for k, v in sorted(hl.items(), key=lambda kv: -kv[1])[:4]:
        print(f"      {v:4d}  {k}")


# ---------------------------------------------------------------- running over the KK tower (B-I-I)
def dirac_mult(n, tw):
    dim = 2 * (n + 1) * (n + 2)
    c3 = lambda k: (0, 1, -1)[k % 3]
    tr = (n + 2) * c3(n + 1) + (n + 1) * c3(n + 2)
    return (dim - tr) // 3 if tw else (dim + 2 * tr) // 3


def thresholds(y, a_scalar=1.0, gauge=False, nmax=40):
    """list of (mass in 1/R, (b3, bL, bR)) for the content y in B-I-I (and optionally the 7D PS gauge fields)."""
    out = []
    for i, v in enumerate(y):
        if not v:
            continue
        (lab, tl, tr), f = CONT[i]
        Iu, It = su3_index_classes(lab)
        nun, ntw = n_classes(lab)
        if f:
            for n in range(nmax):
                mu_, mt = dirac_mult(n, False), dirac_mult(n, True)
                b3 = (4 / 3) * v * (tl + 1) * (tr + 1) * (Iu * mu_ + It * mt)
                bL = (4 / 3) * v * TSU2(tl) * (tr + 1) * (nun * mu_ + ntw * mt)
                bR = (4 / 3) * v * TSU2(tr) * (tl + 1) * (nun * mu_ + ntw * mt)
                out.append((n + 1.5, (b3, bL, bR)))
        else:
            for nu in range(1, nmax):
                du, dt = N.dS(nu, 0), N.dS(nu, 1)
                m = math.sqrt(nu * nu - 1 + a_scalar)
                b3 = (1 / 3) * v * (tl + 1) * (tr + 1) * (Iu * du + It * dt)
                bL = (1 / 3) * v * TSU2(tl) * (tr + 1) * (nun * du + ntw * dt)
                bR = (1 / 3) * v * TSU2(tr) * (tl + 1) * (nun * du + ntw * dt)
                out.append((m, (b3, bL, bR)))
    if gauge:
        # zero modes: SU(3) -11, SU(2)'s -22/3 (4D PS-SM gauge bosons below the KK scale), from mu = 1/R
        out.append((1.0, (-11.0, -22 / 3, -22 / 3)))
        # massive KK vectors (-21/6 T) at sqrt(nu^2 - 1), co-exact scalars (+1/6 T) at nu; SU(3) octet (T 3) untwisted,
        # leptoquarks (T 1 in total for 3 + 3bar) twisted; SU(2)_L, SU(2)_R adjoints (T 2) untwisted
        for nu in range(2, 40):
            out.append((math.sqrt(nu * nu - 1), (-3.5 * (3 * N.dS(nu, 0) + 1 * N.dS(nu, 1)), -3.5 * 2 * N.dS(nu, 0),
                                                 -3.5 * 2 * N.dS(nu, 0))))
            out.append((float(nu), ((1 / 6) * (3 * N.dC(nu, 0) + N.dC(nu, 1)), (1 / 6) * 2 * N.dC(nu, 0),
                                    (1 / 6) * 2 * N.dC(nu, 0))))
    return sorted(out)


def pole(y, ainv, gauge=False):
    th = thresholds(y, gauge=gauge)
    res = []
    for g in range(3):
        inv, lnmu, b = ainv[g], math.log(1.0), 0.0
        mu_p = math.inf
        for m, bs in th:
            lnm = math.log(max(m, 1.0))
            new = inv - b / (2 * math.pi) * (lnm - lnmu)
            if new <= 0:
                mu_p = math.exp(lnmu + inv * 2 * math.pi / b)
                break
            inv, lnmu = new, lnm
            b += bs[g]
        else:
            if b > 0:
                mu_p = math.exp(lnmu + inv * 2 * math.pi / b)
        res.append(mu_p)
    return res


print("\none-loop poles over the KK tower in B-I-I (threshold running from 1/R; the draft used the first level only):")
pl, plg, pd = [], [], []
for cs, (y, y2) in zip(cases, res3):
    if y is None:
        continue
    ainv = [4 * math.pi / cs['c']['g4'] ** 2, 4 * math.pi / cs['c']['gR'] ** 2, 4 * math.pi / cs['c']['gR'] ** 2]
    pl.append(min(pole(y2, ainv)))
    plg.append(min(pole(y2, ainv, gauge=True)))
    bG = BETA.T @ y2
    pd.append(min(1.5 * math.exp(min(2 * math.pi * a / b, 700)) if b > 0 else math.inf for a, b in zip(ainv, bG)))
pl, plg, pd = np.array(pl), np.array(plg), np.array(pd)
print(f"   draft's formula (first level only, (1.5/R) exp(2 pi/(alpha t))): {pd.min():.0f}-{pd.max():.0f} /R")
print(f"   tower, matter only: earliest pole {pl.min():.2f}-{pl.max():.2f} /R (median {np.median(pl):.2f})")
print(f"   tower, with the 7D PS gauge fields' KK modes and the 4D gauge zero modes: {plg.min():.2f}-{plg.max():.2f} /R "
      f"(median {np.median(plg):.2f})")
y1 = np.zeros(len(CONT), int)
y1[i36] = 1
cs0 = cases[0]
ainv0 = [4 * math.pi / cs0['c']['g4'] ** 2, 4 * math.pi / cs0['c']['gR'] ** 2, 4 * math.pi / cs0['c']['gR'] ** 2]
print(f"   one (36,1,2) alone at the first carrier (g4 {cs0['c']['g4']:.4f}, gR {cs0['c']['gR']:.4f}): poles (SU(3), SU(2)_L, "
      f"SU(2)_R) {np.round(pole(y1, ainv0), 2)} /R (matter only), {np.round(pole(y1, ainv0, gauge=True), 2)} /R (with gauge)")
th = thresholds(y1)
cum, run = [], 0.0
for m, bs in th[:6]:
    run += bs[0]
    cum.append((round(m, 2), round(run, 1)))
print(f"   its cumulative SU(3) b by threshold (mass /R, b): {cum}")
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
