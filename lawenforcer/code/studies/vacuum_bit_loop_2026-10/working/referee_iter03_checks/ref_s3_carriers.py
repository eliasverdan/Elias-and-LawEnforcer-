"""Referee check (iteration 3): S3-d and S3-b at NGE's carriers, with the referee's own twist counts (characters,
ref_ktypes_char.py) and the referee's own Delta_F (heat-kernel images, ref_spinor_heat.py). NGE's base sector table
(nge_sectors.sector_table, the record's machinery) is reused unchanged; everything added on top is recomputed here.

Additions (sector-dependent parts only; untwisted parts are sector-independent):
  bulk boson, complex component twisted: 2 * Delta_S(a) * (2 sigma/3)^2 per component, times the orientation sign
     (as S3-d: orient * extra, NGE's flip multiplies the whole one loop);
  bulk 7D Dirac fermion, per twisted complex internal component: 8 * Delta_F(a) * (2 sigma/3)^2 (standard orientation).
"""
import os
import sys
import time
import json

HERE = os.path.dirname(os.path.abspath(__file__))
NGE = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'ng_v5_sector_energetics_2026-10-15', 'working'))
sys.path.insert(0, NGE)
sys.path.insert(0, HERE)
import nge_common as N          # noqa: E402
import nge_sectors as S         # noqa: E402
import ref_ktypes_char as K     # noqa: E402  (prints its own report on import; harmless)

print("\n" + "=" * 100 + "\nref_s3_carriers\n" + "=" * 100)
SECS = N.SECTORS
BII = ('B', 'I', 'I')
# the referee's Delta_F (ref_spinor_heat_output.txt) and NGE's Delta_S
DF = {0.0: -0.002711403687217, 0.25: -0.002485928767937, 1.0: -0.001939034820545, 4.0: -0.0008126977030812,
      16.0: -6.080322255562e-5}
DS = {a: N.Ecached('S', 1, a) - N.Ecached('S', 0, a) for a in DF}
print("Delta_S(a) (NGE):", {a: round(v, 9) for a, v in DS.items()})

t0 = time.time()
CARR = {src: [c for c in S.load_carriers(src) if c['sigma'] >= S.SIGMA_HI] for src in ('tsn', 'tst_z2', 'tst_z1')}
print("carriers with sigma >= sigma_hi:", {k: len(v) for k, v in CARR.items()})
TABS = {}       # (src, orient) -> list of (sigma, V1, E dict)
for src, cs in CARR.items():
    for orient in (+1, -1):
        rows = []
        for c in cs:
            for kL in (1.0, 2.0):
                for bid in (False, True):
                    tab = S.sector_table(c['sigma'], c['rho'], c['gR'], c['g4'], orient=orient, kappaL=kL, tip='T1',
                                         bidoublet=bid, xl='portal')
                    rows.append((c['sigma'], c['rho'] / c['gR'] ** 2, {s: tab[s]['E'] for s in SECS}, c, kL, bid))
        TABS[(src, orient)] = rows
print(f"tables built in {time.time() - t0:.0f} s")


def scan(src_list, orient, content_fn, label):
    """content_fn(sigma) -> {sector: added energy (M_eff^4)}; returns summary over cases."""
    n, nb, mins, smin = 0, 0, {}, None
    for src in src_list:
        for sig, V1, E, c, kL, bid in TABS[(src, orient)]:
            add = content_fn(sig)
            Es = {s: E[s] + add[s] for s in SECS}
            best = min(SECS, key=lambda s: Es[s])
            n += 1
            nb += best == BII
            mins[N.sname(best)] = mins.get(N.sname(best), 0) + 1
            m = (Es[BII] - min(Es[s] for s in SECS if s != BII)) / V1
            smin = m if smin is None else min(smin, m)
    print(f"   {label:62s} cases {n:4d}  B-I-I min {nb:4d}  min sectors {dict(sorted(mins.items(), key=lambda kv: -kv[1]))}"
          f"  B-I-I smallest margin {smin:+.3f} |V1|")
    return nb, n


def boson(reps, a, orient):
    Tt = {s: sum(K.T(r, s) for r in reps) for s in SECS}
    return lambda sig: {s: orient * 2.0 * DS[a] * (2 * sig / 3) ** 2 * Tt[s] for s in SECS}


def fermion(reps, a, n=1.0, weights=None):
    if weights is None:
        weights = [1.0] * len(reps)
    Tt = {s: sum(w * K.T(r, s) for w, r in zip(weights, reps)) for s in SECS}
    return lambda sig: {s: n * 8.0 * DF[a] * (2 * sig / 3) ** 2 * Tt[s] for s in SECS}


R10B = ((0, 0, 2), 2, 0)
R10 = ((2, 0, 0), 0, 2)
R6 = ((0, 1, 0), 0, 0)
P = ['tsn', 'tst_z2']
print("\n---- S3-d reproduction: one bulk (10bar,3,1), 62 carriers x kappa_L {1,2} x bidoublet {off,on}")
for orient in (-1, +1):
    for a in (0.0, 0.25, 1.0, 4.0, 16.0):
        scan(P, orient, boson([R10B], a, orient), f"orient {orient:+d}, (10bar,3,1), a10 = {a:g}")
print("\n---- S3-d control: the LR-complete pair (10,1,3) + (10bar,3,1), and DN 3.4's trio + (6,1,1)")
for orient in (-1, +1):
    for a in (0.0, 0.25, 1.0, 4.0, 16.0):
        scan(P, orient, boson([R10, R10B], a, orient), f"orient {orient:+d}, (10,1,3)+(10bar,3,1), a = {a:g}")
for orient in (-1, +1):
    for a in (0.0, 0.25, 1.0, 4.0, 16.0):
        scan(P, orient, boson([R10, R10B, R6], a, orient), f"orient {orient:+d}, + (6,1,1), a = {a:g}")
print("   (with TST z_tail = 1 carriers too, orient -1, pair, a = 0):")
scan(['tsn', 'tst_z2', 'tst_z1'], -1, boson([R10, R10B], 0.0, -1), "orient -1, pair, a = 0, all 66 carriers")

print("\n---- S3-b: one massless 7D Dirac multiplet of each B-unique K-type (standard orientation)")
uniq = [r for r in K.reps if all(K.T(r, BII) > K.T(r, s) for s in SECS if s != BII)]
res = {}
for r in uniq:
    nb, n = scan(P, +1, fermion([r], 0.0), f"{K.rn(r)}, n = 1, a = 0")
    res[K.rn(r)] = nb


def nmin(reps, a, src_list=P, weights=None):
    ns = []
    Tt = {s: sum((w if weights else 1.0) * K.T(r, s) for w, r in zip(weights or [1.0] * len(reps), reps)) for s in SECS}
    for src in src_list:
        for sig, V1, E, c, kL, bid in TABS[(src, +1)]:
            k = 8.0 * abs(DF[a]) * (2 * sig / 3) ** 2
            vals = [(E[BII] - E[s]) / (k * (Tt[BII] - Tt[s])) for s in SECS if s != BII]
            ns.append(max(max(vals), 0.0))
    return min(ns), sorted(ns)[len(ns) // 2], max(ns)


print("\n   n_min (min, median, max over the 248 cases):")
for r in uniq[:1] + [x for x in uniq if K.rn(x) in ('(36,3,4)', '(36,3,6)', '(36,4,3)')]:
    for a in (0.0, 16.0):
        lo, md, hi = nmin([r], a)
        print(f"      {K.rn(r):18s} a = {a:5.1f}: {lo:.4g}  {md:.4g}  {hi:.4g}")
hi0 = [nmin([r], 0.0)[2] for r in uniq]
hi16 = [nmin([r], 16.0)[2] for r in uniq]
print(f"   worst-case n_min over the 16 K-types: a = 0: {min(hi0):.3g} - {max(hi0):.3g};  a = 16: {min(hi16):.3g} - {max(hi16):.3g}")
print("   with TST z_tail = 1 included (66 carriers), (36,3,4) at a = 0:", nmin([((2, 0, 1), 2, 3)], 0.0,
      ['tsn', 'tst_z2', 'tst_z1']))

print("\n---- S3-b with LR parity: one massless multiplet of a B-unique K-type AND its parity image")
for r in [x for x in uniq if K.rn(x) in ('(36,3,4)', '(36,3,6)')]:
    p = (K.CONJ[r[0]], r[2], r[1])
    scan(P, +1, fermion([r, p], 0.0), f"{K.rn(r)} + {K.rn(p)}, n = 1 each, a = 0")
    print("      n_min (min, median, max):", nmin([r, p], 0.0))

print("\n---- the natural H8 content (first q's rungs, levels 0-2, parity pair), massless")
for n in (1, 3, 10, 100):
    scan(P, +1, fermion(K.towerL + K.towerR, 0.0, n=n), f"natural H8 content, n = {n}")
print("\n---- the Dirac-index K-types of the 16")
I16r = [r for _, r in K.I16]
I16s = [s for s, _ in K.I16]
scan(P, +1, fermion(I16r, 0.0), "all 20 (unsigned), n = 1")
plus = [r for s, r in K.I16 if s > 0]
for n in (1, 3, 10):
    scan(P, +1, fermion(plus, 0.0, n=n), f"the 12 positive-index K-types only, n = {n}")

print("\n---- by hand: the closest carrier (TSN k = 3, sigma = 2.142), kappa_L = 1, T1, no bidoublet, standard")
c3 = [c for c in CARR['tsn'] if abs(c['sigma'] - 2.142) < 0.01][0]
tab = S.sector_table(c3['sigma'], c3['rho'], c3['gR'], c3['g4'], orient=+1, kappaL=1.0, tip='T1', bidoublet=False,
                     xl='portal')
V1 = c3['rho'] / c3['gR'] ** 2
r36 = ((2, 0, 1), 2, 5)
k = 8.0 * DF[0.0] * (2 * c3['sigma'] / 3) ** 2
print(f"   sigma {c3['sigma']:.4f}, rho {c3['rho']:.4f}, |V1| = {V1:.4f} M_eff^4; per twisted component of a 7D Dirac"
      f" fermion: 8 Delta_F (2 sigma/3)^2 = {k:.6f} M_eff^4 = {k / V1:.5f} |V1|")
rows = []
for s in SECS:
    Eb = tab[s]['E'] / V1
    Ef = Eb + k * K.T(r36, s) / V1
    rows.append((Ef, s, Eb, K.T(r36, s)))
for Ef, s, Eb, t in sorted(rows):
    print(f"      {N.sname(s)}: base {Eb:+8.3f}   T(36,3,6) {t:4d}   with one (36,3,6): {Ef:+9.3f} |V1|")
