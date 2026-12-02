"""S3-d (vacuum-bit loop, iteration 3): a bulk (10bar,3,1) added to NGE's sector energetics, both orientations.

Post-hoc scoping computation, not pre-registered. It reuses the record's own machinery unchanged: NGE's nge_common.py
and nge_sectors.py (spectral_route_2026-09/notes/ng_v5_sector_energetics_2026-10-15/working/), whose controls pass 16/16.

Question (ITER_02 referee M6, seed S3-d). In NGE's flipped orientation (s_or = -1), B-w-I lies below B-I-I exactly
(NGE §0 item 2). A bulk (10bar,3,1) twists 27 of its 30 complex components in B-I-I but only 20 in B-w-I, so in the flip
it lowers B-I-I relative to B-w-I. Does it make B-I-I the global minimum of the 16 sectors at the record's carriers? And
what does it do in the standard orientation, the record's computed sign for bosons (NGE §1.3, C2(e))?

Content added on top of NGE's primary content (T1, X_L portal, kappa_L in {1, 2}, bidoublet off or massless): one bulk
(10bar,3,1), 60 real components, with a fixed bulk mass a10 = m^2 R^2 in {0, 0.25, 1, 4, 16} (not condensate-dependent;
its condensate-dependent masses are not computed). Its components carry w^(s(e_I + e_J) + fL_a + fL_b), I <= J, a <= b;
both s = +1 and s = -1 are counted and must agree.
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
NGE = os.path.normpath(os.path.join(HERE, '..', '..', 'ng_v5_sector_energetics_2026-10-15', 'working'))
sys.path.insert(0, NGE)
import nge_common as N          # noqa: E402
import nge_sectors as S         # noqa: E402

checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def tw10bar31(sector, s=+1):
    e = N.SU4[sector[0]]
    fL = N.SU2[sector[1]]
    n = 0
    for I in range(4):
        for J in range(I, 4):
            for a in range(2):
                for b in range(a, 2):
                    if (s * (e[I] + e[J]) + fL[a] + fL[b]) % 3 != 0:
                        n += 1
    return n                      # twisted complex components (of 30)


counts = {}
for sec in N.SECTORS:
    c1, c2 = tw10bar31(sec, +1), tw10bar31(sec, -1)
    counts[sec] = c1
    if c1 != c2:
        print("sign mismatch", N.sname(sec), c1, c2)
check("D1 the twisted count of the (10bar,3,1) does not depend on the sign convention",
      all(tw10bar31(s, +1) == tw10bar31(s, -1) for s in N.SECTORS))
check("D2 the referee's counts: 27 twisted in B-I-I, 20 in B-w-I",
      counts[('B', 'I', 'I')] == 27 and counts[('B', 'w', 'I')] == 20)
print("twisted complex components of the bulk (10bar,3,1) per sector:")
print("   " + "  ".join(f"{N.sname(s)}:{counts[s]}" for s in N.SECTORS))


def extra(sector, sig, a10):
    m2 = 2.0 * sig * a10 / 3.0                            # units M_eff^2 (NGE: a = 3 m2 / (2 sigma))
    ntw = 2 * counts[sector]
    return ntw * N.mode_energy('X', True, m2, sig) + (60 - ntw) * N.mode_energy('X', False, m2, sig)


# the pairwise formula in the flip (NGE §0 item 2) with the bulk field added, at sigma-independent a's (units R^-4)
dS = {a: N.Ecached('S', 1, a) - N.Ecached('S', 0, a) for a in (0.0, 0.25, 1.0, 4.0, 16.0)}
dV0 = (2 * N.Ecached('S', 1, 0.0) + N.Ecached('AY', 1, 0.0)) - (2 * N.Ecached('S', 0, 0.0) + N.Ecached('AY', 0, 0.0))
print("\nper-component twist coefficients (R^-4): Delta_V(0) = %.6f; Delta_S(a):" % dV0,
      ", ".join(f"a={a:g}: {v:.6f}" for a, v in dS.items()))
check("D3 NGE's coefficients reproduced: Delta_S(0) = 0.012995, Delta_V(0) = 0.024827",
      abs(dS[0.0] - 0.01299472) < 2e-7 and abs(dV0 - 0.02482746) < 2e-7)

t0 = time.time()
carriers = [c for src in ('tsn', 'tst_z2') for c in S.load_carriers(src) if c['sigma'] >= S.SIGMA_HI]
print(f"\ncarriers with sigma >= sigma_hi: {len(carriers)} (TSN and TST z_tail = 2)")
A10 = (0.0, 0.25, 1.0, 4.0, 16.0)
results = {}          # (orient, a10) -> list of (is_min, margin, best, dBw)
for c in carriers:
    sig, rho, gR, g4 = c['sigma'], c['rho'], c['gR'], c['g4']
    V1 = rho / gR ** 2
    for orient in (+1, -1):
        for kL in (1.0, 2.0):
            for bid in (False, True):
                tab = S.sector_table(sig, rho, gR, g4, orient=orient, kappaL=kL, tip='T1', bidoublet=bid, xl='portal')
                for a10 in A10:
                    Es = {s: tab[s]['E'] + orient * extra(s, sig, a10) for s in N.SECTORS}
                    best = min(N.SECTORS, key=lambda s: Es[s])
                    bii = ('B', 'I', 'I')
                    margin = (Es[bii] - min(Es[s] for s in N.SECTORS if s != bii)) / V1
                    dBw = (Es[bii] - Es[('B', 'w', 'I')]) / V1
                    results.setdefault((orient, a10), []).append((best == bii, margin, N.sname(best), dBw))
print(f"(computed in {time.time() - t0:.0f} s)")

print("\norientation  a10   cases  B-I-I minimum  smallest margin |V1|  min sectors (counts)   E(B-I-I)-E(B-w-I) range")
any_win = {+1: False, -1: False}
for (orient, a10), rows in sorted(results.items()):
    n = len(rows)
    nmin = sum(r[0] for r in rows)
    any_win[orient] |= nmin > 0
    mins = {}
    for r in rows:
        mins[r[2]] = mins.get(r[2], 0) + 1
    smin = min(r[1] for r in rows)
    dlo, dhi = min(r[3] for r in rows), max(r[3] for r in rows)
    print(f"   {orient:+d}       {a10:5.2f}  {n:4d}   {nmin:4d}           {smin:+9.3f}          "
          f"{', '.join(f'{k} {v}' for k, v in sorted(mins.items(), key=lambda kv: -kv[1]))}   [{dlo:+.3f}, {dhi:+.3f}]")
check("D4 standard orientation (the computed bosonic sign): the bulk (10bar,3,1) never makes B-I-I the minimum",
      not any_win[+1])
print(f"flipped orientation (bookkeeping, NGE §4): B-I-I the global minimum in some case: {any_win[-1]}")
print(f"\n{sum(checks)}/{len(checks)} checks passed")
