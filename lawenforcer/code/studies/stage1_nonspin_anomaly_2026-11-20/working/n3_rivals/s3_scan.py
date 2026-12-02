"""s3_scan.py - Test NSA / N3, step 4 (20 Nov 2026).
Run: py -3.11 s3_scan.py DMAX DNOC > s3_output_DMAX.txt     (DMAX: cut for the c = -1 scan; DNOC: cut for Part A)

Part A (no c requirement, total dimension <= DNOC): MM's scan continued upward, to see what the c = -1 requirement
        removes by itself.
Part B (every irreducible has c = -1, total dimension <= DMAX): levels
        L0  chiral (MM Part C notion as refereed), SU(4)^3 = 0, Witten for SU(2)_L and SU(2)_R      [MM's conditions]
        L1  L0 + new SU(2) anomaly along the four homomorphisms with phi(-1) = c                 [FIRST PASS, protocol]
        L2  L1 + old (Witten) anomaly along the same four homomorphisms
        L3  L2 + old anomaly along the sixteen other homomorphisms SU(2) -> SU(4) x SU(2) x SU(2)   [spin backgrounds]
        Survivors of L1 are classified: F (k copies of the 16, or of its conjugate), D16 (decomposable, contains the
        16 or its conjugate as a sub-multiset), D (decomposable otherwise: a proper sub-multiset is itself a
        survivor), P (primitive). "16 + vector-like" cannot occur: a vector-like pair is excluded by the notion of
        chiral used. Orbits are taken under conjugation and L <-> R exchange.

PRE-REGISTERED EXPECTATION (written before the first run of this script, AFTER seeing s1 and s2 output)
  S1  From the s2 table: the new parity along B1 = ((3,1),2,2) of a c = -1 irreducible looks equal to dim/8 mod 2,
      and the other three c-homomorphisms give nothing. If so, L1 = L0 + "total dimension divisible by 16".
      The script tests this identity on every c = -1 irreducible up to DMAX.
  S2  L2 and L3 remove nothing beyond L1 (s2: no odd old parity on any c = -1 irreducible along c-homomorphisms).
  S3  The uniqueness bound for the 16 does not move: the sixteen dimension-32 sets all survive (s2), so the 16
      stays unique below 32 only. If L0 has sets at dimension 40 or 56 (not known; MM found none at 24), L1 removes
      exactly those.
  S4  Part A: sets containing a c = +1 irreducible exist at or below 48 (guess; e.g. with the 10 of SU(4)); not known.
"""
import sys, time
from collections import Counter
import nsa_lib as L

DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 48
DNOC = int(sys.argv[2]) if len(sys.argv) > 2 else 48
t0 = time.time()
M0, M1, M2, M3 = (L.mask(n) for n in (L.NB_MM, L.NB_NEW, L.NB_OLDC, L.NB_ALL))

# ------------------------------------------------------------------------------------------------------ Part A
print(f"PART A. No c requirement, total dimension <= {DNOC}")
candA = [r for r in L.all_irreps(DNOC) if not L.selfconj(r)]
resA = [x for x in L.search(candA, DNOC) if x[2] & M0 == 0]
perA = Counter(x[1] for x in resA)
mixA = [x for x in resA if any(L.c_sign(r) == 1 for r, k in x[0])]
permix = Counter(x[1] for x in mixA)
print(f"   candidate irreducibles (allowed, not real): {len(candA)}, of which c = +1: "
      f"{sum(1 for r in candA if L.c_sign(r) == 1)}")
print("   dim: sets passing MM's conditions / of which contain a c = +1 irreducible")
for d in sorted(perA):
    print(f"   {d:4d}: {perA[d]:7d} / {permix[d]:7d}")
print(f"   total {len(resA)}; removed by c = -1 alone: {len(mixA)}")
mixA.sort(key=lambda x: (x[1], L.show(x[0])))
for multi, d, bits in mixA[:40]:
    print(f"      dim {d}: {L.show(multi)}")
if len(mixA) > 40:
    print(f"      ... ({len(mixA) - 40} more)")
print(f"   [time {time.time() - t0:.1f} s]")

# ------------------------------------------------------------------------------------------------------ Part B
print(f"\nPART B. Every irreducible has c = -1, total dimension <= {DMAX}")
irrB = [r for r in L.all_irreps(DMAX) if L.c_sign(r) == -1]
assert not any(L.selfconj(r) for r in irrB)
print(f"   irreducibles: {len(irrB)}; all dimensions divisible by 8: {all(L.dim(r) % 8 == 0 for r in irrB)}")
B1 = ((3, 1), 2, 2)
iB1 = 2 + L.C_HOMS.index(B1)
ident = all(((L.cond_bits(r) >> iB1) & 1) == (L.dim(r) // 8) % 2 for r in irrB)
others = all((L.cond_bits(r) >> i) & 1 == 0 for r in irrB for i in range(2, L.NB_ALL) if i != iB1)
print(f"   S1 identity (new parity along B1 = dim/8 mod 2 on every irreducible): {ident}")
print(f"   every other hom condition (new along A1, A2, B2; old along all 20) vanishes on every irreducible: {others}")
wl = Counter(((L.cond_bits(r) & 1), (L.cond_bits(r) >> 1) & 1) for r in irrB)
print(f"   (W_L, W_R) values on irreducibles: {dict(wl)}")

allB = L.search(irrB, DMAX)
print(f"   chiral multisets with SU(4)^3 = 0: {len(allB)}   [time {time.time() - t0:.1f} s]")
lev = {0: Counter(), 1: Counter(), 2: Counter(), 3: Counter()}
for multi, d, bits in allB:
    for i, m in enumerate((M0, M1, M2, M3)):
        if bits & m == 0:
            lev[i][d] += 1
S16 = (((1, 0, 0), 2, 1), ((0, 0, 1), 1, 2))
S16c = (((1, 0, 0), 1, 2), ((0, 0, 1), 2, 1))
surv = [x for x in allB if x[2] & M1 == 0]
key = {frozenset(x[0]) for x in surv}
irr_index = {r: i for i, r in enumerate(irrB)}
anom = {r: L.su4_anom(r[0]) * r[1] * r[2] for r in irrB}


def swap(rep):
    return (rep[0], rep[2], rep[1])


def orbit_key(multi):
    forms = []
    for f in (lambda r: r, L.conj, swap, lambda r: swap(L.conj(r))):
        forms.append(tuple(sorted((f(r), k) for r, k in multi)))
    return min(forms)


def classify(multi):
    md = dict(multi)
    reps = list(md)
    for S in (S16, S16c):
        if set(reps) == set(S) and md[S[0]] == md[S[1]]:
            return 'F'
    # proper nonempty sub-multisets that pass L1 (chirality is inherited)
    import itertools
    has16 = any(all(md.get(r, 0) >= 1 for r in S) for S in (S16, S16c))
    dec = False
    for ks in itertools.product(*[range(md[r] + 1) for r in reps]):
        if sum(ks) == 0 or all(k == md[r] for k, r in zip(ks, reps)):
            continue
        A = sum(k * anom[r] for k, r in zip(ks, reps))
        if A:
            continue
        b = 0
        for k, r in zip(ks, reps):
            if k % 2:
                b ^= L.cond_bits(r)
        if b & M1 == 0:
            dec = True
            break
    if dec and has16:
        return 'D16'
    if has16:
        return 'P16?'      # contains the 16 but the rest fails: cannot happen (conditions are additive); flagged
    return 'D' if dec else 'P'


cls = {}
for multi, d, bits in surv:
    cls[multi] = classify(multi)
print("\n   dim:      L0      L1      L2      L3 |  L1 by class: F  D16    D    P | L1 orbits, P orbits")
tot = Counter()
for d in sorted(set(lev[0]) | set(lev[1])):
    here = [x for x in surv if x[1] == d]
    cc = Counter(cls[x[0]] for x in here)
    orb = {orbit_key(x[0]) for x in here}
    porb = {orbit_key(x[0]) for x in here if cls[x[0]] == 'P'}
    print(f"   {d:4d}: {lev[0][d]:7d} {lev[1][d]:7d} {lev[2][d]:7d} {lev[3][d]:7d} |"
          f" {cc['F']:15d} {cc['D16']:4d} {cc['D']:4d} {cc['P']:4d} | {len(orb):6d} {len(porb):6d}"
          + ("   P16? present" if cc['P16?'] else ""))
print(f"   removed by L1 relative to L0: {sum(lev[0].values()) - sum(lev[1].values())};"
      f" by L2 relative to L1: {sum(lev[1].values()) - sum(lev[2].values())};"
      f" by L3 relative to L2: {sum(lev[2].values()) - sum(lev[3].values())}")

rem = sorted((x for x in allB if x[2] & M0 == 0 and x[2] & M1), key=lambda x: (x[1], L.show(x[0])))
print(f"\n   sets passing L0 and removed by L1 (first 30 of {len(rem)}; failing conditions):")
for multi, d, bits in rem[:30]:
    print(f"      dim {d}: {L.show(multi):50s} {L.failing(bits, 2, L.NB_NEW)}")

print("\n   L1 survivors, one per orbit (conjugation, L<->R), dimension <= 48: class, orbit size, content")
seen = {}
for multi, d, bits in sorted(surv, key=lambda x: (x[1], L.show(x[0]))):
    seen.setdefault(orbit_key(multi), []).append((multi, d))
for k, v in sorted(seen.items(), key=lambda kv: (kv[1][0][1], L.show(kv[1][0][0]))):
    multi, d = v[0]
    if d <= 48:
        print(f"      dim {d}: [{cls[multi]:3s}] x{len(v)}  {L.show(multi)}")
print("\n   primitive L1 survivors above dimension 48, one per orbit (first 60):")
n = 0
for k, v in sorted(seen.items(), key=lambda kv: (kv[1][0][1], L.show(kv[1][0][0]))):
    multi, d = v[0]
    if d > 48 and cls[multi] == 'P':
        n += 1
        if n <= 60:
            print(f"      dim {d}: x{len(v)}  {L.show(multi)}")
print(f"      total primitive orbits above 48: {n}")
print(f"   [time {time.time() - t0:.1f} s]")
