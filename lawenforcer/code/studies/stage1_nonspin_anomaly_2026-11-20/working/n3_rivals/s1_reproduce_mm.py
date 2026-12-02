"""s1_reproduce_mm.py - Test NSA / N3, step 1 (20 Nov 2026). Run: py -3.11 s1_reproduce_mm.py > s1_output.txt

What it does. Own enumeration (nsa_lib.py; MM's Part C code not read) of all multisets of irreducibles of
G_PS = (SU(4) x SU(2) x SU(2))/<(-1,-1,-1)> with total dimension <= 32 that are
  allowed (quadrality + 2jL + 2jR even), chiral in the sense of MM Part C as refereed (DISPOSITIONS_MM, MAJOR 1 and
  MINOR: "no mass term" = no real irreducible, no irreducible together with its conjugate, a pseudoreal one at most
  once), SU(4)^3-anomaly-free, and Witten-anomaly-free for each SU(2) factor.
Then it parses ../../../minimal_matter_2026-11-17/working/mm_test_output.txt and compares the two lists as sets.

PRE-REGISTERED EXPECTATION (written before the first run)
  E1  18 multisets: 2 at dimension 16 (the 16 and its conjugate), 16 at dimension 32, none elsewhere; identical as a
      set to MM's list. 26 candidate irreducibles (allowed, not real), none pseudoreal.
  E2  SU(4) anomalies reproduce MM's table: 4: 1, 10: 8, 20: 7, 20'': 35, 6, 15, 20': 0.
  E3  (hand) every irreducible in MM's 18 sets has odd quadrality, so c = -1 on all of them: the c = -1 requirement
      alone removes NONE of MM's sets. (This contradicts prediction P3 of PROTOCOL_NSA, first clause.)
If E1 fails the work stops here.
"""
import pathlib, re
from collections import Counter
import nsa_lib as L

DMAX = 32
HERE = pathlib.Path(__file__).resolve().parent
MM = HERE.parents[2] / 'minimal_matter_2026-11-17' / 'working' / 'mm_test_output.txt'

print("SU(4) irreducibles of dimension <= 32: name, Dynkin, dim, anomaly, quadrality")
for d in sorted(L.su4_irreps(DMAX), key=lambda e: (L.su4_dim(e), L.su4_anom(e))):
    print(f"   {L.su4_name(d):7s} {d} {L.su4_dim(d):3d} {L.su4_anom(d):4d} {L.quad(d)}")

irr = L.all_irreps(DMAX)
selfc = [r for r in irr if L.selfconj(r)]
# reality of an allowed self-conjugate irreducible: SU(4) self-conjugate irreducibles are real (SU(4) = Spin(6);
# QUOTED standard fact), the SU(2) x SU(2) part has sign (-1)^(m+n); allowed and a = c force m + n even.
pseudo = [r for r in selfc if (r[1] + r[2]) % 2 == 1]
cand = [r for r in irr if not L.selfconj(r)]
print(f"\nallowed irreducibles of dimension <= {DMAX}: {len(irr)}; self-conjugate: {len(selfc)}, of which pseudoreal: "
      f"{len(pseudo)}; candidates (allowed, not real): {len(cand)}")
res = [x for x in L.search(cand, DMAX) if x[2] & L.mask(L.NB_MM) == 0]
res.sort(key=lambda x: (x[1], L.show(x[0])))
print(f"\nown enumeration: {len(res)} chiral anomaly-free multisets of total dimension <= {DMAX}")
print("   per dimension:", dict(sorted(Counter(x[1] for x in res).items())))
for multi, d, bits in res:
    cs = {L.c_sign(r) for r, k in multi}
    print(f"   dim {d}: {L.show(multi):45s} c on the irreducibles: {sorted(cs)}")


def canon_own(multi):
    return (frozenset((L.label(r), k) for r, k in multi))


def parse(line):
    m = re.match(r"\s*dim\s+(\d+):\s+(.*)$", line)
    if not m:
        return None
    terms = []
    for t in m.group(2).split(" + "):
        t = t.strip()
        mm = re.match(r"(?:(\d+)\s+)?(\(.*\))$", t)
        terms.append((mm.group(2), int(mm.group(1) or 1)))
    return int(m.group(1)), frozenset(terms)


theirs = [p for p in (parse(l) for l in MM.read_text().splitlines()) if p]
mine = [(d, canon_own(multi)) for multi, d, bits in res]
print(f"\nMM output file: {len(theirs)} multisets parsed")
print("   same as sets:", set(theirs) == set(mine), "; no duplicates:", len(set(mine)) == len(mine))
print("   only in MM:", sorted(map(str, set(theirs) - set(mine))))
print("   only here:", sorted(map(str, set(mine) - set(theirs))))
allc = all(L.c_sign(r) == -1 for multi, d, bits in res for r, k in multi)
print(f"\nE1 holds: {set(theirs) == set(mine) and len(res) == 18 and len(cand) == 26 and not pseudo}")
print(f"E3 (c = -1 on every irreducible of every one of the {len(res)} sets): {allc}")
