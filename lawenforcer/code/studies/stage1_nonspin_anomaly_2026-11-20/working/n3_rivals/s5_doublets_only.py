"""s5_doublets_only.py - Test NSA / N3, side reading (20 Nov 2026). Run: py -3.11 s5_doublets_only.py > s5_output.txt

MM's "every spin" clause is about the SU(2)_L and SU(2)_R ISOSPIN of spin-1/2 Weyl fermions ((4,4,1) is an
isospin-3/2 quadruplet, not a spacetime spin-3/2 field). The default scan (s3) keeps every isospin. This script gives
the other cheap reading: only SU(2) singlets and doublets (m, n <= 2), every SU(4) irreducible, c = -1, same
conditions as level L1 of s3, total dimension <= 160.

PRE-REGISTERED EXPECTATION (written before the first run; hand argument)
  With 4 and 4b only, chirality and SU(4)^3 = 0 force k copies of the 16 or of its conjugate. The first other set is
  (20,2,1) + (20b,1,2) (A = 14 - 14) at dimension 80, with its analogue for 20'' and conjugates. So: below 80 only
  multiples of the 16; first rivals at 80.
"""
from collections import Counter
import nsa_lib as L

DMAX = 160
irr = [r for r in L.all_irreps(DMAX) if L.c_sign(r) == -1 and r[1] <= 2 and r[2] <= 2]
res = [x for x in L.search(irr, DMAX) if x[2] & L.mask(L.NB_NEW) == 0]
S = [(((1, 0, 0), 2, 1), ((0, 0, 1), 1, 2)), (((1, 0, 0), 1, 2), ((0, 0, 1), 2, 1))]


def family(multi):
    md = dict(multi)
    return any(set(md) == set(s) and md[s[0]] == md[s[1]] for s in S)


print(f"irreducibles (c = -1, m, n <= 2, dim <= {DMAX}): {len(irr)}: {[L.label(r) for r in irr]}")
per = Counter(x[1] for x in res)
fam = Counter(x[1] for x in res if family(x[0]))
print("dim: sets / of which multiples of the 16 or its conjugate")
for d in sorted(per):
    print(f"   {d:4d}: {per[d]:6d} / {fam[d]}")
first = min(x[1] for x in res if not family(x[0]))
print(f"first dimension with a set that is not a multiple of the 16: {first}")
for multi, d, bits in sorted(res, key=lambda x: (x[1], L.show(x[0]))):
    if d == first and not family(multi):
        print(f"   dim {d}: {L.show(multi)}")
