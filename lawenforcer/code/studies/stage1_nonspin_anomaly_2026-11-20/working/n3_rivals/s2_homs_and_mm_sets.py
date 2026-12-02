"""s2_homs_and_mm_sets.py - Test NSA / N3, steps 2 and 3 (20 Nov 2026). Run: py -3.11 s2_homs_and_mm_sets.py > s2_output.txt

What it does.
 (a) Lists every homomorphism SU(2) -> SU(4) x SU(2) x SU(2) up to conjugacy (a partition of 4 for the SU(4) factor,
     identity or trivial on each SU(2) factor: 5 x 2 x 2 = 20), the image of -1, and whether its image in G_PS is c.
 (b) Known cases for the criterion: a single isospin-3/2 multiplet is anomalous (new), a single isospin-1/2 is
     anomalous (old), 7/2 and 5/2 + 1/2 are not (as read in Wang-Wen-Witten sec. 2.3-2.5 on the ar5iv page).
 (c) Decomposes the 16 = (4,2,1) + (4b,1,2) along each homomorphism and evaluates the old and new parities.
 (d) Evaluates every mod-2 condition on each of MM's 18 sets (dimension <= 32).

PRE-REGISTERED EXPECTATION (written before the first run; hand arguments)
  H1  Exactly 4 of the 20 classes have phi(-1) = c: A1 = ((4),1,1), A2 = ((2,2),1,1), B1 = ((3,1),2,2),
      B2 = ((1,1,1,1),2,2).
  H2  The 16 passes the new and the old condition along all four (hand: A1 gives 4 x j=3/2; A2 gives 8 x 1/2;
      B1 gives 2 x 3/2 + 6 x 1/2; B2 gives 8 x 1/2), and along all 20 for the old condition.
  H3  On every irreducible with c = -1 the conditions along A1, A2 and B2 hold identically (A1, A2: each isotype
      occurs m*n times and m*n is even; B2: dim R times and dim R is even). So only B1 can remove anything.
  H4  (hand, two cases only) (4,4,1) + (4b,1,4) and (4,4,1) + 2 (4b,1,2) pass along B1. Guess, low confidence: the
      new condition removes none of MM's sixteen dimension-32 sets.
"""
from collections import Counter
import nsa_lib as L

print("(a) homomorphisms SU(2) -> SU(4) x SU(2) x SU(2), up to conjugacy: (partition of 4; e_L; e_R)")
for h in L.HOMS:
    print(f"   {str(h):22s} image of -1: {str(L.hom_minus_one(h)):14s} class in G_PS: {L.hom_class(h)}")
print(f"   with phi(-1) = c: {L.C_HOMS}")

print("\n(b) criterion on single multiplets: 2j, new bit, old bit")
for t in range(1, 26, 2):
    print(f"   j = {t}/2: new {L.new_bit(t)} old {L.old_bit(t)}")
assert L.new_bit(3) == 1 and L.old_bit(1) == 1 and L.new_bit(7) == 0 and L.old_bit(7) == 0
assert (L.old_bit(5) + L.old_bit(1)) % 2 == 0 and L.new_bit(11) == 1

S16 = (((1, 0, 0), 2, 1), ((0, 0, 1), 1, 2))


def content(multi, h):
    tot = Counter()
    for r, k in multi:
        for t, n in L.isospins(r, h).items():
            tot[t] += k * n
    return tot


def fmt(cnt):
    return " + ".join(f"{n} x [{t}/2]" if t % 2 else f"{n} x [{t // 2}]" for t, n in sorted(cnt.items()))


print("\n(c) the 16 along each homomorphism: isospin content, new parity, old parity")
m16 = tuple((r, 1) for r in S16)
ok16 = True
for h in L.HOMS:
    cnt = content(m16, h)
    new = sum(n * L.new_bit(t) for t, n in cnt.items()) % 2
    old = sum(n * L.old_bit(t) for t, n in cnt.items()) % 2
    cl = L.hom_class(h)
    print(f"   {str(h):22s} [{cl:5s}] {fmt(cnt):40s} new {new if cl == 'c' else '-'} old {old}")
    if old or (cl == 'c' and new):
        ok16 = False
print(f"   the 16 passes every condition: {ok16}")

print("\n(d) H3: conditions along the c-homomorphisms on single irreducibles with c = -1, dimension <= 96")
irr = [r for r in L.all_irreps(96) if L.c_sign(r) == -1]
for h in L.C_HOMS:
    nn = sum(L.new_parity(r, h) for r in irr)
    oo = sum(L.old_parity(r, h) for r in irr)
    print(f"   {str(h):22s} irreducibles: {len(irr)}; with odd new parity: {nn}; with odd old parity: {oo}")
print("   irreducibles (dim <= 48) with odd new parity along some c-homomorphism:")
for r in irr:
    if L.dim(r) <= 48:
        bad = [str(h) for h in L.C_HOMS if L.new_parity(r, h)]
        if bad:
            print(f"      {L.label(r):12s} dim {L.dim(r):3d}: {', '.join(bad)}   content along B1: "
                  f"{fmt(L.isospins(r, ((3, 1), 2, 2)))}")

print("\n(e) MM's sets (dimension <= 32): failing conditions among", L.COND_NAMES[2:])
cand = [r for r in L.all_irreps(32) if not L.selfconj(r)]
res = [x for x in L.search(cand, 32) if x[2] & L.mask(L.NB_MM) == 0]
res.sort(key=lambda x: (x[1], L.show(x[0])))
for multi, d, bits in res:
    f = L.failing(bits, 2, L.NB_ALL)
    b1 = fmt(content(multi, ((3, 1), 2, 2)))
    print(f"   dim {d}: {L.show(multi):38s} fails: {f if f else 'nothing'};  along B1: {b1}")
n_new = sum(1 for x in res if x[2] & L.mask(L.NB_NEW))
n_all = sum(1 for x in res if x[2] & L.mask(L.NB_ALL))
print(f"   removed by the new condition: {n_new} of {len(res)}; removed by any listed condition: {n_all} of {len(res)}")
