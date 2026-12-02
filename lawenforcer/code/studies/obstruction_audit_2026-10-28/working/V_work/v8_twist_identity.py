"""V8 / N7: scope of DN's interpolation identity R1, t(W_B) = 3/4 t(D), over SU(4) irreps (exact integer counting).

W_B = (w,w,w,1), D = (w,w,w^2,w^2), w = exp(2 pi i/3). For an SU(4) irrep with partition lam (<= 3 rows, entries 1..4),
the weights are the contents (c1,c2,c3,c4) of the semistandard Young tableaux. A weight is twisted by g iff
<exponents(g), c> != 0 mod 3. t(g) = number of twisted weights (with multiplicity). R1 holds iff 4 t(B) == 3 t(D).
Also prints the n-ality |lam| mod 4 and c = (-1)^{n-ality}: strict K2 needs c = +1 for bosons, c = -1 for fermions.
"""
from itertools import product
from fractions import Fraction


def ssyt(shape, n=4):
    """Yield contents (c1..cn) of all semistandard tableaux of the given shape with entries 1..n."""
    cells = [(r, c) for r, L in enumerate(shape) for c in range(L)]
    filling = {}

    def rec(i):
        if i == len(cells):
            cnt = [0] * n
            for v in filling.values():
                cnt[v - 1] += 1
            yield tuple(cnt)
            return
        r, c = cells[i]
        lo = 1
        if c > 0:
            lo = max(lo, filling[(r, c - 1)])          # rows weakly increase
        if r > 0:
            lo = max(lo, filling[(r - 1, c)] + 1)      # columns strictly increase
        for v in range(lo, n + 1):
            filling[(r, c)] = v
            yield from rec(i + 1)
        filling.pop((r, c), None)

    yield from rec(0)


B = (1, 1, 1, 0)
D = (1, 1, 2, 2)


def twist_counts(shape):
    tB = tD = dim = 0
    for c in ssyt(shape):
        dim += 1
        if sum(a * b for a, b in zip(B, c)) % 3:
            tB += 1
        if sum(a * b for a, b in zip(D, c)) % 3:
            tD += 1
    return dim, tB, tD


NAMES = {(1,): "4", (1, 1): "6", (2,): "10", (1, 1, 1): "4bar", (2, 1, 1): "15", (2, 2): "20'", (3,): "20''=Sym3",
         (2, 1): "20", (3, 1, 1): "36", (4,): "35", (3, 3): "50", (2, 2, 2): "10bar", (3, 3, 3): "20''bar",
         (2, 2, 1): "20bar", (3, 1): "45", (4, 2, 2): "45bar?", (3, 2, 1): "64", (2, 2, 2, 0): "10bar"}

rows = []
for size in range(1, 9):
    for l1 in range(size, 0, -1):
        for l2 in range(min(l1, size - l1), -1, -1):
            l3 = size - l1 - l2
            if l3 < 0 or l3 > l2:
                continue
            shape = tuple(x for x in (l1, l2, l3) if x > 0)
            dim, tB, tD = twist_counts(shape)
            nal = size % 4
            ok = (4 * tB == 3 * tD)
            rows.append((shape, dim, tB, tD, nal, ok))

print("shape        dim   t(W_B)  t(D)   4t(B)-3t(D)  n-ality  c   R1")
for shape, dim, tB, tD, nal, ok in rows:
    nm = NAMES.get(shape, "")
    c = "+1" if nal % 2 == 0 else "-1"
    print(f"{str(shape):12s} {dim:5d} {tB:6d} {tD:6d} {4*tB-3*tD:+10d}     {nal}     {c}  {'holds' if ok else 'FAILS'}  {nm}")

# summary by c
for cval in ("+1", "-1"):
    sel = [r for r in rows if (("+1" if r[4] % 2 == 0 else "-1") == cval)]
    nh = sum(1 for r in sel if r[5])
    print(f"c = {cval}: {nh} of {len(sel)} irreps (|lam| <= 8) satisfy R1; failing dims:",
          sorted(set(r[1] for r in sel if not r[5]))[:20])

# the specific strict-K2 fields (SU(2) holonomies trivial: multiply by the SU(2) dimension)
print()
for label, shape, su2 in [("(10,1,3) Higgs", (2,), 3), ("(6,1,1)", (1, 1), 1), ("(15,1,1) gauge", (2, 1, 1), 1),
                          ("(15,2,2)", (2, 1, 1), 4), ("(4bar,1,2) X_R", (1, 1, 1), 2), ("(4,2,1) X_L", (1,), 2),
                          ("16 = (4,2,1)+(4bar,1,2)", None, None)]:
    if shape is None:
        a = twist_counts((1,)); b = twist_counts((1, 1, 1))
        print(f"{label:28s} t(W_B):t(D) = {2*a[1]+2*b[1]}:{2*a[2]+2*b[2]}")
        continue
    dim, tB, tD = twist_counts(shape)
    print(f"{label:28s} t(W_B):t(D) = {tB*su2}:{tD*su2}   R1 {'holds' if 4*tB == 3*tD else 'FAILS'}")
