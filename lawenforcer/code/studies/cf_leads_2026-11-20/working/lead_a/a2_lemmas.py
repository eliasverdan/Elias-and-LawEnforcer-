"""Lead A, A2: computed ingredients of the hand classification.  Run: py -3.11 a2_lemmas.py > out_a2_lemmas.txt
EXPECTATIONS (written before the first run)
 L1 Irreducibles of SU(n), 3 <= n <= 33, of dimension 4, 8, 16 or 32 (Dynkin labels with sum <= 6 for n <= 8; for
    n >= 9 only labels with sum <= 2): dimension 4: SU(4) 4, 4bar.  8: SU(3) adjoint (real), SU(8) 8, 8bar.
    16: SU(16) only.  32: SU(32) only.  Nothing else.
 L2 so(10): su(2) embeddings (partitions of 10, even parts with even multiplicity) under which a half-spinor 16 is
    all doublets: only [3,1^7] (centraliser so(7), acting on the multiplicity space C^8 by its real spinor, which
    cannot restrict to the complex (4,2,1)).
 L3 Dimensions of total 32 from SU(n), n >= 7, irreducibles of dimension <= 32 (n, Lambda^2, S^2 and conjugates):
    solutions only n = 8 (4 copies of 8/8bar), n = 16 (2 copies), n = 32 (1 copy).
"""
import itertools
from fractions import Fraction as Fr


def dim_su(lab):
    n = len(lab) + 1
    d = Fr(1)
    for i in range(n):
        for j in range(i + 1, n):
            d *= Fr(sum(lab[k] + 1 for k in range(i, j)), j - i)
    return int(d)


def labels(r, tot):
    if r == 1:
        for a in range(tot + 1):
            yield (a,)
        return
    for a in range(tot + 1):
        for rest in labels(r - 1, tot - a):
            yield (a,) + rest


print("L1")
for n in range(3, 34):
    tot = 6 if n <= 8 else 2
    for lab in labels(n - 1, tot):
        if sum(lab) == 0:
            continue
        d = dim_su(lab)
        if d in (4, 8, 16, 32):
            nz = [(i + 1, a) for i, a in enumerate(lab) if a]
            print("   SU(%d) labels (position, value) %s: dim %d%s" % (n, nz, d, "  [self-conjugate]" if lab == lab[::-1] else ""))
print("   smallest non-fundamental dimension for SU(n), n = 9: Lambda^2 =", dim_su((0, 1) + (0,) * 6), " (grows with n)")

print("L2")


def parts(n, mx):
    if n == 0:
        yield ()
        return
    for p in range(min(n, mx), 0, -1):
        for rest in parts(n - p, p):
            yield (p,) + rest


for p in parts(10, 10):
    if any(d % 2 == 0 and p.count(d) % 2 for d in set(p)):
        continue
    if p == (1,) * 10:
        continue
    w = []
    for d in p:
        w += [Fr(d - 1, 2) - k for k in range(d)]
    pos = sorted([x for x in w if x > 0], reverse=True)
    a = pos + [Fr(0)] * (5 - len(pos))
    assert len(a) == 5 and sorted(w) == sorted(a + [-x for x in a]), p
    res = []
    for par in (1, -1):
        ws = [sum(sg * x for sg, x in zip(sgn, a)) / 2 for sgn in itertools.product((1, -1), repeat=5)
              if (sgn.count(-1) % 2 == 0) == (par == 1)]
        res.append(all(abs(x) == Fr(1, 2) for x in ws))
    if any(res):
        print("   partition %s: half-spinor all doublets (chirality +,-): %s" % (list(p), res))
print("   (partitions not printed: some spinor weight differs from +-1/2)")

print("L3")
for n in range(7, 33):
    ds = sorted(set(d for d in (n, n * (n - 1) // 2, n * (n + 1) // 2) if d <= 32))
    sols = []
    for cnt in itertools.product(*[range(32 // d + 1) for d in ds]):
        if sum(c * d for c, d in zip(cnt, ds)) == 32:
            sols.append(dict((d, c) for d, c in zip(ds, cnt) if c))
    if sols:
        print("   SU(%d): %s" % (n, sols))
