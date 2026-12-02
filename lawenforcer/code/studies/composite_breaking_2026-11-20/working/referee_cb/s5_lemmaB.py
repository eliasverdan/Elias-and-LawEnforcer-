"""s5_lemmaB.py - referee, item 7(iii): kernel of the restriction R(G_PS) -> R(G_SM) on irreducibles of bounded
dimension. Own weights (Gelfand-Tsetlin), own exact elimination (integers modulo a large prime; a kernel found
modulo p bounds the true kernel from above, and the explicit relation, checked exactly, bounds it from below).
EXPECTATION (before running), if the report is right: 240 irreducibles of the quotient with dimension <= 65; kernel
of dimension exactly 1, spanned by
 (4,1,2)+(4b,1,2)+(4,1,4)+(4b,1,4)+(20,1,2)+(20b,1,2) - [2(1,1,1)+(1,1,5)+(10,1,1)+(10b,1,1)+2(6,1,3)+(20',1,1)+(15,1,3)]
with 128 dimensions a side. My own prediction for smaller boxes: the relation needs (15,1,3) (dimension 45), so the
kernel is 0 for dimension <= 44 and 1 from 45 on; I do not know where the second relation appears (I run to 132).
Also: restricted to c = -1 irreducibles alone, and to c = +1 alone, the restriction is injective in the box.
"""
from collections import Counter
from ref_lib import *

P = 2305843009213693951      # 2^61 - 1


def box(maxdim):
    out = []
    for a in range(12):
        for b in range(12):
            for c in range(12):
                d4 = su4_dim(a, b, c)
                if d4 > maxdim:
                    continue
                for m in range(1, maxdim + 1):
                    for n in range(1, maxdim + 1):
                        if d4 * m * n <= maxdim and ps_allowed((a, b, c, m, n)):
                            out.append((a, b, c, m, n))
    return sorted(out, key=lambda r: (ps_dim(r), r))


def kernel_dim(reps):
    chars = [sm_character(r) for r in reps]
    cols = {}
    for ch in chars:
        for k in ch:
            cols.setdefault(k, len(cols))
    rows = []
    for ch in chars:
        rows.append({cols[k]: v % P for k, v in ch.items()})
    # sparse elimination
    piv = {}
    rank = 0
    for row in rows:
        row = dict(row)
        while row:
            lead = min(row)
            if lead in piv:
                prow = piv[lead]
                f = row[lead]
                for k, v in prow.items():
                    nv = (row.get(k, 0) - f * v) % P
                    if nv:
                        row[k] = nv
                    else:
                        row.pop(k, None)
            else:
                inv = pow(row[lead], P - 2, P)
                piv[lead] = {k: (v * inv) % P for k, v in row.items()}
                rank += 1
                break
    return len(reps) - rank


lhs = [(1, 0, 0, 1, 2), (0, 0, 1, 1, 2), (1, 0, 0, 1, 4), (0, 0, 1, 1, 4), (1, 1, 0, 1, 2), (0, 1, 1, 1, 2)]
rhs = [(0, 0, 0, 1, 1), (0, 0, 0, 1, 1), (0, 0, 0, 1, 5), (2, 0, 0, 1, 1), (0, 0, 2, 1, 1), (0, 1, 0, 1, 3),
       (0, 1, 0, 1, 3), (0, 2, 0, 1, 1), (1, 0, 1, 1, 3)]
L = Counter()
R = Counter()
for r in lhs:
    L.update(sm_character(r))
for r in rhs:
    R.update(sm_character(r))
print('explicit relation: dims', sum(ps_dim(r) for r in lhs), sum(ps_dim(r) for r in rhs), ' SM characters equal:', L == R)
print('  c on the left:', [ps_c(r) for r in lhs], ' c on the right:', [ps_c(r) for r in rhs])

for md in (30, 44, 45, 65, 100, 132):
    reps = box(md)
    k = kernel_dim(reps)
    km = kernel_dim([r for r in reps if ps_c(r) == -1])
    kp = kernel_dim([r for r in reps if ps_c(r) == +1])
    print('dimension <= %3d: %4d irreducibles; kernel (mod p) %d; c = -1 only: %d; c = +1 only: %d' % (md, len(reps), k, km, kp))
