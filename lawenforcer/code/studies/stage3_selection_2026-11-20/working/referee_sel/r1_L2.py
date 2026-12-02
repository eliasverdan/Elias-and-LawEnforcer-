# Referee check 2 (L2). EXPECTATIONS written before the first run:
#  E1 c=-1 so(10) irreducibles of dimension <= 3000 (one per conjugate pair): 16,144,560,672,720,1200,1440,2640.
#  E2 each has no self-conjugate K-type and no conjugate pair; SU(4)^3 index of the restriction = 0.
#  E3 16 -> (4,2,1)+(4b,1,2); 144 has 6 K-types incl. a 20-type doublet; 672 has no 4-type.
#  E4 two irreducibles of the SAME class with DISJOINT K-content (<=> V + Wbar chiral, opposite classes):
#     authors claim only {16, 672bar-type} for dim <= 1500. I expect that, but look to 2640.
#  E5 max isospin dimension in every non-16 irreducible >= 3 (Theorem C).
import sys
from itertools import product
from ref_lib import *

out = open(sys.argv[1], "w") if len(sys.argv) > 1 else sys.stdout
def P(*a):
    print(*a, file=out)

irreps = []
for lab in product(range(0, 5), repeat=5):
    a1, a2, a3, a4, a5 = lab
    if (a4 + a5) % 2 == 0:
        continue
    # Dynkin -> doubled orthogonal: m5 = (a5-a4)/2, m4 = (a4+a5)/2, m3 = m4+a3, ...
    m4 = a4 + a5; m5 = a5 - a4
    m3 = m4 + 2 * a3; m2 = m3 + 2 * a2; m1 = m2 + 2 * a1
    L = (m1, m2, m3, m4, m5)
    d = weyl_dim(L)
    if d <= 3000:
        irreps.append((d, lab, L))
irreps.sort()
P("c=-1 irreducibles of so(10), dim<=3000 (both conjugates listed):")
P("  dims:", [d for d, _, _ in irreps])
data = {}
for d, lab, L in irreps:
    br, W = branch(L)
    cls = sum(L) % 4
    anom = sum(m * (w[0] + w[1] + w[2]) ** 3 for w, m in W.items())
    selfc = [ir for ir in br if conj(ir) == ir]
    pairs = [ir for ir in br if conj(ir) in br]
    maxiso = max(max(ir[1], ir[2]) for ir in br)
    four = [name(ir) for ir in br if su4_dim(ir[0]) == 4]
    data[lab] = (d, cls, br)
    P("  %5d %s class %d  K-types %2d  selfconj %d  conjpairs %d  cubic %d  max isospin dim %d  4-types %s"
      % (d, lab, cls, len(br), len(selfc), len(pairs), anom, maxiso, four))
    if d <= 700:
        P("        ", " + ".join(("%d" % k if k > 1 else "") + name(ir) + "[%d]" % irdim(ir) for ir, k in sorted(br.items(), key=lambda t: irdim(t[0]))))
P("")
P("E4: same-class pairs with disjoint K-content (V + conj(W) is then chiral with opposite classes):")
labs = list(data)
cnt = 0
for i in range(len(labs)):
    for j in range(i, len(labs)):
        d1, c1, b1 = data[labs[i]]; d2, c2, b2 = data[labs[j]]
        if c1 == c2 and i != j and not (set(b1) & set(b2)):
            cnt += 1
            P("   ", d1, labs[i], " & ", d2, labs[j], " class", c1)
P("   number of such pairs:", cnt)
P("mixed-class pairs V+W (opposite class) chiral, both orderings counted once:")
for i in range(len(labs)):
    for j in range(i + 1, len(labs)):
        d1, c1, b1 = data[labs[i]]; d2, c2, b2 = data[labs[j]]
        if c1 != c2 and not any(conj(ir) in b2 for ir in b1):
            P("   ", d1, labs[i], "+", d2, labs[j], " total", d1 + d2)
