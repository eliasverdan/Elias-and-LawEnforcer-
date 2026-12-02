"""Natural closure (18 Nov 2026, exploratory, NOT registered).
The closure check of 17 Nov embedded the gauge group H in the compact group of the field space at random.  Here H
acts on the field space the way it acts on its own fields: vectors in the adjoint (times the 4 polarisations),
scalars in their representation, the graviton neutral.  Question: is the half-spin module S+ of the field space,
restricted to H, self-conjugate (vector-like, mass terms allowed) or not (chiral)?
A representation of a connected compact group is self-conjugate iff its weight multiset is symmetric under w -> -w.
Weights of the spinor of a real even-dimensional V with complex weight pairs +-mu_j:  (1/2) sum_j eps_j mu_j;
S+ = even number of eps_j = -1.
Run: py -3.11 gs_natural.py > gs_natural_output.txt
"""
import numpy as np
from collections import Counter

def half_spin(pairs):
    """pairs: list of integer weight vectors mu_j. Returns Counter of doubled weights of S+ and S-."""
    mu = np.array(pairs, dtype=np.int64)
    n, r = mu.shape
    idx = np.arange(2 ** n, dtype=np.int64)
    bits = ((idx[:, None] >> np.arange(n)) & 1)            # 1 = minus sign
    w = (1 - 2 * bits) @ mu                                 # doubled weights
    par = bits.sum(axis=1) % 2
    plus = Counter(map(tuple, w[par == 0])); minus = Counter(map(tuple, w[par == 1]))
    return plus, minus

def selfconj(c):
    return all(c[k] == c.get(tuple(-x for x in k), 0) for k in c)

def cubic(c, r):
    out = []
    for i in range(r):
        for j in range(i, r):
            for k in range(j, r):
                out.append(sum(m * w[i] * w[j] * w[k] for w, m in c.items()))
    return out

def report(name, pairs):
    p, m = half_spin(pairs)
    r = len(pairs[0])
    print("  %-58s dim S+ = %-8d self-conjugate: %-5s cubic anomaly sums zero: %s"
          % (name, sum(p.values()), selfconj(p), all(x == 0 for x in cubic(p, r))))

# SU(3): torus weights in the basis of fundamental-weight coordinates (Dynkin labels)
su3_roots = [(2, -1), (-1, 2), (1, 1)]            # positive roots; pairs +-root
su3_adj = su3_roots + [(0, 0)]                    # 3 root pairs + one zero pair (the two Cartan directions)
su3_3 = [(1, 0), (-1, 1), (0, -1)]                # complex triplet: 3 pairs
zero2 = [(0, 0)]

print("SU(3), vectors = 4 polarisations x adjoint (16 pairs)")
report("vectors + complex triplet scalar, no neutral field", 4 * su3_adj + su3_3)
report("the same + one neutral pair (two neutral scalars)", 4 * su3_adj + su3_3 + zero2)
report("the same + the graviton (five neutral pairs)", 4 * su3_adj + su3_3 + 5 * zero2)
report("vectors + two triplets", 4 * su3_adj + 2 * su3_3)

# SU(2) x U(1): weights (2 T3, 2 Y')
print("\nSU(2) x U(1), 4 vectors (16 real components = 8 pairs), scalar doublet with U(1) charge 1")
su2u1_adj = [(2, 0), (0, 0)]                      # W+- pair, (W3, B) pair
doublet = [(1, 1), (-1, 1)]
report("vectors + doublet (c = 4), no graviton", 4 * su2u1_adj + doublet)
report("graviton + vectors + doublet", 4 * su2u1_adj + doublet + 5 * zero2)
report("vectors + doublet + one charged singlet (c = 6)", 4 * su2u1_adj + doublet + [(0, 2)])
report("graviton + vectors + doublet + charged singlet", 4 * su2u1_adj + doublet + [(0, 2)] + 5 * zero2)

# abelian closures of 17 Nov with the natural action: photons are neutral
print("\nU(1)^2, two photons (neutral, 4 pairs), two real scalars = one complex scalar of charges (1, 3)")
report("two photons + charged scalar  [the (8,2) case]", 4 * [(0, 0)] + [(1, 3)])
print("\nHand lemma: if V = V0 + V1 with H trivial on V0, dim V0 even and > 0, then")
print("  S+(V)|H = m [S+(V1) + S-(V1)],  m = 2^(dim V0/2 - 1),  and S-(V1) = conj S+(V1) or both are self-conjugate.")
print("  So S+(V)|H is self-conjugate.  The graviton's ten components and every photon's four are such a V0.")
