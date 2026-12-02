# k3c_exceptional.py  (Scoping CF2, K3(a), exceptional algebras "as far as cheap"); written 20 Nov 2026 before the run.
#
# WHAT IT DOES
#   A DIMENSION SCREEN, not a classification. For G2, F4, E6, E7, E8: the characteristic h of an su(2) embedding is a
#   dominant coweight with labels in {0,1,2} on the simple roots (Dynkin). For every label set l in {0,1,2}^rank the
#   script computes the grading multiplicities m_k = dim g_k (k >= 0) and keeps l when the ad(h) spectrum is an su(2)
#   character (m_k >= m_{k+2} for all k >= 0). This is NECESSARY, NOT SUFFICIENT: the kept set contains every true
#   embedding and possibly spurious label sets (the number of true non-zero nilpotent orbits is 4, 15, 20, 44, 69).
#   For a kept l: dim of the centraliser of the su(2) = (number of spin-0 multiplets) = m_0 - m_2.
#   Output: number kept; those with centraliser dimension 21 (= dim Pati-Salam), 12 (= dim SM), 9 (= dim su(3)+u(1)),
#   with the full spin content (multiplicity of each J), and whether half-integer J occurs.
#   The TYPE of a centraliser is not computed; a dimension hit is only a candidate.
#
# EXPECTED OUTCOME (by hand / memory, before the run)
#   X1  The kept sets are supersets: sizes >= 4, 15, 20, 44, 69.
#   X2  Dimension-21 hits exist (memory: in E8 the orbits D4+A1 and D5 have centralisers C3 and B3, both of dimension
#       21, neither Pati-Salam). I expect NO exceptional pair with centraliser exactly A3+A1+A1 or A2+A1+u(1), but the
#       script cannot prove that; it can only show that there is no dimension hit, or list the candidates.
#   X3  The five long-root embeddings have centralisers A1, C3, A5, D6, E7 (dimensions 3, 21, 35, 66, 133) with one
#       J = 1 and the rest at J = 1/2: (2,4), (2,14'), (2,20), (2,32), (2,56).
# CHOICES: (none at first run)

from itertools import product
from collections import Counter

CARTAN = {
    'G2': [[2, -1], [-3, 2]],
    'F4': [[2, -1, 0, 0], [-1, 2, -2, 0], [0, -1, 2, -1], [0, 0, -1, 2]],
}

def simply_laced(edges, r):
    A = [[2 if i == j else 0 for j in range(r)] for i in range(r)]
    for i, j in edges:
        A[i][j] = A[j][i] = -1
    return A

# Bourbaki-like labelling: chain 0-2-3-4-5(-6(-7)), node 1 attached to node 3
CARTAN['E6'] = simply_laced([(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)], 6)
CARTAN['E7'] = simply_laced([(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3)], 7)
CARTAN['E8'] = simply_laced([(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (1, 3)], 8)
DIM = {'G2': 14, 'F4': 52, 'E6': 78, 'E7': 133, 'E8': 248}
NORB = {'G2': 4, 'F4': 15, 'E6': 20, 'E7': 44, 'E8': 69}

def roots(A):
    r = len(A)
    simple = [tuple(1 if i == j else 0 for j in range(r)) for i in range(r)]
    seen = set(simple)
    frontier = list(simple)
    while frontier:
        new = []
        for b in frontier:
            for i in range(r):
                # <b, alpha_i^vee> = sum_j b_j A[j][i]
                p = sum(b[j] * A[j][i] for j in range(r))
                c = list(b); c[i] -= p; c = tuple(c)
                if c not in seen:
                    seen.add(c); new.append(c)
        frontier = new
    return sorted(seen)

def main():
    out = open('out_k3c_exceptional.txt', 'w', encoding='utf-8')
    for name in ['G2', 'F4', 'E6', 'E7', 'E8']:
        A = CARTAN[name]; r = len(A)
        R = roots(A)
        assert len(R) + r == DIM[name], (name, len(R))
        pos = [b for b in R if all(x >= 0 for x in b)]
        kept = []
        for l in product((0, 1, 2), repeat=r):
            if not any(l): continue
            m = Counter()
            for b in pos:
                m[sum(x * y for x, y in zip(b, l))] += 1
            m[0] = 2 * m[0] + r          # zero-graded part: roots of both signs plus the Cartan subalgebra
            top = max(m)
            if all(m[k] >= m[k + 2] for k in range(0, top + 1)):
                spins = {k: m[k] - m[k + 2] for k in range(0, top + 1) if m[k] - m[k + 2]}
                assert sum((k + 1) * v for k, v in spins.items()) == DIM[name]
                kept.append((l, spins))
        out.write('=' * 100 + '\n%s: label sets kept = %d (true non-zero orbits: %d)\n' % (name, len(kept), NORB[name]))
        hist = Counter(sp.get(0, 0) for l, sp in kept)
        out.write('  centraliser dimensions occurring (dim: number of label sets): %s\n' % dict(sorted(hist.items())))
        for target, nm in [(21, 'dim 21 = dim Pati-Salam'), (12, 'dim 12 = dim SM'), (9, 'dim 9 = dim su(3)+u(1)')]:
            hs = [(l, sp) for l, sp in kept if sp.get(0, 0) == target]
            out.write('  %s: %d candidate label sets\n' % (nm, len(hs)))
            for l, sp in hs:
                half = any(k % 2 for k in sp)
                out.write('     labels %s  spins {J: mult} = %s  half-integer J: %s\n' % (
                    ''.join(map(str, l)), {('%d/2' % k if k % 2 else '%d' % (k // 2)): v for k, v in sorted(sp.items())}, half))
        # long-root embedding: h = coroot of the highest root; grading value of root b = <b, theta^vee>
        # found among the kept sets as the one with exactly one J=1 and nothing above
        lr = [(l, sp) for l, sp in kept if max(sp) == 2 and sp.get(2, 0) == 1]
        for l, sp in lr:
            out.write('  long-root type (one J=1, rest J<=1/2): labels %s : dim centraliser %d, J=1/2 multiplicity %d\n' % (
                ''.join(map(str, l)), sp.get(0, 0), sp.get(1, 0)))
    out.close()
    print('done')

if __name__ == '__main__':
    main()
