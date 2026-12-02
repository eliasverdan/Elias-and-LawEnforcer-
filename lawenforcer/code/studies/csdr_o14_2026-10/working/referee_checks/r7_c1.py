"""Referee check r7: check C-1 (no (10,1,3) in bilinears of the fundamental multiplicity spaces), by another method.

Instead of testing whether one weight occurs, compute the exact multiplicity of the irreps (10,1,3) and (10b,1,3) in
each bilinear with the Weyl-denominator formula n_lambda = sum_w eps(w) m_V(lambda + rho - w rho) for
SU(4) x SU(2)_L x SU(2)_R (Weyl group S4 x Z2 x Z2). SU(4) weights in the epsilon basis, scaled by 4 and projected to
trace zero, so all arithmetic is exact integers. Also lists the small non-fundamental multiplicity spaces that carry
(10,1,3) in a bilinear (the note's scope paragraph).
"""
import itertools
from collections import Counter

out = []


def say(s=''):
    print(s, flush=True)
    out.append(s)


def proj(w):                      # SU(4) weight (eps basis, integers) -> 4*w - sum(w): exact traceless integer vector
    s = sum(w)
    return tuple(4 * x - s for x in w)


e = [tuple(1 if i == j else 0 for j in range(4)) for i in range(4)]
add4 = lambda a, b: tuple(x + y for x, y in zip(a, b))
neg4 = lambda a: tuple(-x for x in a)
W4 = [e[i] for i in range(4)]
W4b = [neg4(x) for x in W4]
W6 = [add4(e[i], e[j]) for i in range(4) for j in range(i + 1, 4)]
W10 = [add4(e[i], e[j]) for i in range(4) for j in range(i, 4)]
W15 = [add4(e[i], neg4(e[j])) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0, 0)] * 3
W1 = [(0, 0, 0, 0)]
S2 = {1: [0], 2: [1, -1], 3: [2, 0, -2]}


def mod(su4, l, r):
    return [(proj(a), b, c) for a in su4 for b in S2[l] for c in S2[r]]


def tensor(U, V, sgn=1):
    return [(tuple(x + sgn * y for x, y in zip(u[0], v[0])), u[1] + sgn * v[1], u[2] + sgn * v[2]) for u in U for v in V]


def sym2(U):
    return [(tuple(x + y for x, y in zip(U[i][0], U[j][0])), U[i][1] + U[j][1], U[i][2] + U[j][2]) for i in range(len(U)) for j in range(i, len(U))]


def lam2(U):
    return [(tuple(x + y for x, y in zip(U[i][0], U[j][0])), U[i][1] + U[j][1], U[i][2] + U[j][2]) for i in range(len(U)) for j in range(i + 1, len(U))]


rho4 = (3, 1, -1, -3)             # 2 * rho in the eps basis (integers); we use doubled weights below


def perm_sign(p):
    s, p = 1, list(p)
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s


def mult(V, lam4, lamL, lamR):
    """multiplicity of the irrep (lam4; lamL; lamR) in the weight multiset V (lam4 in the eps basis)."""
    m = Counter(V)
    n = 0
    for p in itertools.permutations(range(4)):
        wr = tuple(rho4[p[i]] for i in range(4))           # w(2 rho)
        for sL in (1, -1):
            for sR in (1, -1):
                # weight = lam + rho - w rho ; work with doubled rho, so double lam too, then halve (exact: differences even)
                d = tuple(2 * lam4[i] + rho4[i] - wr[i] for i in range(4))
                if any(x % 2 for x in d):
                    continue
                w4 = tuple(x // 2 for x in d)
                wl = lamL + 1 - sL
                wrr = lamR + 1 - sR
                n += perm_sign(p) * sL * sR * m.get((proj(w4), wl, wrr), 0)
    return n


T10 = ((2, 0, 0, 0), 0, 2)
T10b = ((0, 0, 0, -2), 0, 2)
FUND = {'(4,1,1)': mod(W4, 1, 1), '(4b,1,1)': mod(W4b, 1, 1), '(1,2,1)': mod(W1, 2, 1), '(1,1,2)': mod(W1, 1, 2),
        '(6,1,1)': mod(W6, 1, 1), '(1,3,1)': mod(W1, 3, 1), '(1,1,3)': mod(W1, 1, 3), '(1,2,2)': mod(W1, 2, 2),
        '(1,1,1)': mod(W1, 1, 1)}
# sanity: the irrep multiplicity formula on known products
say(f'sanity: 4 x 4 = 10 + 6: n(10) = {mult(tensor(FUND["(4,1,1)"], FUND["(4,1,1)"]), (2, 0, 0, 0), 0, 0)}, '
    f'n(6) = {mult(tensor(FUND["(4,1,1)"], FUND["(4,1,1)"]), (1, 1, 0, 0), 0, 0)}; 2 x 2 (SU(2)_R) triplet: '
    f'{mult(tensor(FUND["(1,1,2)"], FUND["(1,1,2)"]), (0, 0, 0, 0), 0, 2)}')
hits = []
count = 0
names = list(FUND)
for i, a in enumerate(names):
    for b in names[i:]:
        prods = {'Sym2': sym2(FUND[a]), 'Lam2': lam2(FUND[a]), 'UxU*': tensor(FUND[a], FUND[a], -1)} if a == b else \
            {'UxV': tensor(FUND[a], FUND[b]), 'UxV*': tensor(FUND[a], FUND[b], -1)}
        for k, V in prods.items():
            count += 1
            n1, n2 = mult(V, *T10), mult(V, *T10b)
            if n1 or n2:
                hits.append((a, b, k, n1, n2))
say(f'C-1 by exact multiplicities: {count} bilinears of the fundamental list; (10,1,3)/(10b,1,3) found in: {hits if hits else "none"}')
ctrl = {'(4,1,1) x (4,1,3)': tensor(mod(W4, 1, 1), mod(W4, 1, 3)),
        'Sym2 (4,1,2)': sym2(mod(W4, 1, 2)),
        '(6,1,1) x (15,1,3)': tensor(mod(W6, 1, 1), mod(W15, 1, 3)),
        '(1,1,1) x (10,1,3)': tensor(mod(W1, 1, 1), mod(W10, 1, 3)),
        '(10,1,1) x (1,1,3)  [not in the note]': tensor(mod(W10, 1, 1), mod(W1, 1, 3)),
        '(4,1,2) x (4,1,2)\'  [two different spaces]': tensor(mod(W4, 1, 2), mod(W4, 1, 2))}
for k, V in ctrl.items():
    say(f'  control {k}: n(10,1,3) = {mult(V, *T10)}')
say('  smallest non-fundamental multiplicity space in a carrier bilinear: (4,1,2) (dim 8, M1); then (10,1,1) with R^3')
say('  (dim 10, not computed in the note); then (4b,1,3) (dim 12, M2). So M2 is not the minimal bifundamental.')
open(__file__.replace('.py', '_output.txt'), 'w').write('\n'.join(out) + '\n')
