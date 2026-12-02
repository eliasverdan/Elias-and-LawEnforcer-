"""rc2_weights.py -- referee check R2 (Test HG-L). Exact Sugawara weights by Young-diagram Casimirs (a different
method from the script's inverse-Cartan form), the (S) set, Pareto-minimal sets, and the Kostant decomposition of
Sym^2(10,1,3) by characters (weight multisets), to confirm which components are non-Cartan."""
from fractions import Fraction as F
from collections import Counter
from itertools import product

def young(l):                       # SU(4) Dynkin labels -> row lengths
    a, b, c = l
    return (a + b + c, b + c, c)

def c2_young(l, N=4):               # C2 normalised so C2(fund) = (N^2-1)/(2N)
    rows = young(l)
    n = sum(rows)
    s = sum(r * (r - 2 * i + 1) for i, r in enumerate(rows, start=1))
    return F(1, 2) * (N * n - F(n * n, N) + s)

def dim_hook(l, N=4):               # hook-content formula
    rows = [r for r in young(l) if r > 0]
    cols = [sum(1 for r in rows if r > j) for j in range(rows[0])] if rows else []
    num, den = 1, 1
    for i, r in enumerate(rows):
        for j in range(r):
            num *= N + j - i
            den *= (r - j - 1) + (cols[j] - i - 1) + 1
    return num // den

R = {'20p': (0, 2, 0), '35': (4, 0, 0), '45': (2, 1, 0), '10': (2, 0, 0), '15': (1, 0, 1), '84': (2, 0, 2),
     '6': (0, 1, 0), '4': (1, 0, 0), '1': (0, 0, 0), '20': (1, 1, 0), '20pp': (3, 0, 0)}
print('SU(4) (dim, C2) by hook-content / Young formula:')
for k, l in R.items():
    print('  %-5s %-10s dim %3d  C2 %s  T %s' % (k, l, dim_hook(l), c2_young(l), F(dim_hook(l)) * c2_young(l) / 15))

def h(r, jL, jR, k4, k):
    return c2_young(R[r]) / (k4 + 4) + F(jL * (jL + 1)) / (k + 2) + F(jR * (jR + 1)) / (k + 2)

KOST = [('20p', 0, 2), ('35', 0, 0), ('45', 0, 1)]
def S(k4, k):
    integ = (k4 >= 4 and k >= 4)     # 35 needs k4 >= 4 (a+b+c = 4); spin 2 needs k >= 4
    return integ and all(h(r, a, b, k4, k) <= 1 for r, a, b in KOST)

sets = [(k4, k) for k4 in range(1, 100, 2) for k in range(1, 100, 2)]
Sset = [s for s in sets if S(*s)]
par = sorted(s for s in Sset if not any(t != s and t[0] <= s[0] and t[1] <= s[1] for t in Sset))
print('strict-K2 LR sets (k4, k odd <= 99): %d; (S): %d; Pareto-minimal: %s' % (len(sets), len(Sset), par))
for k4, k in par:
    print('  (%d;%d,%d): %s' % (k4, k, k, ', '.join('%s %s' % (r, h(r, a, b, k4, k)) for r, a, b in KOST)))
# analytic thresholds
print('least k4 per k:', {k: min(a for a, b in Sset if b == k) for k in (5, 7, 9, 11, 13, 99)})
print('k = 3 X1 at k4 -> infinity: 6/5 > 1, so no k <= 3')

# Sym^2(10 x 3) by weights: SU(4) weights in the orthonormal e-basis of the 4 (sum zero ignored), SU(2) by m
w4 = [tuple(1 if i == a else 0 for i in range(4)) for a in range(4)]
w10 = [tuple(x + y for x, y in zip(w4[a], w4[b])) for a in range(4) for b in range(a, 4)]
w3 = [1, 0, -1]
V = [(u, m) for u in w10 for m in w3]
sym2 = Counter()
for i in range(len(V)):
    for j in range(i, len(V)):
        u = tuple(x + y for x, y in zip(V[i][0], V[j][0]))
        sym2[(u, V[i][1] + V[j][1])] += 1
print('dim Sym^2(10,1,3) = %d (expect 465)' % sum(sym2.values()))
# peel off irreps by highest weight: SU(4) dominant if u0>=u1>=u2>=u3; labels a=u0-u1, b=u1-u2, c=u2-u3
def irrep_weights(lab, j):
    # weights of SU(4) irrep with labels lab, by Kostka/semistandard tableaux on 4 letters, times spin j
    rows = young(lab)
    shape = [r for r in rows if r > 0]
    cells = [(i, jj) for i, r in enumerate(shape) for jj in range(r)]
    out = Counter()
    def fill(idx, T):
        if idx == len(cells):
            u = [0, 0, 0, 0]
            for v in T.values():
                u[v] += 1
            for m in range(-int(2 * j), int(2 * j) + 1, 2):
                out[(tuple(u), m // 2 if m % 2 == 0 else F(m, 2))] += 1
            return
        i, jj = cells[idx]
        lo = 0
        if jj > 0:
            lo = max(lo, T[(i, jj - 1)])
        if i > 0:
            lo = max(lo, T[(i - 1, jj)] + 1)
        for v in range(lo, 4):
            T[(i, jj)] = v
            fill(idx + 1, T)
            del T[(i, jj)]
    fill(0, {})
    return out
rem = Counter(sym2)
found = []
while sum(rem.values()) > 0:
    # highest weight: maximise (u0 - u3, ...) lexicographically in dominance-compatible order, then m
    cand = [k for k, v in rem.items() if v > 0]
    def key(km):
        u, m = km
        return (u[0], u[0] + u[1], u[0] + u[1] + u[2], m)
    top = max(cand, key=key)
    u, m = top
    lab = (u[0] - u[1], u[1] - u[2], u[2] - u[3])
    wts = irrep_weights(lab, m)
    # shift: tableau weights count boxes; Sym^2(10) weights also count boxes (4 boxes) -> same grading
    found.append((lab, dim_hook(lab), 2 * m + 1))
    for kk, v in wts.items():
        rem[kk] -= v
        assert rem[kk] >= 0
print('Sym^2(10,1,3) = ' + ' + '.join('(%s=%d, %d)' % (lab, d, s) for lab, d, s in found))
