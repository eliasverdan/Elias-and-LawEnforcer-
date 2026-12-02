# Scoping TFS part 3, 19 Nov 2026 (side session). Euler numbers and Betti numbers of real Grassmannians Gr_k(R^n)
# (unoriented k-planes), from the Schubert cell decomposition: one cell of dimension |lambda| for each partition lambda
# in a k x (n-k) box. Euler number = sum of (-1)^|lambda| (valid for any CW complex). Rational Betti numbers are quoted
# from the standard result (Poincare polynomial = Gaussian binomial in t^4 of (floor(n/2) choose floor(k/2)) when
# k(n-k) is even), not derived here.
# Run: py -3.11 tfs_grass.py > tfs_grass_output.txt
from itertools import combinations_with_replacement
from math import comb
def parts(k, m):                      # partitions with at most k parts, each at most m
    return [p for p in combinations_with_replacement(range(m + 1), k)]
def chi(k, n): return sum((-1) ** sum(p) for p in parts(k, n - k))
def gauss(N, K):                      # Gaussian binomial as a coefficient list in q
    from numpy.polynomial import polynomial as P
    num = [1.0]; den = [1.0]
    for i in range(K):
        a = [0.0] * (N - i + 1); a[0] = 1; a[-1] = -1; num = P.polymul(num, a)
        b = [0.0] * (i + 2); b[0] = 1; b[-1] = -1; den = P.polymul(den, b)
    q, r = P.polydiv(num, den); assert abs(r).max() < 1e-9
    return [int(round(x)) for x in q]
print('Euler numbers of Gr_k(R^n) from Schubert cells; in brackets the closed form C(floor(n/2), floor(k/2)) or 0')
for n, what in [(3, 'three-space'), (4, 'the negative four, or covectors'), (5, 'the spin-2 five'), (6, 'the positive six'), (10, 'all of V (compact form)')]:
    row = []
    for k in range(1, n // 2 + 1):
        c = chi(k, n); cf = comb(n // 2, k // 2) if (k * (n - k)) % 2 == 0 else 0
        assert c == cf
        row.append(f'k={k}: {c}')
    print(f'   n = {n:2d} ({what}): ' + ', '.join(row))
print('Betti numbers of Gr_2(R^6) (quoted form): degrees 0, 4, 8 with coefficients', gauss(3, 1))
print('for comparison CP^2: degrees 0, 2, 4 with coefficients', gauss(3, 1))
print('Euler numbers of K-homogeneous spaces K/H, H of full rank with component group of order c: 96/(|W(H_0)| c).')
print('three needs |W(H_0)| c = 32. Example: H_0 = SO(2) x SO(4) in SO(6), all of Spin(4): |W| = 2*4 * 4 = 32? check:')
print('   SO(6)/S(O(2) x O(4)) = Gr_2(R^6): |W(SO6)| = 24, |W(SO(2) x SO(4))| = 4, c = 2, chi = 24/8 =', 24 // 8)
