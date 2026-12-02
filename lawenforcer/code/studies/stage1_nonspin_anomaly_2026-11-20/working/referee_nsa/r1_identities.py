# r1_identities.py - referee check of item 4 (the SU(2) counts), own method (Jacobi-Trudi characters).
# EXPECTED BEFORE RUNNING (from my hand proof):
#  (P1) for every SU(4) irreducible (any quadrality): A = l mod 2   [Sq^2 c_2 = c_3 on BSU(4)]
#  (P2) odd quadrality: dim = 0 mod 4 and l = dim/4 mod 4  [restrict along 4 -> 2+2: T = 2 l = dim/2 mod 8]
#  (P3) for any half-integer-spin SU(2) representation: T = dim/2 mod 8, n_a = dim/2 mod 2,
#       n_b = (T - dim/2)/8 mod 2      (T(doublet) = 1)
#  (P4) c = -1 irreducible (R,m,n): n_b = 0 along A1, A2, B2; n_b(B1) = l(R) m n/2 = A m n/2 = dim/8 mod 2;
#       n_a even along all four.
# Zero violations expected. Range beyond the authors': Dynkin labels a,b,c <= LMAX, m,n <= MMAX.
import sys
from ref_lib import *

LMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
MMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 12
HOMS = {'A1': ((3, 1, -1, -3), 0), 'A2': ((1, 1, -1, -1), 0), 'B1': ((2, 0, -2, 0), 1), 'B2': ((0, 0, 0, 0), 1)}

v1 = v2 = 0
nall = nodd = 0
maxdim = 0
for a in range(LMAX + 1):
    for b in range(LMAX + 1):
        for c in range(LMAX + 1):
            dim, l, A = su4_data((a, b, c))
            nall += 1
            if (A - l) % 2:
                v1 += 1
                print('P1 violated', (a, b, c), dim, l, A)
            if quad((a, b, c)) % 2:
                nodd += 1
                maxdim = max(maxdim, dim)
                if dim % 4 or (l - dim // 4) % 4:
                    v2 += 1
                    print('P2 violated', (a, b, c), dim, l, A)
print(f'SU(4) irreducibles tested: {nall} (labels <= {LMAX}); odd quadrality: {nodd}, largest dim {maxdim}')
print(f'P1 violations (A = l mod 2): {v1};  P2 violations (dim = 0 mod 4, l = dim/4 mod 4): {v2}')

# single multiplets: rule check
for d in range(2, 40, 2):
    k = d // 2
    Ihalf = k * (k * k - 1) // 6          # I_j / 2 with I_j = d(d^2-4)/24
    assert (Ihalf % 2 == 1) == (d % 8 == 4)
    assert (T_su2(d) - k) % 8 == 0
print('single multiplets: I_j/2 odd <=> 2j+1 = 4 mod 8, and T(2k) = k mod 8, for 2j+1 < 40: ok')

v3 = v4 = 0
ntest = 0
odd_B1 = 0
chars = {}
for a in range(LMAX + 1):
    for b in range(LMAX + 1):
        for c in range(LMAX + 1):
            dyn = (a, b, c)
            if quad(dyn) % 2 == 0:
                continue
            dim, l, A = su4_data(dyn)
            ch = {h: schur(dyn, HOMS[h][0]) for h in HOMS}
            for m in range(1, MMAX + 1):
                for n in range(1, MMAX + 1):
                    if (m * n) % 2:
                        continue
                    if m % 2 == 0 and n % 2 == 0:
                        continue
                    ntest += 1
                    D = dim * m * n
                    for h, (ws, e) in HOMS.items():
                        if e:
                            P = pmul(ch[h], pmul(chi_su2(m), chi_su2(n)))
                        else:
                            P = {k: v * m * n for k, v in ch[h].items()}
                        iso = isospins(P)
                        assert all(k % 2 == 1 for k in iso), 'integer spin met'
                        nb = sum(v for k, v in iso.items() if k % 8 == 3)
                        na = sum(v for k, v in iso.items() if k % 4 == 1)
                        T2 = sum(v * k * k for k, v in P.items())
                        assert T2 % 2 == 0
                        T = T2 // 2
                        ok3 = (T - D // 2) % 8 == 0 and (nb - (T - D // 2) // 8) % 2 == 0 and (na - D // 2) % 2 == 0
                        if not ok3:
                            v3 += 1
                            print('P3 violated', dyn, m, n, h)
                        if h == 'B1':
                            ok4 = (nb - l * m * n // 2) % 2 == 0 and (nb - A * m * n // 2) % 2 == 0 \
                                and D % 8 == 0 and (nb - D // 8) % 2 == 0 and na % 2 == 0
                            odd_B1 += nb % 2
                        else:
                            ok4 = nb % 2 == 0 and na % 2 == 0
                        if not ok4:
                            v4 += 1
                            print('P4 violated', dyn, m, n, h, nb, na)
print(f'c = -1 irreducibles tested: {ntest} (m, n <= {MMAX}); of these n_b(B1) odd: {odd_B1}')
print(f'P3 violations: {v3};  P4 violations: {v4}')
# the 16
tot = {}
for h, (ws, e) in HOMS.items():
    P = {}
    for dyn, m, n in (((1, 0, 0), 2, 1), ((0, 0, 1), 1, 2)):
        chh = schur(dyn, ws)
        q = pmul(chh, pmul(chi_su2(m), chi_su2(n))) if e else {k: v * m * n for k, v in chh.items()}
        P = padd(P, q)
    tot[h] = isospins(P)
print('the 16, isospin content {2j: mult}:', tot)
