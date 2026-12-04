# Referee A, script 2. Anomaly conditions for family-universal abelian symmetries, N identical families.
# Own code. Charges are hard-wired from the list printed by refA_invariants.py (and the authors' output agrees).
# Element g = (alpha, beta) = (j, k)/D acts as exp(2 pi i alpha) on psi_L (4,2,1) [8 Weyl], exp(2 pi i beta) on
# psi^c (4bar,1,2) [8 Weyl]; an operator of charge (A,B) picks up exp(2 pi i (A alpha + B beta)).
# MIXED (instanton, index 2T n):   SU(2)_L: 4N alpha in Z ; SU(2)_R: 4N beta in Z ; SU(4): 2N(alpha+beta) in Z.
# PURE (spin manifolds, odd order n; Garcia-Etxebarria-Montero 1808.00009 eq. (4.7a,b), read in the stored text):
#     sum_i [ s_i^3 - (n^2+3)/4 s_i ] = 0 mod 6n   and   sum_i s_i = 0 mod n ;   for n = 3 this is (4.10):
#     #(charge 1) - #(charge 2) = 0 mod 9.
# For an element of even order only its odd part is tested with the pure condition (NECESSARY, not sufficient).
from math import gcd
from fractions import Fraction as Fr
import itertools

# (A,B): multiplicity of the 229 quartics
Q = {(-4, -4): 16, (-2, -2): 38, (0, 0): 83, (2, 2): 38, (4, 4): 16, (-6, -2): 2, (-4, 0): 3, (-2, -6): 2, (-2, 2): 6,
     (0, -4): 3, (0, 4): 3, (2, -2): 6, (2, 6): 2, (4, 0): 3, (6, 2): 2, (-8, 0): 1, (-4, 4): 1, (0, -8): 1, (0, 8): 1,
     (4, -4): 1, (8, 0): 1}
assert sum(Q.values()) == 229
Q38 = {q: m for q, m in Q.items() if q[0] != q[1]}
Q108 = {q: m for q, m in Q.items() if q[0] == q[1] and q[0] != 0}
assert sum(Q38.values()) == 38 and sum(Q108.values()) == 108

def pure_ok_odd(n, charges):
    """GEM (4.7a,b) for Z_n, n odd; charges = list of (s mod n, multiplicity)."""
    if n == 1: return True
    assert n % 2 == 1
    c = (n * n + 3) // 4
    a = sum(m * (s ** 3 - c * s) for s, m in charges)
    b = sum(m * s for s, m in charges)
    return a % (6 * n) == 0 and b % n == 0

# well-definedness of (4.7a) under s -> s + n (so that "charge mod n" makes sense): check for n = 3,5,7,9,15
for n in (3, 5, 7, 9, 15):
    c = (n * n + 3) // 4
    assert all(((s + n) ** 3 - c * (s + n) - s ** 3 + c * s) % (6 * n) == 0 for s in range(-20, 20)), n
print('control: (4.7a) is well defined on charges mod n for n = 3, 5, 7, 9, 15')
print('control: n = 3: s=1 gives %d, s=2 gives %d  (mod 18)  -> 2 (n_2 - n_1) = 0 mod 18, i.e. (4.10)' % (1 - 3, 8 - 6))
print()

# ---------------------------------------------------------------------------------------------------------------------
print('PART 1. Z_3 classes (a,b) mod 3 on ((4,2,1), (4bar,1,2)); 8N Weyl of charge a, 8N of charge b.')
print('  class | mixed SU(2)_L 4aN, SU(2)_R 4bN, SU(4) 2(a+b)N mod 3 | pure: n1 - n2 per family | least N: mixed only / mixed+pure')
for a in range(3):
    for b in range(3):
        if (a, b) == (0, 0): continue
        def mixed(N): return (4 * a * N) % 3 == 0 and (4 * b * N) % 3 == 0 and (2 * (a + b) * N) % 3 == 0
        def pure(N): return pure_ok_odd(3, [(a, 8 * N), (b, 8 * N)])
        net = (8 if a == 1 else -8 if a == 2 else 0) + (8 if b == 1 else -8 if b == 2 else 0)
        Nm = next(N for N in range(1, 40) if mixed(N))
        Nmp = next(N for N in range(1, 40) if mixed(N) and pure(N))
        # does the SU(4) condition ever add anything to the two SU(2) ones?
        su4_matters = any(((4 * a * N) % 3 == 0 and (4 * b * N) % 3 == 0) and (2 * (a + b) * N) % 3 != 0 for N in range(1, 40))
        f38 = sum(m for (A, B), m in Q38.items() if (a * A + b * B) % 3 != 0)
        f108 = sum(m for (A, B), m in Q108.items() if (a * A + b * B) % 3 != 0)
        print('  (%d,%d) | %d N, %d N, %d N | %+3d | %d / %d | SU(4) condition adds something: %s | forbids %2d of the 38,'
              ' %3d of the 108, charge (2,2) %s' % (a, b, (4 * a) % 3, (4 * b) % 3, (2 * (a + b)) % 3, net, Nm, Nmp, su4_matters,
                                                   f38, f108, 'forbidden' if (2 * a + 2 * b) % 3 else 'allowed'))
print()

# ---------------------------------------------------------------------------------------------------------------------
def elements(N):
    D = 4 * N
    return [(j, k) for j in range(D) for k in range(D) if (j + k) % 2 == 0]   # mixed conditions <=> this

def order(g, D):
    return D // gcd(gcd(g[0], g[1]), D)

def odd_part(g, D):
    n = order(g, D)
    two = 1
    while n % 2 == 0: n //= 2; two *= 2
    # g^(two * u) with two*u = 1 mod n has order n and generates the odd part of <g>
    if n == 1: return 1, (0, 0)
    u = pow(two, -1, n)
    e = (two * u)
    return n, ((g[0] * e) % D, (g[1] * e) % D)

def pure_ok(g, N):
    D = 4 * N
    n, h = odd_part(g, D)
    if n == 1: return True
    # charges of h in Z_n: h = (j,k)/D with order n => j, k multiples of D/n
    s1 = (h[0] * n // D) % n; s2 = (h[1] * n // D) % n
    assert (h[0] * n) % D == 0 and (h[1] * n) % D == 0
    return pure_ok_odd(n, [(s1, 8 * N), (s2, 8 * N)])

def acts(g, q, D):
    return (g[0] * q[0] + g[1] * q[1]) % D != 0

def centre(N):
    D = 4 * N
    return {((x * N + 2 * N * y) % D, (-x * N + 2 * N * z) % D) for x in range(4) for y in range(2) for z in range(2)}

print('PART 2. For each N: G_N = elements passing the three mixed conditions (the authors\' G_N);')
print('        G_N^p = those whose odd part also passes the pure condition (4.7). "forbiddable" = some element acts.')
print('  N | |G_N| |G_N^p| | of 38 forbiddable: G_N, G_N^p | of 108: class (2,2) [76], class (4,4) [32]: G_N ; G_N^p |'
      ' X-type elements (j+k = 0 mod 4N) all pass pure')
for N in range(1, 10):
    D = 4 * N
    G = elements(N); assert len(G) == 8 * N * N
    Gp = [g for g in G if pure_ok(g, N)]
    def forb(GG, QQ): return sum(m for q, m in QQ.items() if any(acts(g, q, D) for g in GG))
    c22 = {q: m for q, m in Q108.items() if abs(q[0]) == 2}; c44 = {q: m for q, m in Q108.items() if abs(q[0]) == 4}
    xt = [g for g in G if (g[0] + g[1]) % D == 0]
    print('  %d | %3d | %3d | %2d, %2d | %2d, %2d ; %2d, %2d | %s (%d elements)' % (
        N, len(G), len(Gp), forb(G, Q38), forb(Gp, Q38), forb(G, c22), forb(G, c44), forb(Gp, c22), forb(Gp, c44),
        all(pure_ok(g, N) for g in xt), len(xt)))
print()
print('PART 3. N = 3 in detail.')
N = 3; D = 12
G = elements(N); Gp = [g for g in G if pure_ok(g, N)]
cen = centre(N)
print('  |G_3| = %d ; passing pure = %d ; centre order %d ; G_3^p is a group: %s' % (
    len(G), len(Gp), len(cen), all(((g[0] + h[0]) % D, (g[1] + h[1]) % D) in set(Gp) for g in Gp for h in Gp)))
bad = sorted(set(min(((g[0] + c[0]) % D, (g[1] + c[1]) % D) for c in cen) for g in G if not pure_ok(g, N)))
print('  elements of G_3 failing the pure condition, modulo the centre:', ['(%d,%d)/12' % g for g in bad])
print('  G_3^p modulo the centre:', sorted(set(min(((g[0] + c[0]) % D, (g[1] + c[1]) % D) for c in cen) for g in Gp)))
for g in ((1, 5), (2, 4), (4, 8), (4, 4), (4, 0), (0, 4)):
    n, h = odd_part(g, D)
    red = min(((g[0] + c[0]) % D, (g[1] + c[1]) % D) for c in cen)
    xc = any((g[0] + c[0] + g[1] + c[1]) % D == 0 for c in cen)
    print('  g = (%d,%d)/12: order %2d, odd part of order %d = (%d,%d)/12, in G_3: %s, pure ok: %s, X-type modulo centre: %s,'
          ' forbids %d of 38 and %d of 108' % (g[0], g[1], order(g, D), n, h[0], h[1], g in G, pure_ok(g, N), xc,
                                              sum(m for q, m in Q38.items() if acts(g, q, D)),
                                              sum(m for q, m in Q108.items() if acts(g, q, D))))
good = [g for g in Gp if all(acts(g, q, D) for q in Q38)]
cl = sorted(set(min(((g[0] + c[0]) % D, (g[1] + c[1]) % D) for c in cen) for g in good))
print('  single elements of G_3^p acting on all 38: %d ; classes modulo centre: %s' % (len(good), cl))
print()
print('PART 4. Cyclic choices that forbid all 38, with and without the pure condition, modulo the centre.')
for N in range(1, 10):
    D = 4 * N; cen = centre(N); G = elements(N)
    good = [g for g in G if all(acts(g, q, D) for q in Q38)]
    goodp = [g for g in good if pure_ok(g, N)]
    def classes(L): return set(min(((g[0] + c[0]) % D, (g[1] + c[1]) % D) for c in cen) for g in L)
    def nx(L): return sum(1 for g in classes(L) if any((g[0] + c[0] + g[1] + c[1]) % D == 0 for c in cen))
    print('  N = %d: classes (mixed only) %2d of which X-type %2d ; with the odd-part pure condition %2d of which X-type %2d' % (
        N, len(classes(good)), nx(good), len(classes(goodp)), nx(goodp)))
print()
print('PART 5. The uniform phase (alpha = beta), the only kind of phase that normalises so(6,4) apart from the centres:')
print('  charge of an operator = A + B. Of the 38: A+B values', sorted(set(q[0] + q[1] for q in Q38)))
for n in (3, 9):
    print('  uniform Z_%d: forbids %d of the 38 ; neutral ones: %s ; forbids %d of the 108 (incl. the (2,2) class: %s)' % (
        n, sum(m for q, m in Q38.items() if (q[0] + q[1]) % n), sorted(q for q in Q38 if (q[0] + q[1]) % n == 0),
        sum(m for q, m in Q108.items() if (q[0] + q[1]) % n), (4 % n) != 0))
print('  any uniform phase: the 38 with A + B = 0 are neutral under ALL uniform phases:',
      sum(m for q, m in Q38.items() if q[0] + q[1] == 0), 'operators', sorted(q for q in Q38 if q[0] + q[1] == 0))
print()
print('PART 6. SU(4N) embedding check (sufficiency for the X-type Z_4N on spin manifolds, simply connected form):')
print('  content (4N,2,1) + (4N-bar,1,2): SU(4N)^3 anomaly = 2 A(4N) - 2 A(4N) = 0 ; SU(2)_L doublets = 4N (even), SU(2)_R'
      ' doublets = 4N (even): no Witten anomaly.')
print('  centre generator exp(2 pi i/4N) on the 4N, inverse on the 4N-bar = exp(2 pi i X/4N) on the fermions.')
print('  (SU(4) x Z_4N)/Z_4 embeds in SU(4N): det(zeta (g x 1_N)) = zeta^(4N) det(g)^N = 1.')
