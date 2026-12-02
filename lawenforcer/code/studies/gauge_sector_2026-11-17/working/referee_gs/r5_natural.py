"""Referee check of NOTE sections 5 and 6. Weight multisets of S+ and S- by dynamic programming over weight pairs
(no enumeration of 2^n sign vectors, so large field spaces are possible).
Run: py -3.11 r5_natural.py > r5_natural_output.txt
"""
from collections import Counter
from itertools import product

def spin(pairs):
    """pairs: list of integer weight vectors mu_j (one per real 2-plane). Returns Counters of doubled weights of S+, S-."""
    r = len(pairs[0])
    st = {(tuple([0] * r), 0): 1}
    for mu in pairs:
        nx = Counter()
        for (w, par), c in st.items():
            nx[(tuple(a + b for a, b in zip(w, mu)), par)] += c
            nx[(tuple(a - b for a, b in zip(w, mu)), 1 - par)] += c
        st = nx
    P = Counter(); M = Counter()
    for (w, par), c in st.items():
        (P if par == 0 else M)[w] += c
    return P, M

neg = lambda w: tuple(-x for x in w)
selfc = lambda C: all(C[w] == C.get(neg(w), 0) for w in C)
def cubic0(C):
    r = len(next(iter(C)))
    return all(sum(m * w[i] * w[j] * w[k] for w, m in C.items()) == 0 for i in range(r) for j in range(i, r) for k in range(j, r))
def lin0(C):
    r = len(next(iter(C)))
    return all(sum(m * w[i] for w, m in C.items()) == 0 for i in range(r))

def rep(name, pairs):
    P, M = spin(pairs)
    nz = sum(1 for mu in pairs if not any(mu))
    n = 2 * len(pairs)
    print(f"  {name:62s} dim V={n:3d} (mod 4: {n % 4}) zero pairs={nz:2d} dim S+=2^{len(pairs)-1:<3d} S+=S-: {str(P == M):5s} "
          f"self-conj: {str(selfc(P)):5s} lin/cubic zero: {lin0(P)}/{cubic0(P)}")
    return P, M

z = lambda r, k=1: [tuple([0] * r)] * k

print("A. The note's nine cases, recomputed")
su3_roots = [(2, -1), (-1, 2), (1, 1)]; su3_adj = su3_roots + z(2); tri = [(1, 0), (-1, 1), (0, -1)]
rep("SU(3) vectors + triplet", 4 * su3_adj + tri)
rep("SU(3) vectors + triplet + neutral pair", 4 * su3_adj + tri + z(2))
rep("SU(3) vectors + triplet + graviton", 4 * su3_adj + tri + z(2, 5))
rep("SU(3) vectors + two triplets", 4 * su3_adj + 2 * tri)
ew = [(2, 0), (0, 0)]; dbl = [(1, 1), (-1, 1)]
rep("SU(2)xU(1) vectors + doublet", 4 * ew + dbl)
rep("SU(2)xU(1) graviton + vectors + doublet", 4 * ew + dbl + z(2, 5))
rep("SU(2)xU(1) vectors + doublet + charged singlet", 4 * ew + dbl + [(0, 2)])
rep("SU(2)xU(1) graviton + vectors + doublet + singlet", 4 * ew + dbl + [(0, 2)] + z(2, 5))
rep("U(1)^2 two photons + scalar (1,3)   [(8,2)]", z(2, 4) + [(1, 3)])

print("\nB. Harder cases")
# G2 in simple-root coordinates (a1 short, a2 long)
g2_short = [(1, 0), (1, 1), (2, 1)]; g2_long = [(0, 1), (3, 1), (3, 2)]
g2_adj = g2_short + g2_long + z(2)                       # 14 real = 6 root pairs + 1 zero pair
rep("G2 vectors + two real 7s", 4 * g2_adj + 2 * g2_short + z(2))
rep("G2 vectors + complex 7 x3 (42 real)", 4 * g2_adj + 6 * g2_short + z(2, 3))
rep("G2 two real 7s only, no vectors (zero pair from the 7s)", 2 * g2_short + z(2))
# Sp(4): long roots 2e_i, short +-e1+-e2; 4 = +-e1, +-e2; 5 = +-e1+-e2, 0
sp4_adj = [(2, 0), (0, 2), (1, 1), (1, -1)] + z(2)
four = [(1, 0), (0, 1), (1, 0), (0, 1)]                  # complex 4 as 8 real
rep("Sp(4) vectors + complex 4 + neutral pair", 4 * sp4_adj + four + z(2))
rep("Sp(4) vectors + complex 4 x3 + two real 5s", 4 * sp4_adj + 3 * four + 2 * [(1, 1), (1, -1)] + z(2))
# SU(3) x SU(2) with bifundamental (3,2), plus a colour triplet: rank 3 coordinates (su3 Dynkin, 2T3)
a3 = [r + (0,) for r in su3_roots] + z(3); a2 = [(0, 0, 2)]
bif = [t + (s,) for t in tri for s in (1, -1)]
tr3 = [t + (0,) for t in tri]
V = 4 * (a3 + a2) + z(3, 2) + bif + tr3                 # 4 su(2) Cartan components = 2 zero pairs
rep("SU(3)xSU(2) vectors + (3,2) + (3,1)", V)
rep("SU(3)xSU(2) vectors + (3,2) + (3,1) + graviton", V + z(3, 5))
# SU(3)xSU(3) with (3,3bar)
b3 = [(0, 0) + r for r in su3_roots] + z(4); a3b = [r + (0, 0) for r in su3_roots] + z(4)
bif33 = [t + neg(u) for t in tri for u in tri]
rep("SU(3)xSU(3) vectors + (3,3bar) + (3,1)", 4 * (a3b + b3) + bif33 + [t + (0, 0) for t in tri])
# Standard Model: 12 vectors, Higgs doublet, with and without the graviton; coordinates (su3 Dynkin, 2T3, 6Y)
sm = 4 * ([r + (0, 0) for r in su3_roots] + z(4) + [(0, 0, 2, 0)]) + z(4, 4) + [(0, 0, 1, 3), (0, 0, -1, 3)]
rep("Standard Model 12 vectors + Higgs (40,12)", sm)
rep("Standard Model graviton + 12 vectors + Higgs (46,16)", sm + z(4, 5))
# Pati-Salam with its 21 vectors and one extra scalar pair to make the dimension even (q odd: needs odd c)
print("  [Pati-Salam (69+c,25): rank 94+c; c = 0 gives rank 94 = 2 mod 4, p and q odd -> self-dual under K]")

print("\nC. Sharpness: no zero weight of the torus on V  <=>  S+ and S- differ; then for dim V = 2 mod 4 S+ is complex")
rep("SO(10) on ten scalars (weights e_i)", [tuple(int(i == j) for j in range(5)) for i in range(5)])
rep("SU(5) on a complex 5 (ten real scalars)", [(1, 0, 0, 0), (-1, 1, 0, 0), (0, -1, 1, 0), (0, 0, -1, 1), (0, 0, 0, -1)])
rep("U(1) with five charged scalars 1,1,1,1,3", [(1,), (1,), (1,), (1,), (3,)])
rep("U(1) with charges 1,1,1,1,3 + one neutral pair (dim 12)", [(1,), (1,), (1,), (1,), (3,), (0,)])
rep("U(1), charges 1,2,3,4,5,6,7 (dim 14)", [(q,) for q in range(1, 8)])
rep("U(1), charges 1..6 + neutral pair (dim 14)", [(q,) for q in range(1, 7)] + [(0,)])
rep("SU(2) with 3 doublet scalars + nothing (dim 12)", [(1,)] * 6)
rep("SU(3) on a complex triplet only (dim 6)", tri)
rep("U(1) photon + 3 charged scalars (dim 10) natural", z(1, 2) + [(1,), (2,), (3,)])
rep("U(1) photon CHARGED 5,7 + 3 charged scalars (sec. 5 style)", [(5,), (7,)] + [(1,), (2,), (3,)])

print("\nD. Self-conjugate is not the same as 'a mass term exists': SU(2), scalars only, exactly one neutral pair")
print("   irreducible content of S+ and number of symmetric invariant forms; a pseudoreal irreducible occurring once has none")
def su2_pairs(spins2):                                   # list of 2j; integer spin: real (2j+1); half-integer: complex, as real 2(2j+1)
    out = []; zeros = 0
    for t in spins2:
        ws = list(range(t, -t - 1, -2))
        if t % 2 == 0:
            out += [(w,) for w in ws if w > 0]; zeros += 1
        else:
            out += [(abs(w),) for w in ws]
    assert zeros % 2 == 0
    return out + [(0,)] * (zeros // 2), zeros
found = 0
for combo in [(2, 2), (2, 4), (4, 4), (2, 2, 1), (2, 4, 1), (2, 2, 3), (2, 4, 1, 1), (2, 6), (2, 6, 1), (4, 6), (2, 4, 3), (4, 4, 1), (2, 2, 1, 1, 1), (6, 6, 1), (2, 8), (4, 8, 1)]:
    pairs, zeros = su2_pairs(combo)
    n = 2 * len(pairs)
    P, M = spin(pairs)
    cnt = {w[0] // 2: c for w, c in P.items()}            # 2*T3 -> multiplicity (doubled weights are 2*(2 T3))
    assert all(w[0] % 2 == 0 for w in P)
    mult = {t: cnt.get(t, 0) - cnt.get(t + 2, 0) for t in sorted(cnt) if t >= 0}
    mult = {t: m for t, m in mult.items() if m}
    symm = sum(m * (m + 1) // 2 if t % 2 == 0 else m * (m - 1) // 2 for t, m in mult.items())
    lone = [t for t, m in mult.items() if t % 2 == 1 and m == 1]
    print(f"   scalars 2j={combo}: dim V={n}, zero pairs={zeros // 2}, S+ irreducibles {{2j: mult}}={mult}, symmetric invariants={symm}, unpaired pseudoreal: {lone}")
print("\nE. With two or more zero pairs every weight multiplicity of S+ is even, hence every irreducible multiplicity is even")
for name, pairs in (("SU(3) vectors + triplet", 4 * su3_adj + tri), ("G2 vectors + two 7s", 4 * g2_adj + 2 * g2_short + z(2)),
                    ("SU(2)xU(1) vectors + doublet", 4 * ew + dbl)):
    P, M = spin(pairs)
    nz = sum(1 for mu in pairs if not any(mu))
    from math import gcd
    from functools import reduce
    print(f"   {name}: zero pairs {nz}, gcd of all weight multiplicities of S+ = {reduce(gcd, P.values())} (>= 2^(zero pairs-1) = {2 ** (nz - 1)})")

print("\nF. Section 5 arithmetic")
sol = [(a, b, c) for a in range(8) for b in range(600) for c in range(80)
       if b == (6 * a + 3 * b + c) * (6 * a + 3 * b + c - 1) // 2 + (4 * a + b) * (4 * a + b - 1) // 2]
print("   b = dim so(p) + dim so(q), a<8, b<600, c<80:", sol)
print("   Pati-Salam a=1, b=21: (p,q) =", (6 + 63, 4 + 21), "+ (c,0)")
first = None
for n in range(10, 80, 4):
    for a in range(0, 20):
        q = 4 * a + 8; p = n - q
        c = p - 6 * a - 24
        if c >= 0 and p % 2 == 0 and first is None:
            first = (n, p, q, a, c)
print("   smallest rank with b = 8, p and q even, rank = 2 mod 4: (rank, p, q, a, c) =", first)
