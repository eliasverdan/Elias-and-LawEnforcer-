"""Closure check (17 Nov 2026, exploratory, NOT registered): can the gauge bosons' own field space be part of the
internal space?  Free theory of a gravitons, b Maxwell fields, c scalars: signature (p,q) = (6a+3b+c, 4a+b).
Closure: the b vector fields gauge a compact subgroup H of K = Spin(p) x Spin(q) with dim H = b, and the half-spin
module S is chiral (no mass term) and anomaly-free for H.
Run: py -3.11 gs_closure.py > gs_closure_output.txt
"""
import itertools, random
random.seed(20261122)

print("PART 1: full closure, every generator of K gauged by one of the theory's own vector fields (b = dim K)")
sol = []
for a in range(0, 6):
    for b in range(0, 400):
        for c in range(0, 60):
            p, q = 6 * a + 3 * b + c, 4 * a + b
            if b == p * (p - 1) // 2 + q * (q - 1) // 2:
                sol.append((a, b, c, p, q))
print("   solutions (a, b, c, p, q) in a <= 5, b < 400, c < 60:", sol)
print("   [hand: p >= 3b gives dim so(p) >= 3b(3b-1)/2 > b for b >= 1, so b = 0 and p, q <= 1]")

print("\nPART 2: necessary conditions for S to be complex under any H in K: p, q even and p+q = 2 mod 4; rank <= 22")
cands = []
for n in range(2, 23):
    for q in range(0, n + 1):
        p = n - q
        if p % 2 or q % 2 or n % 4 != 2 or n < 10:
            continue
        for a in range(0, q // 4 + 1):
            b = q - 4 * a
            c = p - 6 * a - 3 * b
            if c >= 0 and b >= 1:
                cands.append((n, p, q, a, b, c))
for r in cands:
    print("   rank %2d (%2d,%2d): gravitons %d, Maxwell %d, scalars %d   -> H of dimension %d" % (r + (r[4],)))

def half(r):
    return [w for w in itertools.product((1, -1), repeat=r) if sum(1 for x in w if x < 0) % 2 == 0]

def torus_check(p, q, b, trials=20):
    """H = U(1)^b with random integer generators in the Cartan of so(p)+so(q) (= Cartan of so(p+q), p, q even).
    Charges are doubled (weights +-1). Returns (#trials chiral, #trials anomaly-free)."""
    r = (p + q) // 2
    W = half(r)
    chiral = anom = 0
    for _ in range(trials):
        gens = [[random.randint(-9, 9) for _ in range(r)] for _ in range(b)]
        Q = [tuple(sum(g[i] * w[i] for i in range(r)) for g in gens) for w in W]
        cnt = {}
        for x in Q:
            cnt[x] = cnt.get(x, 0) + 1
        # a mass term needs two states of opposite charge (two distinct states, or one state of charge zero)
        mass = any(tuple(-y for y in x) in cnt for x in cnt)
        chiral += not mass
        lin = all(sum(x[i] for x in Q) == 0 for i in range(b))
        cub = all(sum(x[i] * x[j] * x[k] for x in Q) == 0
                  for i in range(b) for j in range(i, b) for k in range(j, b))
        anom += lin and cub
    return chiral, anom

print("\nPART 3: abelian closure H = U(1)^b, 20 random integer embeddings each (rank <= 18)")
for (n, p, q, a, b, c) in cands:
    if n <= 18 and b <= n // 2:
        ch, an = torus_check(p, q, b)
        print(f"   ({p},{q}) a={a} b={b} c={c}: chiral in {ch}/20, anomaly-free in {an}/20, spinor dimension {2 ** (n // 2 - 1)}")
print("   control, one U(1) in so(6)+so(4) on the 16 (the Maxwell + Kalb-Ramond reading of (6,4)):", torus_check(6, 4, 1))
print("   control, rank 6 (anomalous by Test MM):", torus_check(4, 2, 1))

print("\nPART 4: Pati-Salam with its own 21 vector fields counted: (p,q) = (6+63+c, 4+21)")
print("   q = 25 is odd for every c, so S is self-dual under K; dim H = 21 is odd, and Part 2 needs b even.")
print("   Smallest closure with a graviton in the list above:",
      min((r for r in cands if r[3] >= 1), default=None))
