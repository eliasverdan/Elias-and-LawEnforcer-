# Referee D, item 6.  Holomorphic invariants of Delta in (Sym^2 n) (x) 3 under SU(n) x SO(3), degree d.
# Own method: EXACT INTEGER constant-term extraction (no quadrature, no floats).
#   h_d = character of Sym^d(V), built as the t^d coefficient of prod_w 1/(1 - t w) over the weights w of V
#         (Laurent polynomial in x_1..x_n, z with integer coefficients, stored as a dict);
#   multiplicity of SU(n) x SO(3) trivial = (1/n!)(1/2) CT[ h_d * det^(-2d/n) * prod_{i!=j}(1 - x_i/x_j)
#                                                           * (1 - z)(1 - 1/z) ].
# Also: explicit n = 4 and n = 2 invariants on product directions.
import itertools, math, sys, time
import numpy as np

def poly_mul(p, q):
    r = {}
    for a, ca in p.items():
        for b, cb in q.items():
            k = tuple(x + y for x, y in zip(a, b))
            r[k] = r.get(k, 0) + ca * cb
    return {k: v for k, v in r.items() if v != 0}

def weyl_density(n):
    # prod_{i != j} (1 - x_i/x_j) * (1 - z)(1 - 1/z); exponents tuple (e_1..e_n, ez)
    D = {tuple([0] * (n + 1)): 1}
    for i in range(n):
        for j in range(n):
            if i == j: continue
            e = [0] * (n + 1); e[i] = 1; e[j] = -1
            D = poly_mul(D, {tuple([0] * (n + 1)): 1, tuple(e): -1})
    ez = [0] * (n + 1); ez[n] = 1
    em = [0] * (n + 1); em[n] = -1
    D = poly_mul(D, {tuple([0] * (n + 1)): 1, tuple(ez): -1})
    D = poly_mul(D, {tuple([0] * (n + 1)): 1, tuple(em): -1})
    return D

def count(n, d):
    if (2 * d) % n: return 0
    B = 4 * d + 8                      # base for packing exponents (all x-exponents in [0, 2d]; z in [-d, d])
    def pack(e):                       # e: n x-exponents (>= 0) and z exponent
        k = 0
        for x in e[:-1]: k = k * B + x
        return k * B + (e[-1] + d + 2)
    weights = []
    for i in range(n):
        for j in range(i, n):
            for zz in (-1, 0, 1):
                e = [0] * (n + 1); e[i] += 1; e[j] += 1; e[n] = zz
                # packed shift (z shift without the offset)
                k = 0
                for x in e[:-1]: k = k * B + x
                weights.append(k * B + zz)
    zero = pack([0] * (n + 1))
    h = [dict() for _ in range(d + 1)]
    h[0][zero] = 1
    for w in weights:
        for k in range(1, d + 1):
            src = h[k - 1]; dst = h[k]
            for key, c in src.items():
                nk = key + w
                dst[nk] = dst.get(nk, 0) + c
    hd = h[d]
    D = weyl_density(n)
    m = 2 * d // n
    tot = 0
    for e, c in D.items():
        # need coefficient of x^(m - e_x) z^(-e_z) in h_d
        tgt = [m - e[i] for i in range(n)] + [-e[n]]
        if min(tgt[:-1]) < 0 or abs(tgt[-1]) > d: continue
        tot += c * hd.get(pack(tgt), 0)
    den = math.factorial(n) * 2
    assert tot % den == 0, (n, d, tot)
    return tot // den

print('PART 1. number of holomorphic SU(n) x SO(3) invariants of degree d in Sym^d( Sym^2(C^n) (x) C^3 )   [exact integers]')
cases = [(2, [1, 2, 3, 4, 5, 6]), (3, [3, 6, 9]), (4, [2, 4, 6, 8]), (5, [5, 10]), (6, [3, 6])]
for n, ds in cases:
    for d in ds:
        t0 = time.time()
        c = count(n, d)
        print('   n = %d  d = %2d : %d      (%.1f s)' % (n, d, c, time.time() - t0)); sys.stdout.flush()
print('   (degrees with n not dividing 2d have no invariant by n-ality and are not listed)')
print()

# control of the method: SU(n) invariants of Sym^d(Sym^2 C^n) alone (no SO(3)): must be 1 at d = n (det), 0 at d < n,
# and SO(3) invariants of Sym^d(C^3): 1 for even d (powers of q.q), 0 for odd d.
def count_plain(n, d):
    if (2 * d) % n: return 0
    h = [dict() for _ in range(d + 1)]; h[0][tuple([0] * n)] = 1
    for i in range(n):
        for j in range(i, n):
            for k in range(1, d + 1):
                for key, c in list(h[k - 1].items()):
                    e = list(key); e[i] += 1; e[j] += 1; e = tuple(e)
                    h[k][e] = h[k].get(e, 0) + c
    D = {tuple([0] * n): 1}
    for i in range(n):
        for j in range(n):
            if i == j: continue
            e = [0] * n; e[i] = 1; e[j] = -1
            D = poly_mul(D, {tuple([0] * n): 1, tuple(e): -1})
    m = 2 * d // n; tot = 0
    for e, c in D.items():
        tgt = tuple(m - x for x in e)
        tot += c * h[d].get(tgt, 0)
    assert tot % math.factorial(n) == 0
    return tot // math.factorial(n)
print('CONTROL. SU(n) invariants of Sym^d(Sym^2 C^n) (expected: 1 at d = n, the determinant; 0 below; 1 at 2n)')
for n in (2, 3, 4):
    print('   n = %d : ' % n + ', '.join('d = %d: %d' % (d, count_plain(n, d)) for d in range(1, 2 * n + 1) if (2 * d) % n == 0))
print()

# PART 2: explicit invariants
rng = np.random.default_rng(4711)
def levi(n):
    e = np.zeros((n,) * n)
    for p in itertools.permutations(range(n)):
        s = 1
        for i in range(n):
            for j in range(i + 1, n):
                if p[i] > p[j]: s = -s
        e[p] = s
    return e
e4 = levi(4); e2 = levi(2)
def Dpol4(A, B, C, E): return np.einsum('abcd,efgh,ae,bf,cg,dh->', e4, e4, A, B, C, E, optimize=True)
def I4(R, L): return sum(Dpol4(R[i], R[i], L[j], L[j]) for i in range(3) for j in range(3))
def rs(n): M = rng.normal(size=(3, n, n)) + 1j * rng.normal(size=(3, n, n)); return (M + M.transpose(0, 2, 1)) / 2
def rsu(n):
    H = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); H = H + H.conj().T; H -= np.trace(H) / n * np.eye(n)
    w, v = np.linalg.eigh(H); return (v * np.exp(1j * w)) @ v.conj().T
def rso3():
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3))); return Q * np.sign(np.linalg.det(Q))
act = lambda R, U, O: np.einsum('ij,ab,jbc,dc->iad', O, U, R, U)
R, L = rs(4), rs(4); U = rsu(4); O1, O2 = rso3(), rso3()
print('PART 2. explicit n = 4:  I(R,L) = sum_ij D(R_i,R_i,L_j,L_j),  D = eps eps M M M M')
print('   invariance of I(R,R): %.1e ;  of I(R,L) under SU(4) x SO(3)_R x SO(3)_L: %.1e'
      % (abs(I4(act(R, U, O1), act(R, U, O1)) / I4(R, R) - 1), abs(I4(act(R, U, O1), act(L, U, O2)) / I4(R, L) - 1)))
M = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); M = M + M.T
q = rng.normal(size=3) + 1j * rng.normal(size=3)
Rp = np.einsum('i,ab->iab', q, M)
print('   product direction R = q (x) M:  I/(24 det M (q.q)^2) = %.12f %+.1e i' %
      ((I4(Rp, Rp) / (24 * np.linalg.det(M) * (q @ q) ** 2)).real, (I4(Rp, Rp) / (24 * np.linalg.det(M) * (q @ q) ** 2)).imag))
qn = np.array([1, 1j, 0])
print('   null q = (1, i, 0) (q.q = 0):  |I| = %.1e' % abs(I4(np.einsum('i,ab->iab', qn, M), np.einsum('i,ab->iab', qn, M))))
# other symmetric SO(3) contractions give the same invariant? compare sum_ij D(R_i,R_j,R_i,R_j) (must be equal: D symmetric)
alt = sum(Dpol4(R[i], R[j], R[i], R[j]) for i in range(3) for j in range(3))
print('   sum_ij D(R_i,R_j,R_i,R_j) / sum_ij D(R_i,R_i,R_j,R_j) = %.12f (D is totally symmetric: same invariant)' % (alt / I4(R, R)).real)
# exchange symmetry of I(R,L): I(R,L) vs I(L,R)
print('   I(L,R)/I(R,L) = %.12f   (R^2L^2 is mapped to +itself by the bare exchange R <-> L)' % (I4(L, R) / I4(R, L)).real)
# second candidate contraction for R^2 L^2: sum_ij D(R_i, L_j, R_i, L_j) is the same by symmetry of D;
# mixed-index contraction needs an SO(3)_R x SO(3)_L invariant: only delta_R delta_L. So R^2L^2 unique of this kind.
