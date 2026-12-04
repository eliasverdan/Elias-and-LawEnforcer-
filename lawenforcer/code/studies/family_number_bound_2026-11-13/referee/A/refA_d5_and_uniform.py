# Referee A, script 6. Two small checks.
# (1) The X = +-8 invariants R^4, R^2 L^2, L^4 at the D5 direction: value, gradient, Hessian (REPORT_NMIN s.5).
#     Own construction: mixed discriminant  D(A,B,C,E) = eps_abcd eps_efgh A_ae B_bf C_cg E_dh  of symmetric 4x4
#     matrices; R = (R_1,R_2,R_3) an SO(3)_R vector of symmetric matrices; I_RRRR = sum_ij D(R_i,R_i,R_j,R_j), etc.
# (2) Which UNIFORM phases (alpha = beta; the only phases besides the centres that normalise so(6,4)) pass the
#     anomaly conditions, for N = 1..9, and what they forbid.
import numpy as np, itertools
from math import gcd
rng = np.random.default_rng(11)
eps = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]: s = -s
    eps[p] = s
def D(A, B, C, E):
    return np.einsum('abcd,efgh,ae,bf,cg,dh->', eps, eps, A, B, C, E)
def I4(Rv, Lv, kind):
    tot = 0
    for i in range(3):
        for j in range(3):
            if kind == 'RRRR': tot += D(Rv[i], Rv[i], Rv[j], Rv[j])
            if kind == 'RRLL': tot += D(Rv[i], Rv[i], Lv[j], Lv[j])
            if kind == 'LLLL': tot += D(Lv[i], Lv[i], Lv[j], Lv[j])
    return tot
def randsym():
    a = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); return (a + a.T) / 2
def randU(n):
    q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    q = q @ np.diag(np.exp(-1j * np.angle(np.diag(r))))
    return q / np.linalg.det(q) ** (1 / n)
def randO3():
    q, r = np.linalg.qr(rng.normal(size=(3, 3))); q = q @ np.diag(np.sign(np.diag(r)))
    return q * np.linalg.det(q)
Rv = [randsym() for _ in range(3)]; Lv = [randsym() for _ in range(3)]
U = randU(4); O = randO3(); O2 = randO3()
Rg = [sum(O[i, j] * (U @ Rv[j] @ U.T) for j in range(3)) for i in range(3)]
Lg = [sum(O2[i, j] * (U @ Lv[j] @ U.T) for j in range(3)) for i in range(3)]
print('(1) invariance under random SU(4) x SO(3)_L x SO(3)_R (relative change):')
for k in ('RRRR', 'RRLL', 'LLLL'):
    a, b = I4(Rv, Lv, k), I4(Rg, Lg, k)
    print('    %s: %.1e   (value %.3f%+.3fi)' % (k, abs(a - b) / abs(a), a.real, a.imag))
M = np.zeros((4, 4), complex); M[3, 3] = 1
v = np.array([1, 1j, 0]) / np.sqrt(2)          # null SO(3) vector (T_3R eigenvector)
R0 = [M * v[i] for i in range(3)]; L0 = [np.zeros((4, 4), complex)] * 3
print('    D5 direction: R = e4 e4^T (x) v, v.v = %.1e, norm^2 = %.3f' % (abs(v @ v), sum(np.sum(np.abs(r) ** 2) for r in R0)))
ts = np.array([-2, -1, 0, 1, 2], float)
print('    Taylor coefficients c0..c4 of I(R0 + t dR, t dL), max over 20 random complex unit fluctuations:')
for k in ('RRRR', 'RRLL', 'LLLL'):
    mx = np.zeros(5)
    for trial in range(20):
        dR = [randsym() for _ in range(3)]; dL = [randsym() for _ in range(3)]
        nrm = np.sqrt(sum(np.sum(np.abs(x) ** 2) for x in dR + dL))
        dR = [x / nrm for x in dR]; dL = [x / nrm for x in dL]
        vals = np.array([I4([R0[i] + t * dR[i] for i in range(3)], [t * dL[i] for i in range(3)], k) for t in ts])
        c = np.linalg.solve(np.vander(ts, 5, increasing=True).astype(complex), vals)
        mx = np.maximum(mx, np.abs(c))
    print('    %s: c0 %.1e  c1 %.1e  c2 %.1e  c3 %.1e  c4 %.1e' % ((k,) + tuple(mx)))
h = [np.eye(4) / 2, np.zeros((4, 4)), np.zeros((4, 4))]
print('    R = (1/2) 1_4 (x) (1,0,0): norm^2 = %.3f, I_RRRR = %.4f' % (sum(np.sum(np.abs(r) ** 2) for r in h), I4(h, L0, 'RRRR').real))
print()

Q = {(-4, -4): 16, (-2, -2): 38, (0, 0): 83, (2, 2): 38, (4, 4): 16, (-6, -2): 2, (-4, 0): 3, (-2, -6): 2, (-2, 2): 6,
     (0, -4): 3, (0, 4): 3, (2, -2): 6, (2, 6): 2, (4, 0): 3, (6, 2): 2, (-8, 0): 1, (-4, 4): 1, (0, -8): 1, (0, 8): 1,
     (4, -4): 1, (8, 0): 1}
Q38 = {q: m for q, m in Q.items() if q[0] != q[1]}
def pure_ok_odd(n, charges):
    if n == 1: return True
    c = (n * n + 3) // 4
    return sum(m * (s ** 3 - c * s) for s, m in charges) % (6 * n) == 0 and sum(m * s for s, m in charges) % n == 0
print('(2) UNIFORM phases exp(2 pi i j/4N) on all 16N Weyl fermions (mixed conditions hold for every j).')
print('    They are scalars on the 16, so they normalise so(6,4). Pure condition (GEM 4.7) on the odd part:')
for N in range(1, 10):
    Dn = 4 * N
    okj = []
    for j in range(Dn):
        n = Dn // gcd(j, Dn); two = 1
        while n % 2 == 0: n //= 2; two *= 2
        if n == 1: okj.append(j); continue
        e = two * pow(two, -1, n); s = ((j * e) % Dn) * n // Dn
        if pure_ok_odd(n, [(s % n, 16 * N)]): okj.append(j)
    # modulo the gauge centre: uniform elements in the centre are j = 0, 2N (c_L c_R) ; j = N, 3N are not uniform-central
    nontriv = [j for j in okj if (2 * j) % Dn != 0]     # acts on charge (1,1), i.e. on Phi
    f38 = sum(m for q, m in Q38.items() if any(((q[0] + q[1]) * j) % Dn for j in okj))
    print('    N = %d: uniform elements passing: %2d of %2d ; acting non-trivially on some quartic: %s ; of the 38 they can'
          ' forbid: %d (the 14 with A + B = 0 never)' % (N, len(okj), Dn, any(((2 + 2) * j) % Dn for j in okj), f38))
