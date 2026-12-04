# PROP check, part A (attack 7 and part of 1): holomorphic invariants of Delta in (Sym^2 n, 1, 3) under
# SU(n) x SO(3), by exact Weyl integration on a uniform torus grid (trigonometric polynomials, no aliasing);
# explicit n = 4 invariants R^4, R^2 L^2, their phases, the product-direction formula, and the action of a
# generalised parity P' = P exp(i pi X/(4N)).   Own code, numpy only.
import numpy as np, itertools, math
rng = np.random.default_rng(20261113)

def count_invariants(n, d):
    """number of SU(n) x SO(3) invariants in Sym^d( Sym^2(C^n) (x) C^3 )"""
    M = 2 * d + 2 * n - 1                      # > max |exponent| of the integrand in each of the n-1 angles
    Mp = d + 3                                 # SO(3) angle: exponents up to d + 1
    th = 2 * np.pi * np.arange(M) / M
    ps = 2 * np.pi * np.arange(Mp) / Mp
    grids = np.meshgrid(*([th] * (n - 2)), ps, indexing='ij') if n > 2 else [ps]
    tot = 0.0
    for a0 in th:                              # chunk over the first angle
        if n > 2:
            angs = [np.full(grids[0].shape, a0)] + list(grids[:-1])
        else:
            angs = [np.full(grids[0].shape, a0)]
        psi = grids[-1]
        angs.append(-sum(angs))                # theta_n = -sum
        x = [np.exp(1j * a) for a in angs]
        weyl = np.ones_like(psi, dtype=complex)
        for i in range(n):
            for j in range(i + 1, n):
                weyl = weyl * abs(x[i] - x[j]) ** 2
        weyl = weyl * (1 - np.cos(psi))        # SO(3) Weyl measure, normalised below
        p = []
        for k in range(1, d + 1):
            s1 = sum(xi ** k for xi in x); s2 = sum(xi ** (2 * k) for xi in x)
            chi_sym2 = (s1 * s1 + s2) / 2
            chi3 = 1 + 2 * np.cos(k * psi)
            p.append(chi_sym2 * chi3)
        h = [np.ones_like(psi, dtype=complex)]
        for m in range(1, d + 1):
            h.append(sum(p[k - 1] * h[m - k] for k in range(1, m + 1)) / m)
        tot += np.sum(h[d] * weyl)
    tot = tot / (M ** (n - 1) * Mp) / math.factorial(n)
    return tot

print('A1. HOLOMORPHIC INVARIANTS of Delta in (Sym^2 n, 1, 3), degree d, under SU(n) x SO(3)   [exact quadrature]')
print('    n-ality allows d only in multiples of n/gcd(n,2).')
for n, ds in ((2, (1, 2)), (3, (3, 6)), (4, (2, 4)), (5, (5, 10)), (6, (3, 6))):
    for d in ds:
        v = count_invariants(n, d)
        print('    n = %d  d = %2d : %10.6f %+.1e i' % (n, d, v.real, v.imag))
print('    reading: n even -> none at d = n/2, exactly one at d = n (polarised determinant with the symmetric SO(3)')
print('    tensor); n odd -> none at d = n; the first invariants are at d = 2n.')
print()

# explicit n = 4 objects
eps = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]: s = -s
    eps[p] = s
def D(M1, M2, M3, M4): return np.einsum('abcd,efgh,ae,bf,cg,dh->', eps, eps, M1, M2, M3, M4, optimize=True)
def I4(R, L=None):
    L = R if L is None else L
    return sum(D(R[i], R[i], L[j], L[j]) for i in range(3) for j in range(3))
def rsym():
    M = rng.normal(size=(3, 4, 4)) + 1j * rng.normal(size=(3, 4, 4)); return (M + M.transpose(0, 2, 1)) / 2
def rsu(n):
    H = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); H = H + H.conj().T; H -= np.trace(H) / n * np.eye(n)
    w, v = np.linalg.eigh(H); return (v * np.exp(1j * w)) @ v.conj().T
def rso3():
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3))); return Q * np.sign(np.linalg.det(Q))
act = lambda R, U, O: np.einsum('ij,ab,jbc,dc->iad', O, U, R, U)
R, L = rsym(), rsym(); U = rsu(4); O1, O2 = rso3(), rso3()
print('A2. n = 4 explicit invariants (random point, random SU(4) x SO(3)_R x SO(3)_L element)')
print('    R^4   : relative change %.1e' % (abs(I4(act(R, U, O1)) - I4(R)) / abs(I4(R))))
print('    R^2L^2: relative change %.1e' % (abs(I4(act(R, U, O1), act(L, U, O2)) - I4(R, L)) / abs(I4(R, L))))
c = np.exp(0.731j); cl = np.exp(-1.13j)
print('    R -> chi R: R^4 -> chi^4 R^4: %.1e ;  R^2L^2 -> chi_R^2 chi_L^2: %.1e'
      % (abs(I4(c * R) - c ** 4 * I4(R)) / abs(I4(R)), abs(I4(c * R, cl * L) - c ** 2 * cl ** 2 * I4(R, L)) / abs(I4(R, L))))
M = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); M = M + M.T; q = rng.normal(size=3) + 1j * rng.normal(size=3)
Rp = np.einsum('i,ab->iab', q, M)
print('    product direction R = q (x) M: R^4 / (24 det M (q.q)^2) = %.12f  (so "det M times (q.q)^2")'
      % (I4(Rp) / (24 * np.linalg.det(M) * (q @ q) ** 2)).real)
print('    a single det(R_i) is NOT SO(3)_R invariant: |det(R_1) - det((O R)_1)|/|det R_1| = %.2f'
      % (abs(np.linalg.det(R[0]) - np.linalg.det(act(R, np.eye(4), O1)[0])) / abs(np.linalg.det(R[0]))))
print()
print('A3. GENERALISED PARITY  P\' = P exp(i pi X/(4N)):  R -> e^{2 i pi/(4N)} L,  L -> e^{2 i pi/(4N)} R   (X(R) = X(L) = 2)')
for N in (1, 2, 3, 4):
    z = np.exp(2j * np.pi / (4 * N))
    r_rl = I4(z * L, z * R) / I4(R, L)        # image of R^2L^2 evaluated, relative to R^2L^2
    r_r4 = I4(z * L) / I4(L)                  # R^4 -> (phase) L^4
    sq = z * z                                # P'^2 on Delta
    print('    N = %d: R^2L^2 -> (%+.3f%+.3fi) R^2L^2 ;  R^4 -> (%+.3f%+.3fi) L^4 ;  P\'^2 acts on Delta by e^{2 pi i %d/%d},'
          ' on R^4 by (%+.3f%+.3fi)' % (N, r_rl.real, r_rl.imag, r_r4.real, r_r4.imag, 1, 2 * N, (sq ** 4).real, (sq ** 4).imag))
print('    reading: at N = 2 the generalised parity maps R^2L^2 to MINUS itself (coefficient forced to zero) and ties')
print('    eps_L = -eps_R; at N = 1 it acts trivially on the X = 8 terms; P\'^2 is the Z_4N generator (mixed-anomaly-free).')
print('    Instanton cross-check (two sectors L + anti-SU(4) and anti-R + SU(4) for R^2L^2 at N = 2):')
for thsum in (0.0, np.pi):
    for th4 in (0.0, np.pi):
        amp = 1 + np.exp(-1j * (thsum - 2 * th4))
        print('      theta_L + theta_R = %.2f, theta_4 = %.2f : |1 + e^{-i(theta_L+theta_R-2 theta_4)}| = %.3f' % (thsum, th4, abs(amp)))
