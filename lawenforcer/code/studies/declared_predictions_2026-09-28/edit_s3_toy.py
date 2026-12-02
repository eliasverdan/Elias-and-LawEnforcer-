"""edit_s3_toy.py -- agent "editor", 28 Sep 2026 (pre-freeze drafting aid for protocol_v2.txt S3(c); not a frozen test).

Question. Is the reformulated S3(c) (tree-level theta-bar from the light-doublet reduction in units w = 1) numerically
decidable in double precision, and what does it return for the entry structures of the 4 x 4 doublet mass matrix?

Set-up (the parametrisation frozen in protocol_v2.txt S3(c)):
  doublets h = (h1, h2) from Phi, (h3, h4) from the colour-singlet part of Sigma(15,2,2), all with Y = +1/2;
  PQ charges (+2, -2, +2, -2) (Phi and Sigma carry the Dirac-block charge -2; h1 ~ phi1^*, h2 ~ phi2);
  CC mass matrices in LR notation: M_u = (Y_u h1* + Y_d h2* + Y15u h3* + Y15d h4*)/2,
                                   M_d = (Y_u h2 + Y_d h1 + Y15u h4 + Y15d h3)/2 (quark colour factor absorbed);
  Yukawas random Hermitian 3 x 3 (P), entries uniform in [-1, 1] (real and imaginary parts);
  M^2 = 4 x 4 Hermitian, entries uniform in [-1, 1]; the light doublet is the null vector after the declared tuning
  (the (1,1) entry, the Tr(Phi^dag Phi) mass, is shifted so that the smallest eigenvalue is zero); samples whose
  second-smallest eigenvalue is below 0.01 or that have a negative eigenvalue after the shift are redrawn.
Entry structures:
  S-CLOSED-REAL : PQ-CLOSED with every off-diagonal entry real ((1,2) soft, (1,3), (2,4) real; others 0)
                  [the draft's D3 assumption];
  S-CLOSED-P    : PQ-CLOSED with (1,2) real (soft term, no Delta: P maps it to its conjugate) and (1,3), (2,4) complex
                  (Tr_2(Phi^dag Sigma^a) X^a_R with X_R = Delta_R^dag T^a Delta_R: P maps it to the conjugate of the
                  Delta_L operator, so its coefficient is not forced real) [editor's derivation];
  S-OPEN        : PQ-OPEN: every off-diagonal entry present, complex except the soft parts;
  S-CLOSED-NOSIG: PQ-CLOSED with Sigma decoupled ((1,3), (2,4) = 0): only Phi (control).
Output: max and median of dist(theta-bar, {0, pi}) per structure, the fraction above 1e-6, and the null-vector residual.
"""
import numpy as np

rng = np.random.default_rng(20260928)


def herm(n=3):
    A = rng.uniform(-1, 1, (n, n)) + 1j * rng.uniform(-1, 1, (n, n))
    return (A + A.conj().T) / 2


def u(c=False):
    return rng.uniform(-1, 1) + (1j * rng.uniform(-1, 1) if c else 0.0)


def sample(struct):
    for _ in range(1000):
        M = np.zeros((4, 4), complex)
        for a in range(4):
            M[a, a] = rng.uniform(0.2, 1.2)          # positive heavy masses before tuning (units w^2 = 1)
        def put(i, j, val):
            M[i, j] += val
            M[j, i] += np.conj(val)
        if struct == 'S-CLOSED-REAL':
            put(0, 1, 0.3 * u()); put(0, 2, 0.3 * u()); put(1, 3, 0.3 * u())
        elif struct == 'S-CLOSED-P':
            put(0, 1, 0.3 * u()); put(0, 2, 0.3 * u(True)); put(1, 3, 0.3 * u(True))
        elif struct == 'S-OPEN':
            put(0, 1, 0.3 * u() + 0.3 * u(True)); put(0, 2, 0.3 * u(True)); put(1, 3, 0.3 * u(True))
            put(0, 3, 0.3 * u(True)); put(1, 2, 0.3 * u(True)); put(2, 3, 0.3 * u() + 0.3 * u(True))
        elif struct == 'S-CLOSED-NOSIG':
            put(0, 1, 0.3 * u())
        # declared tuning: shift the Tr(Phi^dag Phi) mass (entries (1,1) and (2,2) equally) so the lowest eigenvalue is 0
        P = np.diag([1.0, 1.0, 0.0, 0.0])
        lo, hi = -5.0, 5.0
        f = lambda s: np.linalg.eigvalsh(M - s * P)[0]
        if f(lo) < 0 or f(hi) > 0:
            continue
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid) > 0:
                lo = mid
            else:
                hi = mid
        Mt = M - lo * P
        ev, V = np.linalg.eigh(Mt)
        if ev[1] < 0.01:
            continue
        c = V[:, 0]
        res = np.linalg.norm(Mt @ c)
        c = c * np.exp(-1j * np.angle(c[np.argmax(np.abs(c))]))  # hypercharge phase fixed
        return c, res
    raise RuntimeError('no sample')


def theta_bar(c, Ys):
    Yu, Yd, Y15u, Y15d = Ys
    h1, h2, h3, h4 = c
    Mu = (Yu * np.conj(h1) + Yd * np.conj(h2) + Y15u * np.conj(h3) + Y15d * np.conj(h4)) / 2
    Md = (Yu * h2 + Yd * h1 + Y15u * h4 + Y15d * h3) / 2
    th = np.angle(np.linalg.det(Mu) * np.linalg.det(Md))
    return min(abs(th), abs(np.pi - abs(th)))


print(__doc__.split('\n')[0])
for struct in ('S-CLOSED-REAL', 'S-CLOSED-P', 'S-OPEN', 'S-CLOSED-NOSIG'):
    d, rs = [], []
    for k in range(2000):
        c, res = sample(struct)
        Ys = [herm() for _ in range(4)]
        d.append(theta_bar(c, Ys))
        rs.append(res)
    d = np.array(d)
    print('%-15s max dist = %.2e ; median = %.2e ; fraction > 1e-6 = %.3f ; fraction > 1e-3 = %.3f ; max |M^2 c| = %.1e'
          % (struct, d.max(), np.median(d), np.mean(d > 1e-6), np.mean(d > 1e-3), max(rs)))

# negative control K11(a): non-Hermitian Yukawas with the real structure
d = []
for k in range(2000):
    c, res = sample('S-CLOSED-REAL')
    Ys = [rng.uniform(-1, 1, (3, 3)) + 1j * rng.uniform(-1, 1, (3, 3)) for _ in range(4)]
    d.append(theta_bar(c, Ys))
d = np.array(d)
print('K11(a) non-Hermitian Yukawas, real M^2: fraction > 1e-3 = %.3f' % np.mean(d > 1e-3))
print('done')
