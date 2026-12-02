"""r_de1_takagi.py -- referee check of DE-1 (the Takagi pushforward density), 31 Oct 2026.

Three independent checks, none of which uses the test's sampler or its Markov chain:
 (a) the Jacobian of the Takagi map (sigma, K) -> U0 exp(iK) diag(sigma) exp(iK)^T U0^T at K = 0, computed
     numerically as a real n(n+1) x n(n+1) determinant (exponential coordinates on U(n): Haar is flat there), for
     n = 2, 3, 8 at random sigma and U0; the ratio |det J| / (prod_k sigma_k prod_{j<k} |sigma_j^2 - sigma_k^2|)
     must be constant. In x = sigma^2 (dx_k = 2 sigma_k dsigma_k) this is the density prod|x_j - x_k|, no power of x.
 (b) n = 2 analytically: sympy determinant of the 6 x 6 Jacobian in explicit Euler coordinates of U(2).
 (c) sampling with a different construction: H = (A + A^T)/2, A complex Ginibre (density ~ exp(-tr H H^dag / 2)),
     against the eigenvalues of X^T X, X an (n+1) x n real Gaussian matrix (the Laguerre beta = 1 law
     prod|l_i - l_j| prod l^{(m-n-1)/2} exp(-sum l / 2) with m = n+1, i.e. exponent 0). Two-sample KS tests on
     sum x, min x, max x, p and x_(2)/x_(1); the alternative m = n+2 (an extra prod x^(1/2)) must be rejected.
     n = 2 also against the exact CDF of w = x_min/x_max under |x1 - x2| e^{-(x1+x2)}: P(w <= t) = 4t/(1+t)^2.
Writes r_de1_takagi_output.txt beside this file.
"""
import os
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, 'r_de1_takagi_output.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')
    OUT.flush()


rng = np.random.default_rng(7310)


def sym_coords(H):
    """real coordinates of a complex symmetric matrix, orthonormal for the Frobenius inner product tr(H H^dag)."""
    n = H.shape[0]
    c = []
    for i in range(n):
        c += [H[i, i].real, H[i, i].imag]
        for j in range(i + 1, n):
            c += [np.sqrt(2) * H[i, j].real, np.sqrt(2) * H[i, j].imag]
    return np.array(c)


def herm_basis(n):
    B = []
    for i in range(n):
        E = np.zeros((n, n), complex); E[i, i] = 1; B.append(E)
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1 / np.sqrt(2); B.append(E)
            E = np.zeros((n, n), complex); E[i, j] = 1j / np.sqrt(2); E[j, i] = -1j / np.sqrt(2); B.append(E)
    return B


def rand_unitary(n):
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Z)
    return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))


say('=== (a) Takagi Jacobian at K = 0 (exponential coordinates), ratio to prod sigma_k prod|sigma_j^2 - sigma_k^2|')
for n in (2, 3, 8):
    HB = herm_basis(n)
    ratios, alt = [], []
    for trial in range(6):
        sig = np.sort(rng.uniform(0.1, 3.0, size=n))[::-1]
        U0 = rand_unitary(n)
        S = np.diag(sig).astype(complex)
        cols = []
        for k in range(n):
            E = np.zeros((n, n), complex); E[k, k] = 1
            cols.append(sym_coords(U0 @ E @ U0.T))
        for E in HB:
            cols.append(sym_coords(U0 @ (1j * (E @ S + S @ E.T)) @ U0.T))
        Jm = np.array(cols).T
        assert Jm.shape == (n * (n + 1), n * (n + 1))
        ld = np.linalg.slogdet(Jm)[1]
        pred = np.sum(np.log(sig)) + sum(np.log(abs(sig[j] ** 2 - sig[k] ** 2)) for j in range(n) for k in range(j + 1, n))
        ratios.append(ld - pred)
        # alternative hypothesis: an extra power sigma^1 (i.e. x^(1/2)) would make the ratio sigma-dependent
        alt.append(ld - pred - np.sum(np.log(sig)))
    say(f'  n = {n}: log(|det J| / prediction) over 6 random (sigma, U0): spread {np.ptp(ratios):.2e} '
        f'(value {np.mean(ratios):.6f}; = n log 2 = {n * np.log(2):.6f}); with an extra prod sigma_k: spread {np.ptp(alt):.2f}')

say('\n=== (b) n = 2 analytically (sympy): 6 x 6 Jacobian in Euler coordinates of U(2)')
import sympy as sp
s1, s2, th, ps, ch, al = sp.symbols('s1 s2 theta psi chi alpha', real=True)
U = sp.exp(sp.I * al) * sp.Matrix([[sp.exp(sp.I * ps) * sp.cos(th), sp.exp(sp.I * ch) * sp.sin(th)],
                                   [-sp.exp(-sp.I * ch) * sp.sin(th), sp.exp(-sp.I * ps) * sp.cos(th)]])
Hs = U * sp.diag(s1, s2) * U.T
params = [s1, s2, th, ps, ch, al]
# derivatives symbolically (cheap), determinant with s1, s2 symbolic at exact angle values (no trig simplify)
dH = [[sp.diff(Hs[i, j], p) for p in params] for (i, j) in ((0, 0), (0, 1), (1, 1))]
target = s1 * s2 * (s1 ** 2 - s2 ** 2) * sp.sin(th) * sp.cos(th)
for angles in ({th: sp.pi / 7, ps: sp.pi / 5, ch: 2 * sp.pi / 9, al: sp.pi / 11},
               {th: sp.pi / 3, ps: 3 * sp.pi / 8, ch: sp.pi / 13, al: 5 * sp.pi / 7}):
    rows = []
    for dd in dH:
        vals = [sp.expand(sp.nsimplify(0) + d.subs(angles)) for d in dd]
        rows.append([sp.re(sp.expand_complex(v)) for v in vals])
        rows.append([sp.im(sp.expand_complex(v)) for v in vals])
    detJ = sp.Matrix(rows).det(method='berkowitz')
    poly = sp.factor(sp.nsimplify(sp.N(sp.expand(detJ), 30), rational=False, tolerance=1e-20))
    ratio = sp.N(sp.expand(detJ) / target.subs(angles), 25)
    ratio_s = sp.simplify(sp.nsimplify(ratio, tolerance=1e-15))
    say(f'  angles {tuple(str(v) for v in angles.values())}: det J factorises as {poly};  '
        f'det J / [s1 s2 (s1^2 - s2^2) sin(theta) cos(theta)] = {ratio_s}')
say('  (sin theta cos theta is the Haar density in these coordinates.) => density in (s1, s2) ~ s1 s2 |s1^2 - s2^2|;')
say('  in x = s^2 (dx1 dx2 = 4 s1 s2 ds1 ds2): ~ |x1 - x2|, no power of x.')

say('\n=== (c) sampling: symmetrised complex Ginibre vs real Wishart (n+1) x n eigenvalues (Laguerre beta = 1, a = 0)')


def takagi_x(n, size):
    A = rng.normal(size=(size, n, n)) + 1j * rng.normal(size=(size, n, n))
    H = (A + np.transpose(A, (0, 2, 1))) / 2
    return np.linalg.svd(H, compute_uv=False) ** 2


def wishart_eigs(n, m, size):
    X = rng.normal(size=(size, m, n))
    return np.linalg.eigvalsh(np.transpose(X, (0, 2, 1)) @ X)


def statsx(x):
    xs = np.sort(x, axis=1)
    s = xs.sum(1)
    return {'sum x': s, 'min x': xs[:, 0], 'max x': xs[:, -1], 'p': (xs ** 2).sum(1) / s ** 2, 'x(2)/x(1)': xs[:, -2] / xs[:, -1]}


for n, size in ((2, 200000), (3, 200000), (8, 60000)):
    xt = statsx(takagi_x(n, size))
    xw = statsx(wishart_eigs(n, n + 1, size))
    xa = statsx(wishart_eigs(n, n + 2, size))
    line = []
    for key in xt:
        p0 = stats.ks_2samp(xt[key], xw[key]).pvalue
        pa = stats.ks_2samp(xt[key], xa[key]).pvalue
        line.append(f'{key}: KS p = {p0:.3f} (alt m=n+2: {pa:.1e})')
    say(f'  n = {n} ({size} each): ' + '; '.join(line))
    say(f'          means: sum x {xt["sum x"].mean():.4f} vs Wishart {xw["sum x"].mean():.4f} (exact n(n+1) = {n * (n + 1)}); '
        f'p {xt["p"].mean():.4f} vs {xw["p"].mean():.4f}')
    if n == 2:
        w = xt['x(2)/x(1)']
        w_small = np.sort(takagi_x(2, size), axis=1)
        wr = w_small[:, 0] / w_small[:, 1]
        ks = stats.kstest(wr, lambda t: 4 * t / (1 + t) ** 2)
        ks_alt = stats.kstest(wr, lambda t: 1 - (1 - t) ** 2)   # e.g. a uniform-on-simplex-like alternative
        say(f'          n = 2 exact CDF of w = x_min/x_max, 4t/(1+t)^2: KS p = {ks.pvalue:.3f} (an alternative CDF: p = {ks_alt.pvalue:.1e})')
OUT.close()
