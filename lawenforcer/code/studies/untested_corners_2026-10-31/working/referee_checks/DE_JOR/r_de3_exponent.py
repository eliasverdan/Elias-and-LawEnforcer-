"""r_de3_exponent.py -- referee check of DE-3 and deviation D1 (31 Oct 2026).

P_n(eps) = Prob(x_(2) <= eps x_(1)) under prod_{i<j}|x_i - x_j| exp(-sum x) on R_+^n (the DE-1 law).
The substitution x_j = eps x_1 y_j (j >= 2) and the x_1 integral done exactly give the DETERMINISTIC form
    P_n(eps) = n eps^k Gamma(k+n) / Z_n * Int_[0,1]^(n-1) prod_j (1 - eps y_j) |Delta(y)| (1 + eps sum y)^-(k+n) dy,
k = n(n-1)/2 (the test's D1 formula with its Gamma(k+n) expectation over x_1 evaluated in closed form). Here:
 (1) n = 2 in closed form: P_2 = 4 eps / (1 + eps)^2.
 (2) n = 3, 4 by tensor Gauss-Legendre on the ordered simplex (smooth integrand; no Monte Carlo).
 (3) the eps -> 0 constants in closed form (Selberg): C_n = n Gamma(k+n) S_(n-1)(1,1,1/2) / Z_n.
 (4) a different sampler for the direct probabilities: eigenvalues of X^T X / 2, X an (n+1) x n real Gaussian
     matrix (Laguerre beta = 1 with exponent 0, the same law as the Takagi x's; see r_de1_takagi.py).
 (5) the registered DE-3 fit (3-point log-log slope) recomputed from the EXACT P at the registered eps grids,
     to decide whether the registered failure was sampling noise or a pre-asymptotic grid.
Writes r_de3_exponent_output.txt.
"""
import math
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, 'r_de3_exponent_output.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')
    OUT.flush()


def Zn(n):
    return math.prod(math.gamma(1 + j / 2) * math.gamma(1 + (j + 1) / 2) / math.gamma(1.5) for j in range(n))


def selberg(m, a=1.0, b=1.0, g=0.5):
    return math.prod(math.gamma(a + j * g) * math.gamma(b + j * g) * math.gamma(1 + (j + 1) * g)
                     / (math.gamma(a + b + (m + j - 1) * g) * math.gamma(1 + g)) for j in range(m))


def P_exact(n, eps, nodes=60):
    k = n * (n - 1) // 2
    if n == 2:
        return 4 * eps / (1 + eps) ** 2
    m = n - 1
    t, w = np.polynomial.legendre.leggauss(nodes)
    t = (t + 1) / 2
    w = w / 2
    grids = np.meshgrid(*([t] * m), indexing='ij')
    wts = np.prod(np.meshgrid(*([w] * m), indexing='ij'), axis=0)
    # ordered simplex 1 >= y1 >= y2 >= ... >= ym >= 0: y1 = t1, y2 = t1 t2, ... ; Jacobian prod_i t_i^(m-i)
    ys = []
    acc = np.ones_like(grids[0])
    jac = np.ones_like(grids[0])
    for i in range(m):
        acc = acc * grids[i]
        ys.append(acc.copy())
        jac = jac * grids[i] ** (m - 1 - i)
    vd = np.ones_like(grids[0])
    for i in range(m):
        for j in range(i + 1, m):
            vd = vd * (ys[i] - ys[j])
    integrand = np.prod([1 - eps * y for y in ys], axis=0) * vd * (1 + eps * sum(ys)) ** (-(k + n)) * jac
    I = math.factorial(m) * np.sum(wts * integrand)
    return n * eps ** k * math.gamma(k + n) / Zn(n) * I


rng = np.random.default_rng(7320)
say('=== exact P_n(eps) (deterministic quadrature) against a different direct sampler (Wishart (n+1) x n eigenvalues)')
registered = {2: [0.02, 0.05, 0.1], 3: [0.05, 0.1, 0.2], 4: [0.15, 0.25, 0.35]}
test_P = {2: [7.722e-02, 1.821e-01, 3.316e-01], 3: [7.123e-03, 4.178e-02, 1.878e-01], 4: [1.427e-02, 9.409e-02, 2.494e-01]}
test_slope = {2: 0.91, 3: 2.36, 4: 3.40}
for n, epss in registered.items():
    k = n * (n - 1) // 2
    Pex = np.array([P_exact(n, e) for e in epss])
    Pex2 = np.array([P_exact(n, e, nodes=90) for e in epss])
    cnt = np.zeros(len(epss)); tot = 0
    for _ in range(10):
        X = rng.normal(size=(200000, n + 1, n))
        lam = np.sort(np.linalg.eigvalsh(np.transpose(X, (0, 2, 1)) @ X), axis=1)
        r = lam[:, -2] / lam[:, -1]
        cnt += np.array([(r <= e).sum() for e in epss]); tot += len(r)
    Pd = cnt / tot
    se = np.sqrt(Pd * (1 - Pd) / tot)
    z = (Pd - Pex) / se
    slope_ex = np.polyfit(np.log(epss), np.log(Pex), 1)[0]
    say(f'  n = {n} (k = {k}) eps = {epss}:')
    say(f'      exact P      = {", ".join(f"{p:.5e}" for p in Pex)}  (quadrature change 60 -> 90 nodes: {np.max(np.abs(Pex2 / Pex - 1)):.1e})')
    say(f'      my sampler   = {", ".join(f"{p:.5e}" for p in Pd)}  (z = {", ".join(f"{v:+.2f}" for v in z)}; 2e6 samples)')
    say(f'      test sampled = {", ".join(f"{p:.3e}" for p in test_P[n])}  (de_output.txt l.81-83)')
    say(f'      registered 3-point log-log fit from the EXACT P: {slope_ex:.3f}  (test: {test_slope[n]:.2f}; expected k = {k}; '
        f'registered tolerance |slope - k| < {0.35 * k + 0.3:.2f} -> {"PASS" if abs(slope_ex - k) < 0.35 * k + 0.3 else "FAIL"})')

say('\n=== P_n(eps)/eps^k as eps -> 0 (exact) and the closed-form limit C_n = n Gamma(k+n) S_(n-1)(1,1,1/2) / Z_n')
test_ratio = {2: '3.3066, 3.9213, 3.992, 3.9992 -> 4', 3: '41.657, 74.581, 79.39, 79.891 -> 79.947',
              4: '2403.6, 9127.9, 10571, 10729 -> 10747'}
for n in (2, 3, 4):
    k = n * (n - 1) // 2
    small = [1e-1, 1e-2, 1e-3, 1e-4, 1e-6]
    rat = [P_exact(n, e) / e ** k for e in small]
    C = n * math.gamma(k + n) * selberg(n - 1) / Zn(n)
    loc = [(math.log(P_exact(n, e * 1.01)) - math.log(P_exact(n, e / 1.01))) / (2 * math.log(1.01)) for e in small[:4]]
    say(f'  n = {n}: P/eps^k at eps = {small}: {", ".join(f"{r:.6g}" for r in rat)}; closed-form limit C_n = {C:.6g}')
    say(f'         local slopes d log P / d log eps at eps = 0.1 .. 1e-4: {", ".join(f"{v:.4f}" for v in loc)} (-> k = {k})')
    say(f'         test (de_fix_output.txt, Monte Carlo): {test_ratio[n]}')
n = 8
k = 28
C8 = n * math.gamma(k + n) * selberg(n - 1) / Zn(n)
say(f'  n = 8: k = 28; C_8 = 8 Gamma(36) S_7(1,1,1/2) / Z_8 = {C8:.6g}  (finite, positive: P_8 ~ {C8:.3g} eps^28)')
# where is the n = 4 law asymptotic? eps at which the local slope first exceeds 0.9 k
for n in (2, 3, 4):
    k = n * (n - 1) // 2
    for e in np.logspace(-0.3, -5, 60):
        sl = (math.log(P_exact(n, e * 1.01)) - math.log(P_exact(n, e / 1.01))) / (2 * math.log(1.01))
        if sl > 0.9 * k:
            say(f'  n = {n}: local slope first exceeds 0.9 k at eps = {e:.3g} (P there = {P_exact(n, e):.2e})')
            break
OUT.close()
