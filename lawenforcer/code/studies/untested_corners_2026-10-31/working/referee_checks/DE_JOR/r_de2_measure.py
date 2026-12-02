"""r_de2_measure.py -- referee check of DE-2's MEASURE observable (31 Oct 2026).

(1) An EXACT sampler for the W1 points (no Markov chain): with P(u) = g u + u^2 the single-value weight
    exp(-2 beta P(u)) is a Gaussian N(mu, s^2), mu = -g/2, s^2 = 1/(4 beta), restricted to u >= 0. With the
    Vandermonde the joint law is that of mu + s * lambda, lambda the eigenvalues of an 8 x 8 GOE matrix
    (density ~ prod|l_i - l_j| exp(-sum l^2 / 2)), conditioned on all x >= 0: rejection sampling, used wherever
    the acceptance is >= 2e-3. Without the Vandermonde: iid truncated normals (scipy.stats.truncnorm).
    Compared with the test's chain values (de_results.json).
(2) Large-beta asymptotics (Gaussian well, wall irrelevant): p - 1/8 ~ (1/64) sum_k (d_k - dbar)^2 with
    E sum (lambda - lambdabar)^2 = (n - 1 + n(n-1)/2) s^2 = 35 s^2 (GOE, n = 8) against 7 s^2 (independent):
    the excess of <p> over 1/8 is 5 times larger with the Vandermonde.
(3) Fairness of the observable for BP's [S]: the bare measure (DE-1 law, density prod|x_i - x_j| e^-sum x) against
    independent Exp(1) values: the mean of p AND the weight near the rank-one stratum (P(r > t), P(x_(2) <= eps x_(1))).
    The Vandermonde ensemble = eigenvalues of X^T X / 2, X a 9 x 8 real Gaussian matrix (Laguerre beta = 1, a = 0).
Writes r_de2_measure_output.txt.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import json
import os
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, 'r_de2_measure_output.txt'), 'w', encoding='utf-8')
RES = str(_REPO / "code/studies/untested_corners_2026-10-31/DE/de_results.json")


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')
    OUT.flush()


rng = np.random.default_rng(7330)
rows = {(r['weight'], r['beta']): r for r in json.load(open(RES))['DE2']['rows']}
n = 8


def pmean(x):
    s = x.sum(1)
    p = (x ** 2).sum(1) / s ** 2
    return p.mean(), p.std() / np.sqrt(len(p))


say('=== (1) exact rejection sampler (shifted GOE, x >= 0) vs the test chain; independent: truncated normals')
say(f'  {"weight":8s} {"beta":>7s} | {"accept":>8s} {"<p> vand exact":>16s} {"test chain":>11s} {"z":>6s} | '
    f'{"<p> indep exact":>16s} {"test":>9s} {"z":>6s} | vand > indep')
for g in (-4, -2, -1):
    for beta in (1, 3, 10, 30, 100, 1000):
        mu, s = -g / 2, np.sqrt(1 / (4 * beta))
        # acceptance estimate
        A = rng.normal(size=(20000, n, n))
        lam = np.linalg.eigvalsh((A + np.transpose(A, (0, 2, 1))) / 2)
        acc = np.mean((mu + s * lam).min(1) >= 0)
        if acc < 1e-2:
            say(f'  W1 g={g:<3d} {beta:7.1f} | {acc:8.1e}  (acceptance below 1e-2: not checked here, too slow)')
            continue
        keep = []
        need = 200000
        while sum(len(k) for k in keep) < need:
            A = rng.normal(size=(100000, n, n))
            lam = np.linalg.eigvalsh((A + np.transpose(A, (0, 2, 1))) / 2)
            x = mu + s * lam
            keep.append(x[x.min(1) >= 0])
        xv = np.concatenate(keep)[:need]
        a, b = (0 - mu) / s, np.inf
        xi = stats.truncnorm.rvs(a, b, loc=mu, scale=s, size=(need, n), random_state=rng)
        pv, sev = pmean(xv)
        pi_, sei = pmean(xi)
        r = rows[(f'W1 g={g}', float(beta))]
        zv = (pv - r['p_vand']) / np.hypot(sev, r['se_vand'])
        se_ti = np.sqrt(sei ** 2 * 2)   # test's independent sample (40000 x 8): comparable error, approximate
        zi = (pi_ - r['p_indep']) / se_ti
        say(f'  W1 g={g:<3d} {beta:7.1f} | {acc:8.3f} {pv:10.6f}({sev:.0e}) {r["p_vand"]:11.6f} {zv:+6.1f} | '
            f'{pi_:10.6f}({sei:.0e}) {r["p_indep"]:9.6f} {zi:+6.1f} | {pv > pi_}')

say('\n=== (2) large-beta asymptotics: (<p_vand> - 1/8) / (<p_indep> - 1/8) -> 35/7 = 5 in the Gaussian well')
for key in [('W1 g=-4', 100.0), ('W1 g=-4', 1000.0), ('W1 g=-2', 1000.0), ('W1 g=-1', 1000.0), ('W2 eps=0.01', 1000.0),
            ('W2 eps=0.1', 1000.0)]:
    r = rows[key]
    say(f'  {key[0]:12s} beta = {key[1]:6.0f}: test values give ratio {(r["p_vand"] - 0.125) / (r["p_indep"] - 0.125):.3f}')

say('\n=== (3) the bare measure (DE-1 law) with and without the Vandermonde: bulk vs the rank-one neighbourhood')
N = 400000
X = rng.normal(size=(N, 9, 8))
xv = np.linalg.eigvalsh(np.transpose(X, (0, 2, 1)) @ X) / 2      # prod|x_i - x_j| exp(-sum x)
xi = rng.exponential(size=(N, 8))                                 # exp(-sum x), no Vandermonde
for name, x in (('Vandermonde (Laguerre b=1)', xv), ('independent Exp(1)       ', xi)):
    xs = np.sort(x, axis=1)
    ssum = xs.sum(1)
    p = (xs ** 2).sum(1) / ssum ** 2
    r = xs[:, -1] / ssum
    q = xs[:, -2] / xs[:, -1]
    say(f'  {name}: <p> = {p.mean():.4f}; P(r > 0.4) = {np.mean(r > 0.4):.4e}; P(r > 0.5) = {np.mean(r > 0.5):.4e}; '
        f'P(r > 0.6) = {np.mean(r > 0.6):.2e}; P(x_(2) <= 0.3 x_(1)) = {np.mean(q <= 0.3):.2e}; '
        f'P(x_(2) <= 0.2 x_(1)) = {np.mean(q <= 0.2):.2e}')
say('  exact for independent Exp(1): <p> = 8 E[u^2], u ~ Beta(1,7): 8 * 2/72 = 0.2222; P(r > 0.5) = 8 (1/2)^7 = 0.0625')
say('  small-eps laws: P(x_(2) <= eps x_(1)) ~ 4.18e22 eps^28 with the Vandermonde (r_de3_exponent_output.txt) against')
say('  ~ 8 * 7! eps^7 = 40320 eps^7 for independent Exp(1) values (7 values below eps x_max).')
OUT.close()
