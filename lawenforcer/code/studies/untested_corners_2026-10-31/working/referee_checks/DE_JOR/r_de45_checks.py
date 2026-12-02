"""r_de45_checks.py -- referee checks of DE-4's theorem premise and DE-5's theorem (31 Oct 2026).

DE-4. A block model built here (not the test's Clifford module): sectors L, R, Rb, Lb, each C^8 = C^4 (colour) x C^2
(weak, a = 2i + t). D[L,R] = Y = 1_4 x phi, D[Rb,R] = H (complex symmetric), D[Lb,Rb] = conj(Y), plus Hermitian
conjugates; J-real by construction. phi's normalisation differs from the test's (its blocks carry phi/2), which
cannot change a minimum over phi or the sign of eta.
 (a) Premise of the theorem: on the rank-one orbit at fixed norm, H = s w w^T, |w| = 1, for fixed phi,
     S = g Tr D^2 + Tr D^4 is an affine function of the weak marginal rho_B = tr_colour(w w^dag): least-squares fit
     S = c0 + c . n_B (n_B the Bloch vector of rho_B) over 300 random w (not only the D5 -> E path); also Tr D^2 and
     Tr D^4 separately, and Tr D^6 (expected NOT affine: the theorem's stated scope).
 (b) The classical (beta -> infinity) numbers of DE-4 / D2: min over phi of S at D5, E, S8 for s = s*, 2 s*
     (s*^2 = -g/2, g = -1), against the test's 'eta -> 2/7 of the phi = 0 gap' and 'classical min_phi (S8 - D5)'.
DE-5. Schur-convexity of -log sum_X exp(-S0(X) - 2 sum_k sum_mu mult(mu) f(mu + x_k)) for random positive spectra:
 majorisation pairs y = Q x with Q a random doubly-stochastic matrix (a convex mix of permutations; a different
 generator from the test's T-transforms). Cutoffs: CM (e^-u, (1+u)^-2); convex but NOT completely monotone
 ((1-u)_+^2, (2-u)_+, e^-u + 0.3 (u-1)^2 restricted to u >= 0 is convex but grows); not convex (a smooth step,
 a bump). The theorem predicts zero violations for the first two groups.
Writes r_de45_checks_output.txt.
"""
import os
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, 'r_de45_checks_output.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')
    OUT.flush()


rng = np.random.default_rng(7345)
I4 = np.eye(4)


def Dblock(phi, H):
    Y = np.kron(I4, phi)
    D = np.zeros((32, 32), complex)
    L, R, Rb, Lb = slice(0, 8), slice(8, 16), slice(16, 24), slice(24, 32)
    D[L, R] = Y
    D[R, L] = Y.conj().T
    D[Rb, R] = H
    D[R, Rb] = H.conj().T
    D[Lb, Rb] = Y.conj()
    D[Rb, Lb] = Y.T
    return D


def traces(D):
    D2 = D @ D
    D4 = D2 @ D2
    return np.real(np.trace(D2)), np.real(np.trace(D4)), np.real(np.trace(D4 @ D2))


g = -1.0
# sanity: J-reality and the spectrum at phi = 0 (+-Takagi values, 16 zeros)
Htest = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Htest = (Htest + Htest.T) / 2
D0 = Dblock(np.zeros((2, 2)), Htest)
Csw = np.zeros((32, 32)); Csw[0:8, 24:32] = Csw[24:32, 0:8] = Csw[8:16, 16:24] = Csw[16:24, 8:16] = np.eye(8)
phit = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
Dt = Dblock(phit, Htest)
say(f'[model] Hermitian {np.allclose(Dt, Dt.conj().T)}; J-real (J = swap o conj) {np.allclose(Csw @ Dt.conj() @ Csw, Dt)}; '
    f'spec at phi = 0 = +-Takagi + 16 zeros: '
    f'{np.allclose(np.sort(np.linalg.eigvalsh(D0)), np.sort(np.r_[np.linalg.svd(Htest, compute_uv=False), -np.linalg.svd(Htest, compute_uv=False), np.zeros(16)]))}')

say('\n=== DE-4 (a) affinity in rho_B on the rank-one orbit at fixed norm (300 random w, fixed random phi)')
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0])
for trial in range(3):
    phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    s = 0.7
    feats, vals = [], []
    for _ in range(300):
        w = rng.normal(size=8) + 1j * rng.normal(size=8)
        w /= np.linalg.norm(w)
        rho = np.einsum('it,is->ts', w.reshape(4, 2), w.reshape(4, 2).conj())     # tr over colour of w w^dag
        nb = [np.real(np.trace(rho @ m)) for m in (sx, sy, sz)]
        feats.append([1.0] + nb)
        vals.append(traces(Dblock(phi, s * np.outer(w, w))))
    F, V = np.array(feats), np.array(vals)
    out = []
    for name, y in (('Tr D^2', V[:, 0]), ('Tr D^4', V[:, 1]), ('S = -Tr D^2 + Tr D^4', g * V[:, 0] + V[:, 1]),
                    ('Tr D^6', V[:, 2])):
        c, *_ = np.linalg.lstsq(F, y, rcond=None)
        out.append(f'{name}: max residual {np.max(np.abs(F @ c - y)):.1e} (range {np.ptp(y):.2e})')
    say(f'  phi #{trial}: ' + '; '.join(out))

say('\n=== DE-4 (b) classical limits: min over phi (8 real) of S(phi, s H), 40 BFGS starts each')
e = np.eye(8)
w_D5 = e[2 * 3 + 0]
w_E = (e[2 * 3 + 0] + e[2 * 0 + 1]) / np.sqrt(2)
REFS = {'D5': np.outer(w_D5, w_D5), 'E': np.outer(w_E, w_E), 'S8': np.eye(8) / np.sqrt(8)}


def Sfun(p, H):
    phi = (p[0:4] + 1j * p[4:8]).reshape(2, 2)
    t2, t4, _ = traces(Dblock(phi, H))
    return g * t2 + t4


rr = np.random.default_rng(7346)
for sf in (0.5, 1.0, 2.0):
    s = sf * np.sqrt(-g / 2)
    mins, at0 = {}, {}
    for k, H in REFS.items():
        best = Sfun(np.zeros(8), s * H)
        at0[k] = best
        for _ in range(40):
            res = minimize(Sfun, rr.normal(size=8) * 0.8, args=(s * H,), method='BFGS', options={'gtol': 1e-10})
            best = min(best, res.fun)
        mins[k] = best
    gap0 = at0['S8'] - at0['D5']
    say(f'  s = {sf:.1f} s*: phi = 0: S(S8) - S(D5) = {gap0:+.6f}, S(E) - S(D5) = {at0["E"] - at0["D5"]:+.1e};  '
        f'min_phi: S8 - D5 = {mins["S8"] - mins["D5"]:+.6f} (ratio to the phi = 0 gap {(mins["S8"] - mins["D5"]) / gap0:.6f}; 5/7 = {5 / 7:.6f}), '
        f'E - D5 = {mins["E"] - mins["D5"]:+.6f} (ratio to |gap| {(mins["E"] - mins["D5"]) / abs(gap0):.6f}; 2/7 = {2 / 7:.6f})')

say('\n=== DE-5 Schur order under ensembles of positive spectra; pairs y = Q x, Q random doubly stochastic')
CUTS = {
    'CM e^-u': (lambda u: np.exp(-u), 'CM'),
    'CM (1+u)^-2': (lambda u: (1 + u) ** -2.0, 'CM'),
    'convex (1-u)_+^2': (lambda u: np.maximum(1 - u, 0) ** 2, 'convex, not CM'),
    'convex (2-u)_+': (lambda u: np.maximum(2 - u, 0), 'convex, not CM'),
    'convex e^-u + 0.3(u-1)^2': (lambda u: np.exp(-u) + 0.3 * (u - 1) ** 2, 'convex, not CM, not decreasing'),
    'step 1/(1+e^((u-1)/0.05))': (lambda u: 1 / (1 + np.exp((u - 1) / 0.05)), 'not convex'),
    'bump exp(-(u-1)^2/0.1)': (lambda u: np.exp(-(u - 1) ** 2 / 0.1), 'not convex'),
}


def rand_ds(n=8, m=6):
    wts = rng.dirichlet(np.ones(m))
    Q = np.zeros((n, n))
    for wt in wts:
        Q += wt * np.eye(n)[rng.permutation(n)]
    return Q


def ensemble(n_geo):
    geos = []
    for _ in range(n_geo):
        k = int(rng.integers(2, 15))
        mus = np.sort(rng.exponential(rng.uniform(0.1, 2.0), size=k))
        if rng.uniform() < 0.5:
            mus[0] = 0.0                                     # allow a zero mode
        mult = rng.integers(1, 6, size=k).astype(float)
        geos.append((mus, mult, rng.normal() * 2))
    return geos


def W(x, f, geos):
    lw = np.array([-S0 - 2 * np.sum(mult[:, None] * f(mus[:, None] + x[None, :])) for mus, mult, S0 in geos])
    m = lw.max()
    return -(m + np.log(np.exp(lw - m).sum()))


viol = {k: 0 for k in CUTS}
NT = 1500
for t in range(NT):
    geos = ensemble(int(rng.integers(1, 10)))
    M = rng.uniform(0.05, 4.0)
    x = rng.dirichlet(np.full(8, rng.uniform(0.2, 2.0))) * M
    y = rand_ds() @ x                                       # y is majorised by x
    for k, (f, _) in CUTS.items():
        if W(y, f, geos) > W(x, f, geos) + 1e-10 * (1 + abs(W(x, f, geos))):
            viol[k] += 1
for k, (f, kind) in CUTS.items():
    say(f'  {k:28s} [{kind}]: violations of W(Qx) <= W(x): {viol[k]} of {NT}')
OUT.close()
