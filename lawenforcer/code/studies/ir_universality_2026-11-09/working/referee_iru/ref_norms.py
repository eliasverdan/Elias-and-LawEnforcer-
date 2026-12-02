"""Referee check 3b: Part A's rays in the natural metric M (the one that makes the one-loop flow a gradient flow;
ref_basic.py found it, unique up to scale). [L, from memory: Michel 1984; Rychkov-Stergiou 2018] For the one-loop
flow a stable fixed point of beta(c) = eps c is unique and has the largest norm |c*|_M among all fixed points, and
|c*|_M^2 <= N eps^2 / 8; for the O(N) point the ratio to the bound is 24 (N+2)/(N+8)^2 = 0.1687 at N = 128, so any
fixed ray has |c*|_M / |cN|_M <= 2.4348. Checks: (a) no Part A ray exceeds the bound (a test of M and of the rays);
(b) which ray has the largest M-norm, and is it stable; (c) re-derive each ray's transverse spectrum."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
from ref_common import Ref, A0, IRU, HERE
sys.stdout.reconfigure(encoding='utf-8')
u = Ref(); K = u.K
m = np.load(HERE / 'ref_metric_nullspace.npy')[0]
M = np.zeros((K, K)); k = 0
for a in range(K):
    for b in range(a, K):
        M[a, b] = M[b, a] = m[k]; k += 1
if np.linalg.eigvalsh(M).max() < 0:
    M = -M
e = np.linalg.eigvalsh(M); print('M eigenvalues: min %.3e max %.3e (positive definite: %s)' % (e.min(), e.max(), e.min() > 0))
T3 = np.einsum('mp,pkl->mkl', M, u.Gm)
print('total symmetry of M.Gm: max |T - T^perm| / max|T| =', max(np.abs(T3 - T3.transpose(p)).max() for p in ((1, 0, 2), (0, 2, 1), (2, 1, 0))) / np.abs(T3).max())
print('parity is an isometry of M: |PT^T M PT - M| / |M| =', np.abs(u.PT.T @ M @ u.PT - M).max() / np.abs(M).max())
nM = lambda c: float(np.sqrt(c @ M @ c)); nN = nM(u.cN); bound = (136**2 / (24 * 130))**0.5
print('bound on |c*|_M/|cN|_M for N = 128: %.4f' % bound)
for W in ('E0', 'E', 'F'):
    D = json.load(open(IRU / f'partA_{W}.json')); rays = D['rays']; Q = u.Q[W]
    r = np.array([nM(np.array(x['c'])) / nN for x in rays])
    resid = max(np.linalg.norm(u.beta_s(np.array(x['c'])) - A0 * np.array(x['c'])) / np.linalg.norm(x['c']) for x in rays)
    # referee's recomputation of the transverse spectra within W
    nb = []; stable_pos = 0; stable_neg = 0; mism = 0
    for x in rays:
        c = np.array(x['c']); G = Q.T @ np.einsum('mkl,k->ml', u.Gm, c) @ Q / A0
        ev = np.sort(np.linalg.eigvals(G).real); i2 = int(np.argmin(np.abs(ev - 2))); tr = np.delete(ev, i2)
        nb.append(int((tr < 1 - 1e-6).sum())); stable_pos += bool((tr > 1 + 1e-6).all()); stable_neg += bool((tr < 1 - 1e-6).all())
        mism += (nb[-1] != x['n_below_1'])
    j = int(np.argmax(r))
    print(f'{W}: {len(rays)} rays; fixed-ray residual max {resid:.1e}; fewest unstable directions {min(nb)} of {Q.shape[1] - 1}; stable rho>0 {stable_pos}; '
          f'strictly stable rho<0 {stable_neg}; disagreements with the recorded counts {mism}')
    print(f'    |c*|_M/|cN|_M: min {r.min():.4f} max {r.max():.4f} (bound {bound:.4f}; above the bound: {int((r > bound * (1 + 1e-9)).sum())}); the largest-norm ray has '
          f'{nb[j]} unstable directions; rays within 1 % of the bound: {int((r > 0.99 * bound).sum())}')
    # distinct rays up to the continuous symmetries: group by (M-norm, sorted spectrum signature)
    keys = set()
    for x, rr in zip(rays, r):
        keys.add((round(rr, 5), x['n_below_1'], x['n_marginal']))
    print(f'    distinct (norm, unstable count, marginal count) classes: {len(keys)}; rays with a marginal eigenvalue: {sum(x["n_marginal"] > 0 for x in rays)}')
