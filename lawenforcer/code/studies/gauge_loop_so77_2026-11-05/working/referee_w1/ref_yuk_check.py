"""Referee: hand-derived one-loop Majorana/Dirac Yukawa betas vs the author's generic engine (betacore.yukawa_beta_matrices),
(a) at parity-symmetric gauge couplings g_L = g_R (the physical case; projection exact), (b) at g_L != g_R (projection onto
the parity-symmetric structure M_f is then inexact, as expected: the Delta_R and Delta_L couplings would run apart)."""
import sys, pathlib, math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
W1DIR = pathlib.Path(__file__).resolve().parents[2] / 'w1'
sys.path.insert(0, str(W1DIR))
from betacore import yukawa_beta_matrices
import ps_model
M = ps_model.build(); C = M.C
Ya = {s: np.array([M.ys[s](e) for e in np.eye(C.n)]) for s in M.ys}
def mine(g4, gL, gR, f, y):
    sf2 = np.sum(f * f)
    df = [f[i] * (15/4 * f[i]**2 + (2 * y * y if i == 2 else 0) + 0.5 * sf2 - 45/4 * g4**2 - 9/4 * (gL**2 + gR**2)) for i in range(3)]
    dy = y * (6 * y * y + 15/4 * f[2]**2 - 45/4 * g4**2 - 9/4 * (gL**2 + gR**2))
    return np.array(df + [dy])
rng = np.random.default_rng(5)
for sym in (True, False):
    worst = 0; wres = 0
    for t in range(4):
        g4 = rng.uniform(0.4, 1); gL = rng.uniform(0.4, 1); gR = gL if sym else rng.uniform(0.4, 1)
        f = rng.uniform(0, 1, 3); y = rng.uniform(0, 1)
        fam = [{'f': f[i], 'y': (y if i == 2 else 0.0)} for i in range(3)]
        by, res = yukawa_beta_matrices(Ya, fam, ps_model.fermion_C2(M, {'4': g4, 'L': gL, 'R': gR}))
        th = np.array([by[0]['f'], by[1]['f'], by[2]['f'], by[2]['y']])
        mn = mine(g4, gL, gR, f, y)
        worst = max(worst, np.abs(mn - th).max() / np.abs(th).max()); wres = max(wres, res)
    print(f'g_L = g_R: {sym}: worst rel. deviation (hand formula, with the parity average 9/4 (gL^2+gR^2) for f) {worst:.1e}; '
          f'author projection residual up to {wres:.1e}')
print('hand formulas: 16pi^2 beta_f_i = f_i[15/4 f_i^2 + 2 y_i^2 + 1/2 sum_j f_j^2 - 45/4 g4^2 - 9/2 gR^2] (gL = gR);')
print('               16pi^2 beta_y  = y [6 y^2 + 15/4 f_3^2 - 45/4 g4^2 - 9/4 (gL^2 + gR^2)]')
