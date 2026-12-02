"""Referee check C(iii): the S2R Majorana-stress competitor (fcrit2_winner_S2R_1e+16_1.pkl).
Run with SX_CONTENT=S2 (cwd is switched to ../sextet, read-only use of the engine files).
(a) For f_max in {0.925, 0.9334, 0.9342, 0.9350, 0.940}: engine running couplings (rx.Run), V4(t) = c(t).I(x) along D5
    and along the saved winner; zero-crossing scales by brentq; plus a local minimisation started at the winner at
    D5's crossing scale (does any nearby direction lie below zero there?).
(b) my own check of the engine's invariant evaluation along both directions at Lambda_b: V4(Lb) = lamN/4 for unit x.
(c) unbroken subalgebra of the winner: dimension, centre, derived algebra, simple ideals and their projections.
"""
import os, sys, pathlib, math, pickle
sys.dont_write_bytecode = True
os.environ['SX_CONTENT'] = 'S2'
SX = pathlib.Path(__file__).resolve().parents[1] / 'sextet'
os.chdir(SX); sys.path.insert(0, str(SX))
import numpy as np
from scipy.optimize import brentq
import mx as m, rx, gx

d = pickle.load(open('fcrit2_winner_S2R_1e+16_1.pkl', 'rb')); xw = rx.unit(d['x'])
print('winner saved at', {k: v for k, v in d.items() if k != 'x'})
print('winner:', rx.fmt_desc(xw))
xD5 = rx.unit(rx.LIB['D5 (R rank-1)'])
IV = rx.ivals(np.array([xD5, xw]))

# (c) algebra of the stabiliser
TH = np.array(m.THETAS)                               # 21 x NX x NX (real generators on coordinates)
A = np.array([th @ xw for th in TH]).T                # NX x 21
U, s, Wt = np.linalg.svd(A, full_matrices=True)
ns = Wt[np.sum(s > 1e-7 * s[0]):]                    # coefficient rows of unbroken generators
print('unbroken dim', len(ns), ' singular values near zero:', np.sort(s)[:12])
G = np.einsum('ka,aij->kij', ns, TH)                  # unbroken generators on coordinates
def coeffs(Mx):                                       # expand a matrix in the G basis (least squares)
    Gm = G.reshape(len(G), -1).T; c, res, *_ = np.linalg.lstsq(Gm, Mx.reshape(-1), rcond=None); return c, np.linalg.norm(Gm @ c - Mx.reshape(-1))
k = len(G); f = np.zeros((k, k, k)); clos = 0
for i in range(k):
    for j in range(k):
        c, r = coeffs(G[i] @ G[j] - G[j] @ G[i]); f[i, j] = c; clos = max(clos, r)
print('closure residual', clos)
for nm, sl in (('su4', slice(0, 15)), ('su2L', slice(15, 18)), ('su2R', slice(18, 21))):
    sv = np.linalg.svd(A[:, sl], compute_uv=False)
    print(f'dim(stab cap {nm}) = {int(np.sum(sv < 1e-7 * s[0]))}')
# projections of the stabiliser onto each factor (rank of the coefficient block)
for nm, sl in (('su4', slice(0, 15)), ('su2L', slice(15, 18)), ('su2R', slice(18, 21))):
    print(f'rank of projection of stab onto {nm} = {np.linalg.matrix_rank(ns[:, sl], tol=1e-7)}')
ad = np.array([f[i].T for i in range(k)])            # ad(e_i)_{lj} = f_{ij}^l
Kf = np.einsum('iab,jba->ij', ad, ad)                 # Killing form
print('Killing form eigenvalues:', np.round(np.linalg.eigvalsh(Kf), 5))
# centre = common kernel of ad
cen = np.linalg.svd(np.concatenate(ad, axis=0), compute_uv=False)
print('centre dim', int(np.sum(cen < 1e-8 * cen.max())))
# simple ideals: eigen-decomposition of a generic element of the commutant of ad (Casimir trick): use Killing-orthogonal
# projectors via block structure of the matrix sum_i ad_i ad_i^T
Mblk = sum(a @ a.T for a in ad)
w, Vv = np.linalg.eigh(Mblk)
print('blocks of sum ad ad^T eigenvalues:', np.round(w, 5))
# connectivity: ideals = connected components of the graph of nonzero structure constants in a Killing-diagonal basis
wk, Q = np.linalg.eigh(Kf); Gq = np.einsum('ij,jab->iab', Q.T, G)
fq = np.zeros((k, k, k))
for i in range(k):
    for j in range(k):
        c, _ = coeffs(Gq[i] @ Gq[j] - Gq[j] @ Gq[i]); fq[i, j] = Q.T @ c
adj = (np.abs(fq).sum(axis=2) + np.abs(fq).sum(axis=1).T) > 1e-6
comp = -np.ones(k, int); cc = 0
for i in range(k):
    if comp[i] >= 0: continue
    stack = [i]; comp[i] = cc
    while stack:
        a = stack.pop()
        for b in range(k):
            if (adj[a, b] or adj[b, a]) and comp[b] < 0: comp[b] = cc; stack.append(b)
    cc += 1
nsq = Q.T @ ns                                        # Killing-diagonal unbroken generators in the 21 PS generators
for c_ in range(cc):
    idx = np.where(comp == c_)[0]
    rows = nsq[idx]
    print(f'ideal {c_}: dim {len(idx)}, weight on SU(4) {np.sum(rows[:, :15]**2):.3f}, SU(2)_L {np.sum(rows[:, 15:18]**2):.3f}, '
          f'SU(2)_R {np.sum(rows[:, 18:]**2):.3f}')

# (a) crossings
print()
for fm in (0.925, 0.9334, 0.9342, 0.9350, 0.940):
    run = gx.make_run(1e16, 1.0, rx.pattern('D', fm), 'S2R')
    ts = np.linspace(run.tb, run.tend, 600)
    vals = np.array([IV @ run.c(t) for t in ts])
    out = []
    for j, nm in enumerate(('D5', 'winner')):
        neg = np.where(vals[:, j] <= 0)[0]
        if not len(neg): out.append((nm, None)); continue
        i = neg[0]; tz = brentq(lambda t: IV[j] @ run.c(t), ts[i], ts[i - 1], xtol=1e-12)
        out.append((nm, tz))
    tD5 = out[0][1]; tw = out[1][1]
    msg = f'f {fm:.4f}: V4(Lb) D5 {vals[0,0]:.6f} winner {vals[0,1]:.6f} (expect lamN/4 = 0.25); '
    msg += f'zero of D5 at mu {rx.MR*math.exp(tD5):.5e}, winner at {rx.MR*math.exp(tw):.5e}  -> first: {"winner" if tw > tD5 else "D5"} (dt = {tw - tD5:+.4f})'
    # local minimisation from the winner at D5's zero
    v, xl = rx.minimise_from(run.c(tD5), xw)
    msg += f'; at D5 zero: local min from winner V = {v:+.3e} ({rx.fmt_desc(xl)[:60]}..., unbroken {rx.unbroken_dim(xl)})'
    print(msg, flush=True)
