"""Controls of poly13.npz: the polynomial two-loop beta against GL-C's Model.beta2 (direct functional evaluation at
44 sample points, subspace fit) at random couplings and random points of the 13-dim subspace; the O(128) control;
one-loop W1 engine against GL-C's sample-point one-loop beta. Usage: py -3.11 validate_poly.py > validate_poly.log"""
import sys, math, time
import numpy as np
import tl_paths
import glc_common as G
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time()
m = G.Model(npts=44, verbose=False); w = m.w
poly = T.Poly()
d = poly.d
print('precompute residuals:', {str(k): float(v) for k, v in zip(d['res_names'], d['res_vals'])})
print('quadratic-form check (direct forms vs functional L2Y/L2S/L2g):', float(d['quadchk']))
U = poly.U
print('U orthonormal:', np.abs(U.T @ U - np.eye(13)).max(), '; cN in span:', np.linalg.norm(w.cN - U @ (U.T @ w.cN)))
rng = np.random.default_rng(77)
# O(128) control
n = 128
for lam in (0.5, 2.0):
    b2 = poly.beta2_c(lam * w.cN, {'4': 0.0, 'L': 0.0, 'R': 0.0}, [{'f': 0.0, 'y': 0.0}] * 3)
    ref = -12 * (3 * n + 14) * lam ** 3 * w.cN / G.K16 ** 2
    print(f'O(128) control lambda_N = {lam}: max rel. dev. from -12(3n+14) lam^3 c_N: {np.abs(b2 - ref).max() / np.abs(ref).max():.2e}')
worst = 0.0
for trial in range(4):
    if trial == 0:
        c = 1.0 * w.cN; g = dict(G.G0); fam = G.fam0_of(0.5681, 'D')
    else:
        a = rng.normal(size=13) * 0.4; c = U @ a + 0.5 * w.cN
        g2 = rng.uniform(0.4, 1.0); g = {'4': rng.uniform(0.4, 1.0), 'L': g2, 'R': g2}
        fam = [{'f': rng.uniform(0.2, 1.0), 'y': rng.uniform(0.2, 1.0)} for _ in range(3)]
    t1 = time.time()
    bref, dg = m.beta2(c, g, fam, fit='sym', return_parts=True)
    a = U.T @ c
    pc = poly.pieces_a(a, g, fam)
    b = U @ sum(pc.values()) / G.K16 ** 2
    sc = np.abs(bref).max()
    dev = np.abs(b - bref).max() / sc; worst = max(worst, dev)
    P = dg['parts']; K2 = G.K16 ** 2
    def cmp(mine, ref):
        return np.abs(U @ mine / K2 - ref).max() / max(np.abs(ref).max(), 1e-300)
    sub = dict(l2g2=cmp(pc['l2g2'], P['L2S'] + P['L2g']), l2y2=cmp(pc['l2y2'], P['L2Y']), g6=cmp(pc['g6'], P['A6'] + P['AS'] + P['Ag']),
               y6=cmp(pc['y6'], P['H6']), g2y4=cmp(pc['g2y4'], P['HSF']), g4y2=cmp(pc['g4y2'], P['BY']),
               rest=cmp(pc['l3'] + pc['l1g4'] + pc['l1y4'] + pc['l1g2y2'], P['Lbar3'] + P['Hlam'] + P['Alam'] + P['Abarlam'] + dg['wf']))
    print(f'trial {trial}: total max rel. dev. {dev:.2e} (GL-C fit residual {dg["fit_res"]:.1e}); by piece: '
          + ', '.join(f'{k} {v:.1e}' for k, v in sub.items()) + f'; {time.time() - t1:.0f} s', flush=True)
    # one-loop: W1 engine vs sample-point functional
    if trial in (0, 1):
        b1e = w.beta_c(c, g, fam); b1s = m.beta1_sample(c, g, fam)
        print(f'   one-loop W1 engine vs GL-C sample-point functional: {np.abs(b1e - b1s).max() / np.abs(b1e).max():.2e}', flush=True)
print(f'worst total deviation {worst:.2e}; done in {time.time() - t0:.0f} s')
