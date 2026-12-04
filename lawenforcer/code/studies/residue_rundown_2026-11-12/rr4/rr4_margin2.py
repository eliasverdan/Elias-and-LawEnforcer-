"""rr4_margin2.py - who the competitors of D5 are, at representative D5-first points (post-scan analysis).

For each chosen point: the five pool directions that cross zero soonest after D5, with their class (named / seed /
found by the search), Cartan weight, V_D, stabiliser, and whether each is a LOCAL MINIMUM of the running quartic on
the sphere at its own crossing (L-BFGS started on it returns to it). Usage: python -B rr4_margin2.py > out.txt
"""
import json
import numpy as np
from scipy.optimize import minimize
import rr4_engine as E
import rr4_scan as R

S = R.Setup(verbose=False)
NNAMED = 7; NSEED = len(S.pool_F)
rows = [json.loads(l) for l in open('rr4_scan_G1_run1.jsonl').read().splitlines()][1:]
prev = NSEED
for r0 in rows:                       # regenerate the minimisers the scan found (points at which its pool grew)
    if r0['pool_size'] > prev:
        R.run_point(S, r0['p'])
    prev = r0['pool_size']
print(f'pool: {NNAMED} named, {NSEED - NNAMED} seeds, {len(S.pool_F) - NSEED} found by the search')
print('found directions (Cartan weight, V_D, stabiliser, f-vector):')
for k in range(NSEED, len(S.pool_F)):
    v = S.pool_V[k]
    print(f"   found{k}: {S.pool_F[k][E.I_CARTAN]:.4f}  {E.dterm(v):.4f}  {E.stabiliser_dim(v)}  {np.round(S.pool_F[k], 4)}")


def cls(k):
    return list(S.F0)[k] if k < NNAMED else (f's{k}' if k < NSEED else f'found{k}')


def is_local_min(v, cq):
    Cs = np.einsum('r,rij->ij', cq, E.PSYM_S)
    r = minimize(S.sm._fun, np.concatenate([v.real, v.imag]), args=(Cs,), jac=True, method='L-BFGS-B',
                 options={'maxiter': 400, 'gtol': 1e-10, 'ftol': 1e-15})
    vv = r.x[:30] + 1j * r.x[30:]; vv = vv / np.linalg.norm(vv)
    Fe = E.fvec(vv)
    return np.linalg.norm(Fe - E.fvec(v)) < 1e-4, Fe[E.I_CARTAN]


PTS = [dict(fg=1.0, nf=3, x=0.1, yg=1.07, w20=0.0), dict(fg=1.0, nf=3, x=0.1, yg=1.5, w20=0.0),
       dict(fg=1.0, nf=3, x=0.05, yg=1.07, w20=0.0), dict(fg=1.0, nf=3, x=0.02, yg=1.07, w20=0.0),
       dict(fg=1.0, nf=3, x=0.2, yg=1.5, w20=1.0), dict(fg=1.0, nf=3, x=0.05, yg=1.07, w20=1.0),
       dict(fg=1.633, nf=3, x=0.1, yg=1.5, w20=0.0), dict(fg=1.633, nf=3, x=0.02, yg=1.5, w20=1.0),
       dict(fg=2.83, nf=1, x=0.05, yg=1.5, w20=0.0), dict(fg=2.83, nf=1, x=0.02, yg=1.07, w20=0.0)]
for q in PTS:
    for Y in ('a', 'b'):
        p = dict(g2=0.5, Y=Y, **q)
        r = R.run_point(S, p, keep=True)
        T, C5, tc = r['_T'], r['_C5'], r['t_c']
        Fall = np.array(S.pool_F)
        lam = C5 @ Fall.T
        tx = np.full(len(Fall), np.inf)
        for j in range(len(Fall)):
            idx = np.where(lam[:, j] <= 0)[0]
            if len(idx) and idx[0] > 0:
                i = idx[0]
                tx[j] = T[i - 1] + (T[i] - T[i - 1]) * lam[i - 1, j] / (lam[i - 1, j] - lam[i, j])
            elif len(idx):
                tx[j] = 0.0
        order = [k for k in np.argsort(tx) if k != 0 and np.isfinite(tx[k])][:5]
        print(f"\nf/g {p['fg']} n_f {p['nf']} Y{Y} w20 {p['w20']:.0f} x {p['x']} |y|/g {p['yg']}: first "
              f"{'D5' if r['first']['isD5'] else 'not D5'} at t_c = {tc:.3f}; next directions of the pool:")
        for k in order:
            tq = min(tx[k] * 1.0005 + 1e-6, r['t_end'])
            loc, cart_end = is_local_min(S.pool_V[k], r['_c5'](tq)[0])
            print(f"     {cls(k):12s} t = {tx[k]:6.3f} (+{100 * (tx[k] - tc) / tc:5.1f} %)  Cartan {Fall[k][E.I_CARTAN]:.3f}  "
                  f"V_D {E.dterm(S.pool_V[k]):.3f}  stab {E.stabiliser_dim(S.pool_V[k])}  local minimum at its crossing: "
                  f"{'yes' if loc else 'no (descent ends at Cartan weight %.3f)' % cart_end}")
        mc = r['margin_check']; w = mc['best_nonD5_local_min']
        print(f"     at t = 1.1 t_c: lam(D5) = {mc['lam_D5']:+.5f}; lowest non-D5 local minimum from 36 starts: "
              + (f"lam {w[0]:+.5f}, V_D {w[2]:.3f}, stab {w[3]}" if w else 'none found (every start ends on D5)'))
print('\nrr4_margin2 DONE')
