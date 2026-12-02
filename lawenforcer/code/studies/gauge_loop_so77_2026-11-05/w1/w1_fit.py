"""Fit the one-loop beta-functional structure constants of the W1 model onto the 37-element basis; record the parity
matrix, PQ charges, field degrees, Y2 and C2; build dense coefficient tensors of every basis term for fast evaluation.
Output: w1_fit.npz, w1_dense.pkl."""
import sys, time, pickle, json
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
from ps_model import build
t0 = time.time()
M = build()
C = M.C
M.fit(npts=2 * M.B.K + 16, seed=101)
print(f'fit done in {time.time()-t0:.0f}s; residuals:', {k: f'{v:.1e}' for k, v in M.res.items()})
# parity matrix: I_m(P phi) = sum_n Pm[m,n] I_n(phi)
rng = np.random.default_rng(7)
pts = [rng.normal(size=C.n) for _ in range(2 * M.B.K + 16)]
V = np.array([M.B.val(p) for p in pts]); VP = np.array([M.B.val(C.parity(p)) for p in pts])
Pm, *_ = np.linalg.lstsq(V, VP, rcond=None); Pm = Pm.T
print('parity fit residual', np.linalg.norm(V @ Pm.T - VP) / np.linalg.norm(VP), '; P^2 = 1:', np.abs(Pm @ Pm - np.eye(M.B.K)).max())
# PQ charges (Phi: 1, H_L: 2, H_R: 0) and X charges per basis term
q = {'R': 0, 'L': 2, 'P': 1}
pq = np.array([sum((-1 if cj else 1) * q[f] for f, cj in t[0]) for t in M.B.terms])
# dense tensors per basis term: T[k1,k2,k3,k4] in orthonormal complex coordinates of the slot fields
dense = []
for (slots, spec, neps, part) in M.B.terms:
    ops = [C.basis[f].conj() if cj else C.basis[f] for f, cj in slots]
    lhs = spec.split('->')[0].split(',')
    subs = [L + lhs[s] for s, L in enumerate('ZYXW')] + lhs[len(slots):]
    T = np.einsum(','.join(subs) + '->ZYXW', *ops, *([M.B.EPS] * neps), optimize=True)
    dense.append((tuple(slots), T, part))
pickle.dump(dense, open('w1_dense.pkl', 'wb'))
np.savez('w1_fit.npz', Gm=M.Gm, Tkeys=np.array([f'{a}{b}' for (a, b) in M.Tm]), Tvals=np.array(list(M.Tm.values())),
         Fkeys=np.array([''.join(k) for k in M.Fm]), Fvals=np.array(list(M.Fm.values())), Pm=Pm, pq=pq, deg=M.B.deg,
         groups=np.array(M.B.groups))
json.dump({'Y2': {f'{g}|{s}': v for (g, s), v in M.Y2.items()}, 'C2': {f'{g}|{f}': v for (g, f), v in M.C2.items()},
           'res': M.res, 'K': M.B.K}, open('w1_fit_meta.json', 'w'), indent=1)
print('Y2:', M.Y2); print('C2:', M.C2)
print('PQ charges of basis terms:', pq.tolist())
print(f'total {time.time()-t0:.0f}s')
