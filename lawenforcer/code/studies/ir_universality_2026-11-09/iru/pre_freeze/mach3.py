_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, pathlib
import numpy as np
W1DIR = pathlib.Path(str(_REPO / "code/studies/gauge_loop_so77_2026-11-05/w1"))
d = np.load(W1DIR / 'w1_fit.npz', allow_pickle=True)
print(d.files)
Gm, Pm, pq, deg = d['Gm'], d['Pm'], d['pq'], d['deg']
print('Pm', Pm.shape, 'Pm^2-1', np.abs(Pm @ Pm - np.eye(len(Pm))).max(), 'trace', np.trace(Pm))
rng = np.random.default_rng(0); c = rng.normal(size=37)
b1 = 0.5 * np.einsum('mkl,k,l->m', Gm, Pm @ c, Pm @ c); b2 = Pm @ (0.5 * np.einsum('mkl,k,l->m', Gm, c, c))
print('parity equivariance of scalar beta:', np.abs(b1 - b2).max() / np.abs(b2).max())
ev, U = np.linalg.eigh((Pm + Pm.T) / 2); print('Pm symmetric?', np.abs(Pm - Pm.T).max(), 'eigs +1:', int((ev > 0.5).sum()), '-1:', int((ev < -0.5).sum()))
print('pq of Pm-image consistent:', [(int(pq[i]), [int(pq[j]) for j in np.nonzero(np.abs(Pm[:, i]) > 1e-9)[0]]) for i in range(37)][:12])
# PQ-neutral invariance: beta of a pq-neutral c has zero pq-charged components?
c0 = np.where(pq == 0, c, 0.0); b = 0.5 * np.einsum('mkl,k,l->m', Gm, c0, c0); print('PQ-neutral subspace invariant:', np.abs(b[pq != 0]).max())
print('Tkeys', d['Tkeys'].tolist(), 'Fkeys', d['Fkeys'].tolist())
