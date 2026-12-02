"""Referee: QFP's own certificate family (IRU's library, positive-definite A only) continued above f_max = 1.2
(pattern D, W1 gauge couplings, y3 = 0.45848). Where does its best margin change sign? Usage: python ref_libf.py"""
import sys, json
import numpy as np
from ref_lib import Ref, G0, fam_of, IRUDIR
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K
PI = np.load(IRUDIR / 'iru_cache.npz')['LibI']
Ai = []; keep = []
for j, p in enumerate(PI):
    A = r.A_fit(p); lam = np.linalg.eigvalsh(A)
    if lam[0] > 1e-10 * lam[-1]:
        keep.append(j); Ai.append(np.linalg.cholesky(np.linalg.inv(A)).astype(np.float32))
keep = np.array(keep); Pk = PI[keep]; L = np.array(Ai)
print(len(keep), 'of', len(PI), 'library directions have positive-definite A', flush=True)
out = {}
for f in [1.2, 1.3, 1.4, 1.42, 1.44, 1.46, 1.48, 1.5, 1.52, 1.54, 1.56, 1.6, 1.8, 2.0]:
    s, d = r.sd(dict(G0), fam_of(f, 'D'))
    q = np.einsum('jkl,jk->jl', L, Pk * d[None, :]); m = Pk @ s - 0.5 * np.sum(q.astype(float) ** 2, axis=1)
    j = int(np.argmax(m)); out[str(f)] = float(m[j])
    i0 = int(np.where(keep == 14704)[0][0])
    print(f'f_max {f}: best margin over the library {m[j]:+.4f} (index {keep[j]}); direction 14704: {m[i0]:+.4f}', flush=True)
json.dump(out, open('ref_libf.json', 'w'))
