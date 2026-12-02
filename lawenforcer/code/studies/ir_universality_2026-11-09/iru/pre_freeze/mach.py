_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, time, pathlib
import numpy as np
W1DIR = pathlib.Path(str(_REPO / "code/studies/gauge_loop_so77_2026-11-05/w1"))
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from w1_rg import W1, FastV, sphere_min, orbit_info, is_D5, special_starts
t0 = time.time(); w = W1(); print('W1 loaded', round(time.time() - t0, 1), 's; K =', w.K, 'n =', w.C.n)
Gm = w.Gm; cN = w.cN
print('Gm symmetric in last two:', np.abs(Gm - Gm.transpose(0, 2, 1)).max())
b = 0.5 * np.einsum('mkl,k,l->m', Gm, cN, cN)
a = (b @ cN) / (cN @ cN); print('cN fixed ray residual:', np.linalg.norm(b - a * cN) / np.linalg.norm(b), 'a =', a, '(expect 2(n+8) =', 2 * (w.C.n + 8), ')')
M = np.einsum('mkl,k->ml', Gm, cN)
ev = np.linalg.eigvals(M); ev = np.sort(ev.real)
print('eigs of Gm(cN,.)/a:', np.round(ev / a, 4))
print('pq flags:', w.pq, 'deg shape', w.deg.shape)
sp = special_starts(w); print(list(sp))
fv = FastV(w, cN); rng = np.random.default_rng(0)
t0 = time.time(); pol, f = sphere_min(fv, w.C.n, rng.normal(size=(16, w.C.n)), iters=500); print('sphere_min 16x500:', round(time.time() - t0, 1), 's, min', pol[0][0])
