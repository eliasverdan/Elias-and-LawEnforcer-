"""Referee probe: timing of W1's basis calls (read-only import of W1's engine). No decisive quantity."""
import sys, math, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
W1DIR = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR))
t0 = time.time()
from w1_rg import W1, FastV
w = W1(); C = w.C; B = w.M.B
print('load', round(time.time() - t0, 2), 's; n =', C.n, 'K =', B.K, 'offsets', C.off, flush=True)
rng = np.random.default_rng(0)
p = rng.normal(size=C.n)
t0 = time.time(); v = B.val(p); print('val', round(time.time() - t0, 3), flush=True)
t0 = time.time(); g = B.grad(p); print('grad', round(time.time() - t0, 3), flush=True)
t0 = time.time(); h = B.hess(p); print('hess', round(time.time() - t0, 3), h.shape, flush=True)
t0 = time.time(); fv = FastV(w, w.cN); print('FastV build', round(time.time() - t0, 3), flush=True)
t0 = time.time(); V, G = fv.val_grad(rng.normal(size=(64, C.n))); print('FastV 64 pts', round(time.time() - t0, 3), flush=True)
# consistency FastV vs basis
x = rng.normal(size=C.n)
print('FastV vs basis (norm):', fv.val_grad(x[None, :])[0][0], w.cN @ B.val(x), (x @ x) ** 2 / 4, flush=True)
gb = w.cN @ B.grad(x); print('grad diff', np.abs(fv.val_grad(x[None, :])[1][0] - gb).max(), flush=True)
t0 = time.time(); ev = np.linalg.eigvalsh(np.tensordot(w.cN, h, axes=1)); print('eigvalsh', round(time.time() - t0, 4), flush=True)
print('ys keys', list(w.M.ys), 'MF shape', w.M.ys['f'](x).shape, flush=True)
