_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, time, pathlib
import numpy as np
W1DIR = pathlib.Path(str(_REPO / "code/studies/gauge_loop_so77_2026-11-05/w1"))
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from w1_rg import W1, orbit_info, is_D5, special_starts
from fastv2 import FastV2, sphere_min_lbfgs
w = W1(); C = w.C; sp = special_starts(w)
rng = np.random.default_rng(1)
t0 = time.time(); fv = FastV2(w, w.cN); print('FastV2 build', round(time.time() - t0, 3))
X = rng.normal(size=(2000, C.n)); X /= np.linalg.norm(X, axis=1, keepdims=True)
t0 = time.time(); V, G = fv.val_grad(X); print('batch 2000 val_grad', round(time.time() - t0, 3))
t0 = time.time(); B = np.array([w.M.B.val(x) for x in X[:200]]); print('basis val x200', round(time.time() - t0, 3), B.shape)
S = np.array(list(sp.values()) + [rng.normal(size=C.n) for _ in range(16)])
t0 = time.time(); pol = sphere_min_lbfgs(fv, S, gtol=1e-10, ftol=1e-14); print('lbfgs 27 starts', round(time.time() - t0, 1), pol[0][0])
# basis rms scale
s = np.sqrt((B**2).mean(axis=0)); print('rms scale', np.round(s, 4))
print('deg', w.deg.tolist())
