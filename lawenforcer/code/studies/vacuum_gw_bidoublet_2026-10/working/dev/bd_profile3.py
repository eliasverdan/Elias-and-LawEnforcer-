"""GEMM data dependence test (code test)."""
import os, sys, time, pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '6')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import bd_common as BC
import numpy as np
import e2e_common as EC
E = BC.setup()
lam0 = E['lam_spec'] + 1.07*E['lam_X']
pot = BC.Pot80(lam0, E['Y0'], E['g0'], np.log(0.3), E['Y0'])
L = pot.L
rng = np.random.default_rng(1)
n = 120
X = rng.normal(size=(80, n))*0.1
def tm(label, f, rep=3):
    t = time.time()
    for _ in range(rep): r = f()
    print(f'{label}: {(time.time() - t)/rep*1e3:.1f} ms', flush=True); return r
XX = (X[:, None, :]*X[None, :, :]).reshape(6400, n)
LQ = L @ XX
S = np.moveaxis(LQ.reshape(80, 80, n), 2, 0)/2
e, U = np.linalg.eigh(S)
Wm = BC._sym_apply(U, EC.dfs(e, pot.mu2))
WfT = np.ascontiguousarray(Wm.reshape(n, 6400).T)
nz = np.abs(WfT[WfT != 0])
print('WfT: min |nonzero|', nz.min(), 'n subnormal', int(np.sum(nz < 2.3e-308)), 'max', nz.max(), flush=True)
nzL = np.abs(L[L != 0]); print('L: min |nonzero|', nzL.min(), 'n subnormal', int(np.sum(nzL < 2.3e-308)), 'frac zero', 1 - nzL.size/L.size, flush=True)
R = rng.normal(size=(6400, n))
tm('L @ XX', lambda: L @ XX)
tm('L @ WfT', lambda: L @ WfT)
tm('L @ random', lambda: L @ R)
tm('L @ XX again', lambda: L @ XX)
Wc = WfT.copy(); Wc[np.abs(Wc) < 1e-200] = 0.0
tm('L @ WfT flushed', lambda: L @ Wc)
