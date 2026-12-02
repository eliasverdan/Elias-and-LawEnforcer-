"""Profile pieces of the faster batch (code test)."""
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
LQ = tm('L @ XX', lambda: L @ XX)
S = pot.M2[None] + np.moveaxis(LQ.reshape(80, 80, n), 2, 0)/2
e, U = tm('eigh 80 stack', lambda: np.linalg.eigh(S))
e2 = tm('eigvalsh 80 stack', lambda: np.linalg.eigvalsh(S))
Wm = tm('Wm', lambda: BC._sym_apply(U, EC.dfs(e, pot.mu2)))
Wf = Wm.reshape(n, 6400)
tm('L @ Wf.T (view)', lambda: L @ Wf.T)
WfT = np.ascontiguousarray(Wf.T)
tm('L @ contiguous WfT', lambda: L @ WfT)
tm('ascontiguous copy', lambda: np.ascontiguousarray(Wf.T))
tm('Wf @ L', lambda: Wf @ L)
tm('XX build', lambda: (X[:, None, :]*X[None, :, :]).reshape(6400, n))
tm('wvT', lambda: np.ascontiguousarray(np.transpose((pot.WTH @ X).reshape(21, 80, n), (2, 0, 1))))
tm('full batch', lambda: pot.batch(X))
tm('wall', lambda: BC.wall80_batch(X, pot.Y0))
M = np.tensordot(X.T, pot.Y, axes=(1, 0))
tm('tensordot M', lambda: np.tensordot(X.T, pot.Y, axes=(1, 0)))
Md = np.conj(np.swapaxes(M, 1, 2))
tm('eigh 16 stack', lambda: np.linalg.eigh(M @ Md))
import threadpoolctl
print(threadpoolctl.threadpool_info() if hasattr(threadpoolctl, 'threadpool_info') else 'no tpc')
