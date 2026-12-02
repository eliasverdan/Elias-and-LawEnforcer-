"""Profile the pieces of Pot80.batch (code test, random points, tree tensors at t = 0)."""
import os
import sys
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '6')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import bd_common as BC  # noqa: E402
import numpy as np  # noqa: E402
import e2e_common as EC  # noqa: E402

E = BC.setup()
lam0 = E['lam_spec'] + 1.07*E['lam_X']
pot = BC.Pot80(lam0, E['Y0'], E['g0'], np.log(0.3), E['Y0'], M2=BC.M2_of(np.array([-3e-3, 2e-3, 1e-2])))
rng = np.random.default_rng(1)
n = 120
X = rng.normal(size=(80, n))*0.1
L = pot.L


def tm(label, f, rep=3):
    t = time.time()
    for _ in range(rep):
        r = f()
    print(f'{label}: {(time.time() - t)/rep*1e3:.1f} ms', flush=True)
    return r


XX = tm('XX', lambda: (X[:, None, :]*X[None, :, :]).reshape(6400, n))
LQ = tm('L @ XX', lambda: L @ XX)
tm('V4 einsum', lambda: np.einsum('kn,kn->n', XX, LQ)/24)
tm('mass einsum', lambda: 0.5*np.einsum('an,ab,bn->n', X, pot.M2, X))
tm('G4 einsum', lambda: np.einsum('abn,bn->an', LQ.reshape(80, 80, n), X)/6)
S = tm('S build', lambda: pot.M2[None] + np.moveaxis(LQ.reshape(80, 80, n), 2, 0)/2)
e, U = tm('eigh 80', lambda: np.linalg.eigh(S))
Wm = tm('Wm', lambda: BC._sym_apply(U, EC.dfs(e, pot.mu2)))
GW_ = tm('Wm @ L', lambda: Wm.reshape(n, 6400) @ L)
tm('GW einsum', lambda: np.einsum('nab,bn->an', GW_.reshape(n, 80, 80), X))
wv = tm('wv', lambda: pot.w[None, :, None]*np.einsum('xab,bn->nxa', BC.THETA, X))
MV = tm('MV', lambda: np.einsum('nxa,nya->nxy', wv, wv))
e2, U2 = tm('eigh 21', lambda: np.linalg.eigh(MV))
u = tm('u', lambda: BC._sym_apply(U2, EC.dfv(e2, pot.mu2)) @ wv)
tm('vec grad einsum', lambda: 2*np.einsum('x,xac,nxa->cn', pot.w, BC.THETA, u))
tm('vec grad tensordot', lambda: 2*np.tensordot(pot.w[:, None, None]*BC.THETA, u, axes=([0, 1], [1, 2])))
M = tm('M', lambda: np.einsum('an,aij->nij', X, pot.Y))
Md = np.conj(np.swapaxes(M, 1, 2))
e3, U3 = tm('eigh 16', lambda: np.linalg.eigh(M @ Md))
F = BC._sym_apply(U3, EC.dfF(e3, pot.mu2))
tm('ferm grad einsum', lambda: 2*np.real(np.einsum('aij,nji->an', pot.Y, Md @ F)))
tm('wall', lambda: BC.wall80_batch(X, pot.Y0))
tm('full batch', lambda: pot.batch(X))
x = X[:, 0]
tm('single', lambda: pot(x), rep=10)
xx = np.kron(x, x)
tm('single L @ xx', lambda: L @ xx, rep=10)
