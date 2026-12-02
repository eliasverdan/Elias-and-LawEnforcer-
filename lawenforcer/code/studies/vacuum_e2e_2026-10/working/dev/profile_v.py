# development profiling only (no test values used)
import sys, time, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import e2e_common as EC
cp = EC.cfg_params('R'); rng = np.random.default_rng(1); q = rng.normal(size=72)*0.08; m0 = -3e-3; k = 1.07
def tm(f, n=50):
    t = time.time()
    for _ in range(n): f()
    return (time.time() - t)/n*1e3
print('hess_tree  ', round(tm(lambda: EC.hess_tree(q, m0, k)), 3), 'ms')
Hs = EC.hess_tree(q, m0, k)
print('eigh72     ', round(tm(lambda: np.linalg.eigh(Hs)), 3), 'ms')
W = np.eye(72)
print('contract   ', round(tm(lambda: EC.hloop_grad_contract(q, k, W)), 3), 'ms')
print('vec_part   ', round(tm(lambda: EC.vec_part(q, cp['mu2'])), 3), 'ms')
print('ferm_part  ', round(tm(lambda: EC.ferm_part(q, cp['mu2'])), 3), 'ms')
print('phi_part   ', round(tm(lambda: EC.phi_part(q, cp['mu2'], 0.0)), 3), 'ms')
print('wall_part  ', round(tm(lambda: EC.wall_part(q, cp['mu2'])), 3), 'ms')
print('tree+grad  ', round(tm(lambda: (EC.V_tree(q, m0, k), EC.grad_tree(q, m0, k))), 3), 'ms')
print('total      ', round(tm(lambda: EC.V_and_grad(q, m0, k, cp)), 3), 'ms')
H = EC.H_of(q); G = H @ H.conj().T; Hd = H.conj().T
print(' dG build  ', round(tm(lambda: EC.BS @ Hd + H[None] @ EC.BSd), 3), 'ms')
print(' GB einsum ', round(tm(lambda: np.einsum('ij,ajk->aik', G, EC.BS)), 3), 'ms')
print(' THH einsum', round(tm(lambda: np.einsum('xab,b->xa', EC.THH, q)), 3), 'ms')
