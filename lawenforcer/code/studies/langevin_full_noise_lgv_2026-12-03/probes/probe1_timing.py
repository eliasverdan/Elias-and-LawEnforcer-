import sys, pathlib, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from lgv_engine import *
P, tun = setup(1.0)
rng = np.random.default_rng(1)
y = P.y_fv.copy()
t = time.time()
for i in range(20):
    v, g = P.V_and_grad(y + 0.1 * rng.normal(size=DIM), 'F')
log(f'V_and_grad: {(time.time() - t) / 20 * 1e3:.1f} ms per call')
# block structure of the union support of G and the vector/fermion pieces
S = np.zeros((VC.N, VC.N), bool)
for a in range(DIM):
    for b in range(DIM):
        S |= np.abs(P.G[a, b]) > 1e-14
S |= np.diag(VC.PDN > 0)
from scipy.sparse.csgraph import connected_components
nc, lab = connected_components(S.astype(int), directed=False)
sizes = np.bincount(lab)
log(f'scalar blocks: {nc}, sizes {sorted(sizes.tolist(), reverse=True)[:40]}')
log(f'nnz fraction of G: {np.mean(np.abs(P.G) > 1e-14):.4f}')
