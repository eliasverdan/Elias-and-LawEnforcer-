"""Referee: independent check of PQ-charged one-loop coefficients. For Q in (84, 86):
 sum_k Gm[m,k,Q] cN_k  vs  proj[(phi.phi) Lap Q + 2 phi.H_Q.phi]  with H_N = (phi.phi) I + 2 phi phi^T analytic,
 and Gm[m,Q,Q'] for (86,86), (84,86) vs fresh projection of Tr(H_Q H_Q') on new random points (seed 4242)."""
import sys, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent; GLHE = HERE.parent
sys.path.insert(0, str(GLHE.parent / 'gls'))
import gls_model as gm
M = gm.build(with_sigma=True, basis_file=GLHE / 'basis_191.pkl'); C = M.C; K = M.B.K
d = np.load(GLHE / 'm191' / 'gls_fit_sigma.npz'); Gm = d['Gm']; cN = d['cN']
rng = np.random.default_rng(4242); npts = 260; t0 = time.time()
V = []; rows = {k: [] for k in ('a84', 'a86', 'q8686', 'q8486', 'n0_86')}
for i in range(npts):
    p = rng.normal(size=C.n); pp = p @ p
    V.append(M.B.val(p)); H = np.asarray(M.B.hess(p))
    for Q in (84, 86):
        HQ = H[Q]; HN = pp * np.eye(C.n) + 2 * np.outer(p, p)
        rows[f'a{Q}'].append(np.sum(HN * HQ))
    rows['q8686'].append(0.5 * np.sum(H[86] * H[86])); rows['q8486'].append(np.sum(H[84] * H[86]))
    rows['n0_86'].append(np.sum(H[0] * H[86]))
    if i % 40 == 0: print(i, f'{time.time()-t0:.0f}s', flush=True)
V = np.array(V)
def proj(y):
    c, *_ = np.linalg.lstsq(V, np.array(y), rcond=None); return c, np.linalg.norm(V @ c - y) / np.linalg.norm(y)
print('cN check: proj (phi.phi)^2/4 residual', proj([0]*0 + [ (0) for _ in range(0)]) if False else '')
for Q in (84, 86):
    c, res = proj(rows[f'a{Q}']); ref = np.einsum('mk,k->m', Gm[:, :, Q], cN)
    print(f'analytic Q={Q}: fit res {res:.1e}; max|proj - Gm.cN| {np.abs(c-ref).max():.2e} (scale {np.abs(ref).max():.2f}); diag {c[Q]:.6f} vs {ref[Q]:.6f}; offdiag nonzero {np.sum(np.abs(c)>1e-6)}', flush=True)
for key, (a, b2, fac) in {'q8686': (86, 86, 0.5), 'q8486': (84, 86, 1.0), 'n0_86': (0, 86, 1.0)}.items():
    c, res = proj(rows[key]); ref = fac * (Gm[:, a, b2] + Gm[:, b2, a]) / (2 if a != b2 else 1) * (1 if a != b2 else 1)
    if a == b2: ref = 0.5 * Gm[:, a, a]
    else: ref = 0.5 * (Gm[:, a, b2] + Gm[:, b2, a])
    print(f'{key}: res {res:.1e}; max diff {np.abs(c-ref).max():.2e} scale {np.abs(ref).max():.3f}; PQ of support: nonzero idx<83 {np.sum(np.abs(c[:83])>1e-6)}, >=83 {np.sum(np.abs(c[83:])>1e-6)}', flush=True)
print('T,F charged max', np.abs(d['Tvals'][:, 83:]).max(), np.abs(d['Fvals'][:, 83:]).max(), 'Gm charged<-neutral^2', np.abs(Gm[83:, :83, :83]).max(), 'Gm neutral<-neutral*charged', np.abs(Gm[:83, :83, 83:]).max())
print(f'done {time.time()-t0:.0f}s')
