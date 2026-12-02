"""Code test: sparsity of the run quartic tensor after one RK4 step (only the sparsity pattern is looked at)."""
import os, sys, time, pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '8')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import bd_common as BC
import numpy as np
E = BC.setup()
lam0 = E['lam_spec'] + 1.07*E['lam_X']
L0 = BC.Lmat(lam0)
mx = np.max(np.abs(L0))
for thr in (0.0, 1e-16, 1e-14):
    print(f't = 0: fraction |L| > {thr:g} max: {float(np.mean(np.abs(L0) > thr*mx)):.5f}', flush=True)
t = time.time()
la, Ya, ga, ma, od = BC.rk4m_step(E['eng'], lam0, E['Y0'], E['g0'], np.array([0., 0., 1.]), -0.5)
print(f'RK4 step: {time.time() - t:.0f} s', flush=True)
L1 = BC.Lmat(la)
mx = np.max(np.abs(L1))
for thr in (0.0, 1e-18, 1e-16, 1e-15, 1e-14, 1e-13, 1e-12):
    print(f't = -0.5: fraction |L| > {thr:g} max: {float(np.mean(np.abs(L1) > thr*mx)):.5f}', flush=True)
nz0 = np.abs(L0) > 0
new = (np.abs(L1) > 1e-13*mx) & ~nz0
print('entries above 1e-13 max that were zero at t = 0:', int(new.sum()), flush=True)
small = (np.abs(L1) > 0) & (np.abs(L1) <= 1e-13*mx)
print('nonzero entries at or below 1e-13 max:', int(small.sum()), 'their max', float(np.max(np.abs(L1[small]))) if small.any() else 0.0, flush=True)
import scipy.sparse as sp
Ls = sp.csr_matrix(np.where(np.abs(L1) > 1e-13*mx, L1, 0.0))
rng = np.random.default_rng(3)
X = rng.normal(size=(6400, 120))
t = time.time(); A = L1 @ X; t1 = time.time() - t
t = time.time(); B = Ls @ X; t2 = time.time() - t
print(f'dense GEMM {t1*1e3:.0f} ms, sparse {t2*1e3:.0f} ms (nnz {Ls.nnz}), rel diff {np.max(np.abs(A - B))/np.max(np.abs(A)):.1e}', flush=True)
x = rng.normal(size=6400)
t = time.time()
for _ in range(10): L1 @ x
t1 = (time.time() - t)/10
t = time.time()
for _ in range(10): Ls @ x
t2 = (time.time() - t)/10
print(f'dense GEMV {t1*1e3:.1f} ms, sparse {t2*1e3:.2f} ms', flush=True)
