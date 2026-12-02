"""verify_timing.py -- agent "verifier", 28 Sep 2026 (pre-freeze budget check for protocol_v2.txt sec. 12; not a test).

The S1 budget lines of protocol_v2.txt are estimates (fix log OPEN 5). This times the dominant linear algebra with the
frozen runtime (numpy from SR/scripts/_deps, imported through pt_engine first):
  (1) the N_f = 3 menu null-space step: SVD of a 4608 x 18432 real matrix (full_matrices=False, with V^T), as in
      inv_family_menu_check.menu_basis scaled to 3 families (96 x 96 complex operators = 18432 real coordinates);
  (2) one S1(i) span step: SVD of a 4100 x 18432 real matrix (1600 first-order + 2000 + 500 second-order samples);
  (3) one principal-angle residual between two 1500-dimensional subspaces of R^18432 (QR + SVD of (1 - Q Q^T) Q').
Random dense matrices of the stated shapes are used (the true matrices are sparser; this is an upper-side estimate
of the dense-LAPACK cost). Nothing is written except stdout.
"""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts'))
import pt_engine  # noqa: E402,F401
import numpy as np  # noqa: E402

print('numpy', np.__version__)
rng = np.random.default_rng(1)
for (m, n, lab) in ((4608, 18432, 'N_f = 3 menu (4608 generators x 18432)'), (4100, 18432, 'S1(i) span (4100 samples x 18432)')):
    A = rng.standard_normal((m, n))
    t = time.time()
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    print('%-44s SVD with V^T: %.1f s ; memory of A ~ %.2f GB' % (lab, time.time() - t, A.nbytes / 1e9), flush=True)
    del A, u, s, vt
k = 1500
Q, _ = np.linalg.qr(rng.standard_normal((18432, k)))
Qp, _ = np.linalg.qr(Q @ rng.standard_normal((k, k)) + 1e-3 * rng.standard_normal((18432, k)))
t = time.time()
R = Qp - Q @ (Q.T @ Qp)
smax = np.linalg.svd(R, compute_uv=False)[0]
print('principal-angle residual (k = %d): %.3e in %.1f s' % (k, smax, time.time() - t))
print('done')
