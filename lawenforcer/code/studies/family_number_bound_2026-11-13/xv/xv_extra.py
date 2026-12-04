# Check XV, small extra: which product directions M (x) q (M 4x4 colour-symmetric, q 2x2 SU(2)_R-symmetric) see R^4.
# Expectation [NMIN A4]: I_R4 is proportional to det(M) (t.t)^2, i.e. det(M) det(q)^2: colour rank 4 AND q invertible.
import sys, pathlib, pickle, math
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W1DIR = HERE.parents[1] / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from fields import Content
C = Content(with_sigma=False); T = pickle.load(open(HERE / 'xv_dense.pkl', 'rb'))['R^4'][1]
def Ihat(M, q):
    phi = C.assemble({'R': np.kron(M, q).reshape(4, 2, 4, 2).astype(complex)}); phi /= np.linalg.norm(phi)
    z = C.z(phi, 'R'); return 4 * abs(np.einsum('klmn,k,l,m,n->', T, z, z, z, z)) / 0.75
rng = np.random.default_rng(1)
rows = [('1_4 (x) 1_2  (S8)', np.eye(4), np.eye(2)), ('1_4 (x) diag(1,0)  (null triplet)', np.eye(4), np.diag([1.0, 0])),
        ('diag(1,1,1,0) (x) 1_2  (colour rank 3)', np.diag([1.0, 1, 1, 0]), np.eye(2)),
        ('e4e4^T (x) 1_2  (Sinv)', np.diag([0, 0, 0, 1.0]), np.eye(2)),
        ('diag(1,1,1,0.3) (x) 1_2', np.diag([1, 1, 1, 0.3]), np.eye(2)), ('1_4 (x) diag(1,0.3)', np.eye(4), np.diag([1, 0.3]))]
print('|Ihat_R4|/N on product directions M (x) q (unit norm); and det(M) det(q)^2 / (|M|^4 |q|^4) x 64 for comparison')
for name, M, q in rows:
    pred = 64 * abs(np.linalg.det(M)) * abs(np.linalg.det(q)) ** 2 / (np.linalg.norm(M) ** 4 * np.linalg.norm(q) ** 4)
    print('  %-40s %.6f   %.6f' % (name, Ihat(M, q), pred))
for _ in range(3):
    M = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); M = M + M.T
    q = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); q = q + q.T
    pred = 64 * abs(np.linalg.det(M)) * abs(np.linalg.det(q)) ** 2 / (np.linalg.norm(M) ** 4 * np.linalg.norm(q) ** 4)
    print('  %-40s %.6f   %.6f' % ('random complex symmetric M, q', Ihat(M, q), pred))
