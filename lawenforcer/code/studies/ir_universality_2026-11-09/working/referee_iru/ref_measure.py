"""Referee: what the protocol's measure (uniform in the scaled coordinates y = S c) does. For the protocol's draw
c0(sigma) in E0 (no acceptance), the spread of V_c0(x)/V_cN(x) over draws, at W1's special directions and at random
directions; and the same for a Gaussian ball in the natural metric M of equal typical size on random directions.
No minimisation; library values only."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
from scipy.linalg import orth
from ref_common import Ref, HERE
sys.stdout.reconfigure(encoding='utf-8')
u = Ref(); rng = np.random.default_rng(99)
Q = u.Q['E0']; Qy = orth(u.s[:, None] * Q); yN = u.s * u.cN; nyN = np.linalg.norm(yN)
VN = u.LibI @ u.cN                      # 0.25 everywhere
names = u.spnames
mv = np.load(HERE / 'ref_metric_nullspace.npy')[0]; M = np.zeros((u.K, u.K)); kk = 0
for a in range(u.K):
    for b in range(a, u.K):
        M[a, b] = M[b, a] = mv[kk]; kk += 1
if np.linalg.eigvalsh(M).max() < 0:
    M = -M
Lch = np.linalg.cholesky(Q.T @ M @ Q); nNM = float(np.sqrt(u.cN @ M @ u.cN))
def draw_y(sigma):
    eta = rng.normal(size=Qy.shape[1]); eta /= np.linalg.norm(eta)
    y0 = yN / nyN + sigma * (Qy @ eta); y0 *= nyN / np.linalg.norm(y0); return y0 / u.s
def draw_M(sigma):
    z = rng.normal(size=Q.shape[1]); z /= np.linalg.norm(z); return u.cN + sigma * nNM * (Q @ np.linalg.solve(Lch.T, z))
print('s_k (rms of I_k on random unit vectors): min %.2e max %.2e ratio %.0f' % (u.s.min(), u.s.max(), u.s.max() / u.s.min()))
for nm, fn, sigs in (('protocol measure (y)', draw_y, (0.03, 0.1, 0.3, 1.0)), ('natural metric M', draw_M, (0.2, 0.5, 1.0))):
    for sg in sigs:
        C = np.array([fn(sg) for _ in range(400)])
        Rv = (C @ u.LibI.T) / VN[None, :] - 1.0          # relative change of V at each library direction
        rnd = Rv[:, 11:2011]; spc = Rv[:, :11]
        pre = float(((C @ u.LibI.T).min(axis=1) > 0).mean())
        print(f'{nm}, sigma {sg}: rms of dV/V_N at random directions {np.sqrt((rnd**2).mean()):.3f}; at special directions: ' +
              ', '.join(f'{names[j]} {np.sqrt((spc[:, j]**2).mean()):.2f}' for j in (0, 3, 5, 6, 7)) +
              f'; |c0|/|cN| median {np.median(np.linalg.norm(C, axis=1)) / np.linalg.norm(u.cN):.2f}; library-prescreen pass {pre:.2f}')
