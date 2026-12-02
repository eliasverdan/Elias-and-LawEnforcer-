"""Smoke test and controls: timing, memory, own metric derivation, spectrum, K-0 at W, V changes."""
import sys, time, os
sys.dont_write_bytecode = True
t0 = time.time()
import numpy as np
from ref_lib import Ref, load_rows, SETS
sys.stdout.reconfigure(encoding='utf-8')
R = Ref(); b = R.b; u = R.u
print('load sec', round(time.time() - t0, 1), 'certs', len(R.cX), flush=True)
try:
    import psutil
    print('rss MB', psutil.Process().memory_info().rss / 1e6, flush=True)
except Exception as ex:
    print('no psutil', ex)

# ---- own metric derivation: solve for symmetric M with M.Gm totally symmetric, by SVD of the linear conditions ----
Gm = b.Gm; K = b.K
print('Gm symmetric in last two indices:', float(np.abs(Gm - Gm.transpose(0, 2, 1)).max()))
pairs = [(a, c) for a in range(K) for c in range(a, K)]
rows = []
# condition: sum_n M[m,n] Gm[n,k,l] - sum_n M[k,n] Gm[n,m,l] = 0 for m<k, all l
A = np.zeros((K * (K - 1) // 2 * K, len(pairs)))
r = 0
idx = {p: i for i, p in enumerate(pairs)}
for m in range(K):
    for k in range(m + 1, K):
        for n in range(K):
            pm = idx[(min(m, n), max(m, n))]; pk = idx[(min(k, n), max(k, n))]
            A[r:r + K, pm] += Gm[n, k, :]
            A[r:r + K, pk] -= Gm[n, m, :]
        r += K
_, sv, Vt = np.linalg.svd(A, full_matrices=False)
print('own conditions: smallest singular values', sv[-3:][::-1], 'largest', sv[0])
del A
x = Vt[-1]; M2 = np.zeros((K, K))
for (a, c), i in idx.items():
    M2[a, c] = x[i]; M2[c, a] = x[i]
if np.trace(M2) < 0:
    M2 = -M2
M2 *= np.trace(b.M) / np.trace(M2)
print('own M vs B1T M: max rel diff', float(np.abs(M2 - b.M).max() / np.abs(b.M).max()))
print('M eig', np.linalg.eigvalsh(b.M)[[0, -1]], '|cN|_M', b.nNM, '|cN|_2', np.linalg.norm(b.cN))
# restricted to E: is M block-diagonal between E and the parity-odd complement?
Q = b.Q; I = np.eye(K); Podd = I - Q @ Q.T
print('M mixing E / odd (rel):', float(np.abs(Q.T @ b.M @ Podd).max() / np.abs(b.M).max()))
# uniqueness within E only (fewer unknowns: metric on E for the flow restricted to E)
print('dim E', Q.shape[1], 'spectrum/272', np.round(np.sort(b.lam), 8))
# full spectrum of L at cN on all 37 (including parity-odd)
Lfull = np.einsum('mkl,l->mk', Gm, b.cN) / 272.0
ev = np.sort(np.linalg.eigvals(Lfull).real)
print('full 37 spectrum/272:', np.round(ev, 6))
# Euclidean size of the M-unit basis directions and V-changes per unit eps
names = b.names
for i, e in enumerate(b.basis):
    dV = (u.LibI @ e) * b.nNM / (u.LibI @ b.cN)
    print(f'e{i + 1}: |e|_2 {np.linalg.norm(e):.3f}  dV/V per eps on D5_R {dV[names.index("D5_R")]:+.3f} Sinv_R {dV[names.index("Sinv_R")]:+.3f} '
          f'S8_R {dV[names.index("S8_R")]:+.3f} Phi_diag {dV[names.index("Phi_diag")]:+.3f} Phi_up {dV[names.index("Phi_up")]:+.3f} rms lib {np.sqrt((dV[len(names):] ** 2).mean()):.3f}')
# timing: one flow, one xD5, one lib_scan
t1 = time.time(); sol, L = R.flow(b.start(1.0, b.basis[0], 0.0)); t2 = time.time()
xD = R.xD5(sol); t3 = time.time()
ls = R.lib_scan(sol, 0.999 * xD); t4 = time.time()
print('flow sec', t2 - t1, 'xD5', xD, 'sec', t3 - t2, 'lib_scan', ls, 'sec', t4 - t3, flush=True)
rng = np.random.default_rng(0)
t5 = time.time(); val, xx, ns = R.big_search(sol.sol(0.999 * xD), rng); print('big_search', val, ns, 'sec', time.time() - t5, flush=True)
t5 = time.time(); val, xx = b.neg_search(sol.sol(0.999 * xD), [], rng); print('b1t neg_search', val, 'sec', time.time() - t5, flush=True)
lab = u.label(R.polish(sol.sol(0.999 * xD), u.spS[0])[1]); print('polish from D5_R:', lab[:2])
