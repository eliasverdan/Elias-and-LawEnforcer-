"""SO(10) 126: the 16-dimensional subspace spanned by the extremal weight vectors (S = sum_i z_i f_i f_i^T, f_i the weight
basis of the 16).  Check of the hand formula and the range of R = |T|^2 / (32 (1 - tr rho^2)) on it."""
import sys, itertools
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.')
sys.path.insert(0, '..')
import c5_126_matrix as m
from c1_so10_126 import kron, sx, sy, sz, I2
from engine import F_and_grad

rng = np.random.default_rng(4)
np.set_printoptions(precision=5, suppress=True, linewidth=160)
# Cartan generators on the 16 and their joint eigenbasis
gam = []
for k in range(5):
    gam.append(kron(*([sz] * k + [sx] + [I2] * (4 - k))))
    gam.append(kron(*([sz] * k + [sy] + [I2] * (4 - k))))
g11 = kron(sz, sz, sz, sz, sz)
w, U = np.linalg.eigh(g11)
P16 = U[:, w > 0]
cart = [P16.conj().T @ ((-0.25j) * (gam[2 * k] @ gam[2 * k + 1] - gam[2 * k + 1] @ gam[2 * k])) @ P16 for k in range(5)]
A = sum((k + 1.37) * (3.1 ** k) * C for k, C in enumerate(cart))
wa, f = np.linalg.eigh(A)                                   # columns: weight vectors f_i
weights = np.array([[np.real(np.vdot(f[:, i], C @ f[:, i])) for C in cart] for i in range(16)])
print('weights of the 16 (rows):'); print(weights)
ext = []
for i in range(16):
    H = m.P126.conj().T @ (m.B.conj().T @ np.kron(f[:, i], f[:, i]))
    print(f'  extremal vector {i}: norm in the 126 = {np.linalg.norm(H):.6f}', end='')
    ext.append(H / np.linalg.norm(H))
print()
ext = np.array(ext).T                                       # 126 x 16


def stats(z):
    H = ext @ z; H = H / np.linalg.norm(H)
    trr2, T2, Tm, rho = m.invariants(H)
    return H, trr2, 256 * T2


# hand formula: tr rho^2 = sum |z_i|^4, |T|^2 <= 64 sum over matched pairs |z_i|^2 |z_j|^2
partner = {}
for i in range(16):
    for j in range(16):
        s = weights[i] + weights[j]
        if i != j and np.sum(np.abs(s) > 0.5) == 1:
            partner.setdefault(i, []).append(j)
print('partners per state:', sorted(set(len(v) for v in partner.values())))
worst = 0
for _ in range(200):
    z = rng.normal(size=16) + 1j * rng.normal(size=16)
    z = z * (rng.random(16) < rng.choice([0.2, 0.5, 1.0])); z[rng.integers(16)] += 0.3
    z /= np.linalg.norm(z)
    H, trr2, T2 = stats(z)
    a = np.abs(z) ** 2
    matched = sum(a[i] * a[j] for i in range(16) for j in partner[i] if i < j)
    assert abs(trr2 - np.sum(a ** 2)) < 1e-12
    worst = max(worst, T2 - 64 * matched)
    assert T2 <= 32 * (1 - trr2) + 1e-12
print('max of |T|^2 - 64 sum_matched |z_i|^2 |z_j|^2 over 200 samples (should be <= 0):', worst)


def negR(v):
    z = v[:16] + 1j * v[16:]
    H, trr2, T2 = stats(z / np.linalg.norm(z))
    return -T2 / (32 * (1 - trr2) + 1e-300)


best = 0
for s in range(60):
    z0 = rng.normal(size=32)
    r = minimize(negR, z0, method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-10, 'fatol': 1e-13})
    r = minimize(negR, r.x, method='BFGS')
    if -r.fun > best:
        best = -r.fun; zb = r.x[:16] + 1j * r.x[16:]; zb /= np.linalg.norm(zb)
print('largest R = |T|^2/(32(1 - tr rho^2)) found on the extremal-weight subspace:', best, '  (7/13 =', 7 / 13, ', 1/7 =', 1 / 7, ')')
H, trr2, T2 = stats(zb)
print('   there: |z|^2 =', np.sort(np.abs(zb) ** 2)[::-1], ' tr rho^2 =', trr2, ' |T|^2 =', T2, ' F =', F_and_grad(H, m.T126)[0])
