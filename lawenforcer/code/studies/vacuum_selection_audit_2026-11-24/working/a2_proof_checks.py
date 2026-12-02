"""Numerical checks of every step of the proof that the SM orbit maximises tr M_V^4 for 0 < t = gR^2/g4^2 < 6.

Steps checked:
 S1. Lemma (minor-sum inequality), for ARBITRARY matrices A_1..A_K in C^{n x m}:
       || sum_i M(A_i) ||^2  <=  2 [ (tr rho)^2 - tr rho^2 ],   M(A)_{ab;cd} = A_ac A_bd - A_ad A_bc,
       rho = sum_i A_i A_i^dag.   Random + adversarial (maximise the ratio).
 S2. For symmetric A_i: ||sum_i M(A_i)||^2 = 2 (u3 - u5) and (tr rho)^2 - tr rho^2 = 1 - u4 at unit norm.
 S3. Gap identity:  k_top/4 - F = x^2 [ (1 - t + t^2/2)(1-u2) + (2+4t)(1-u4) + 4t u5 - (t^2/2 + t) u3 ].
 S4. Gap bound:     k_top/4 - F >= x^2 [ (1 - t + t^2/2)(1-u2) + 2(1-u4) + (t/2)(6-t) u3 ]  (adversarial search for a violation).
 S5. Key sub-step: |sum_i psi_i^T conj(beta) phi_i| <= 1 for unit antisymmetric beta (sum_{c<d}|beta_cd|^2 = 1), orthonormal psi, phi.
 S6. Direct multistart maximisation of F at the physical ratio and at others, with analytic-free L-BFGS (fewer starts).
"""
import sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.')
from a1_trm4 import u_inv, closed_F, brute_F, rand_H, pack, unpack, sm_point

rng = np.random.default_rng(7)


def minors(A):
    return np.einsum('ac,bd->abcd', A, A) - np.einsum('ad,bc->abcd', A, A)


def lemma_sides(As):
    n = sum(minors(A) for A in As)
    rho = sum(A @ A.conj().T for A in As)
    lhs = np.sum(abs(n) ** 2)
    rhs = 2 * (np.real(np.trace(rho)) ** 2 - np.real(np.trace(rho @ rho)))
    return lhs, rhs


print('== S1. lemma on arbitrary rectangular tuples ==')
worst = -1
for trial in range(4000):
    K = rng.integers(1, 6); n = rng.integers(2, 6); m = rng.integers(2, 7)
    As = rng.normal(size=(K, n, m)) + 1j * rng.normal(size=(K, n, m))
    if trial % 3 == 0:  # low-rank / structured
        As = np.array([np.outer(rng.normal(size=n) + 1j * rng.normal(size=n), rng.normal(size=m))
                       + 0.3 * rng.normal(size=(n, m)) for _ in range(K)])
    l, r = lemma_sides(As)
    worst = max(worst, l / r)
print('max lhs/rhs over 4000 random tuples:', worst)

# adversarial: maximise lhs/rhs for (K,n,m) = (3,4,4) general, and symmetric
def ratio_general(v, K=3, n=4, m=4):
    As = (v[:K * n * m] + 1j * v[K * n * m:]).reshape(K, n, m)
    l, r = lemma_sides(As)
    return -l / (r + 1e-300)
best = 0
for s in range(40):
    r = minimize(ratio_general, rng.normal(size=96), method='L-BFGS-B', options={'maxiter': 400})
    best = max(best, -r.fun)
print('adversarial max ratio, general 3x(4x4):', best)
def ratio_sym(v):
    A = unpack(v)
    l, r = lemma_sides(A)
    return -l / (r + 1e-300)
best = 0
for s in range(40):
    r = minimize(ratio_sym, pack(rand_H()), method='L-BFGS-B', options={'maxiter': 400})
    best = max(best, -r.fun)
print('adversarial max ratio, symmetric 3x(4x4):', best)

print('== S2/S3. identities ==')
e2 = e3 = 0
for _ in range(300):
    A = rand_H()
    u2, u3, u4, u5 = u_inv(A)
    l, r = lemma_sides(A)
    e2 = max(e2, abs(l - 2 * (u3 - u5)), abs(r - 2 * (1 - u4)))
    for (x, y) in [(1, 1), (0.3226, 0.2927), (0.7, 2.9)]:
        t = y / x
        ktop = (15 * x * x + 12 * x * y + 6 * y * y) / 4
        gap = x * x * ((1 - t + t * t / 2) * (1 - u2) + (2 + 4 * t) * (1 - u4) + 4 * t * u5 - (t * t / 2 + t) * u3)
        e3 = max(e3, abs(ktop - brute_F(A, x, y)[0] - gap))
print('S2 max error:', e2, '  S3 max error:', e3)

print('== S4. adversarial search for a violation of the gap bound ==')
def slack(v, t):
    u2, u3, u4, u5 = u_inv(unpack(v))
    gap = (1 - t + t * t / 2) * (1 - u2) + (2 + 4 * t) * (1 - u4) + 4 * t * u5 - (t * t / 2 + t) * u3
    bound = (1 - t + t * t / 2) * (1 - u2) + 2 * (1 - u4) + 0.5 * t * (6 - t) * u3
    return gap - bound   # = 4t (1 - u4 - u3 + u5) >= 0
for t in [0.3, 0.907, 1.28, 3.0, 5.9]:
    vals = []
    for s in range(25):
        r = minimize(slack, pack(rand_H()), args=(t,), method='L-BFGS-B', options={'maxiter': 600})
        vals.append(r.fun)
    print('t =', t, ' min slack over 25 minimisations:', min(vals))

print('== S5. key sub-step ==')
worst = 0
for _ in range(20000):
    n = rng.integers(2, 7); K = rng.integers(1, 6)
    b = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); b = b - b.T
    b = b / np.sqrt(np.sum(abs(np.triu(b, 1)) ** 2))
    q, _ = np.linalg.qr(rng.normal(size=(n * K, 2)) + 1j * rng.normal(size=(n * K, 2)))
    psi = q[:, 0].reshape(n, K); phi = q[:, 1].reshape(n, K)
    val = abs(sum(psi[:, i] @ b.conj() @ phi[:, i] for i in range(K)))
    worst = max(worst, val)
print('max |<iota(beta), psi^phi>| over 20000 random draws (must be <= 1):', worst)

print('== S6. direct multistart maximisation of F ==')
for (x, y, lab) in [(0.56809 ** 2, 0.540755 ** 2, 'physical at m_R, t=0.906'), (1, 1.28, 't=1.28'), (1, 3, 't=3'),
                    (1, 5.9, 't=5.9'), (1, 6.5, 't=6.5 (bound must fail)')]:
    ktop = (15 * x * x + 12 * x * y + 6 * y * y) / 4
    fs = []
    for s in range(30):
        r = minimize(lambda v: -closed_F(unpack(v), x, y), pack(rand_H()), method='L-BFGS-B', options={'maxiter': 3000})
        fs.append(-r.fun)
    fs = np.array(fs)
    print(lab, ': k_top/4 =', ktop, ' max found =', fs.max(), ' #starts within 1e-7 of max:', np.sum(fs > fs.max() - 1e-7), '/30',
          ' max - k_top/4 =', fs.max() - ktop)
