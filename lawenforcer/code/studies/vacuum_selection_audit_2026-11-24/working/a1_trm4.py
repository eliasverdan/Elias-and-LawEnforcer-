"""Independent check of tr M_V^4 on the (10,1,3) of SU(4) x SU(2)_R.

Fresh code, no import from the record.  H = (A_1, A_2, A_3): three complex symmetric 4x4 matrices
(real SO(3) basis for the SU(2)_R triplet), sum_i tr A_i^dag A_i = 1.

Brute force:  M2_ab = g_a g_b Re <T_a H, T_b H>,  F = tr (M2)^2,  with tr T_a T_b = 1/2 on the 4 of SU(4)
and spin-1 generators on the triplet.  (The record's tr M^4 is 4 F.)

Closed form claimed here:
  F = x^2 (3/4 + u2 + 2 u4) + y^2 (1 + u2/2 + u3/2) + 2 x y (2 u4 - 2 u5 - u2/2 + u3/2)
  u2 = tr G^2, u3 = tr G G^T, u4 = tr rho^2, u5 = sum_ik tr (A_i^dag A_k)^2,
  G_ik = tr A_i^dag A_k, rho = sum_i A_i A_i^dag.
"""
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(20261124)


def su4_generators():
    gens = []
    n = 4
    for a in range(n):
        for b in range(a + 1, n):
            m = np.zeros((n, n), complex); m[a, b] = m[b, a] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[a, b] = -0.5j; m[b, a] = 0.5j; gens.append(m)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        gens.append(np.diag(d).astype(complex) / np.sqrt(2 * k * (k + 1)))
    return gens


T4 = su4_generators()
for a in range(15):
    for b in range(15):
        assert abs(np.trace(T4[a] @ T4[b]) - (0.5 if a == b else 0)) < 1e-14
# spin-1 in the real basis: (S_j)_{ik} = -i eps_{jik}
eps = np.zeros((3, 3, 3))
eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
S = [-1j * eps[j] for j in range(3)]


def rand_H(n=1):
    A = rng.normal(size=(3, 4, 4)) + 1j * rng.normal(size=(3, 4, 4))
    A = A + A.transpose(0, 2, 1)
    return A / np.sqrt(np.sum(abs(A) ** 2))


def brute_F(A, x, y):
    g4, gR = np.sqrt(x), np.sqrt(y)
    vecs = []
    for T in T4:
        vecs.append(g4 * (np.einsum('ab,ibc->iac', T, A) + np.einsum('iab,cb->iac', A, T)))
    for Sj in S:
        vecs.append(gR * np.einsum('ik,kab->iab', Sj, A))
    V = np.array([v.ravel() for v in vecs])
    M2 = np.real(V.conj() @ V.T)
    return np.sum(M2 * M2), np.trace(M2), M2


def u_inv(A):
    G = np.einsum('iab,kab->ik', A.conj(), A)
    rho = np.einsum('iab,icb->ac', A, A.conj())
    u2 = np.real(np.trace(G @ G))
    u3 = np.real(np.sum(G * G))
    u4 = np.real(np.trace(rho @ rho))
    Ad = A.conj().transpose(0, 2, 1)
    X = np.einsum('iab,kbc->ikac', Ad, A)
    u5 = np.real(np.einsum('ikac,ikca->', X, X))
    return u2, u3, u4, u5


def closed_F(A, x, y):
    u2, u3, u4, u5 = u_inv(A)
    return (x * x * (0.75 + u2 + 2 * u4) + y * y * (1 + 0.5 * u2 + 0.5 * u3)
            + 2 * x * y * (2 * u4 - 2 * u5 - 0.5 * u2 + 0.5 * u3))


def sm_point():
    A = np.zeros((3, 4, 4), complex)
    A[0, 0, 0] = 1 / np.sqrt(2)
    A[1, 0, 0] = 1j / np.sqrt(2)
    return A


def pack(A):
    iu = np.triu_indices(4)
    return np.concatenate([np.concatenate([A[i][iu].real, A[i][iu].imag]) for i in range(3)])


def unpack(v):
    iu = np.triu_indices(4)
    A = np.zeros((3, 4, 4), complex)
    v = v.reshape(3, 2, 10)
    for i in range(3):
        m = np.zeros((4, 4), complex)
        m[iu] = v[i, 0] + 1j * v[i, 1]
        A[i] = m + m.T - np.diag(np.diag(m))
    return A / np.sqrt(np.sum(abs(A) ** 2))


if __name__ == '__main__':
    print('== 1. closed form vs brute force ==')
    worst = 0
    for (x, y) in [(1, 1), (1.3, 0.4), (0.3226, 0.2927), (0.2, 1.7)]:
        for _ in range(50):
            A = rand_H()
            fb, tr2, _ = brute_F(A, x, y)
            worst = max(worst, abs(fb - closed_F(A, x, y)))
            assert abs(tr2 - (4.5 * x + 2 * y)) < 1e-12
    print('max |brute - closed| over 200 random points:', worst)
    A = sm_point()
    for (x, y) in [(1, 1), (0.3226, 0.2927)]:
        fb, tr2, M2 = brute_F(A, x, y)
        ev = np.sort(np.linalg.eigvalsh(M2))[::-1]
        print('SM point x,y=', x, y, ' F=', fb, ' 4F=', 4 * fb, ' k_top/4=', (15 * x * x + 12 * x * y + 6 * y * y) / 4)
        print('   nonzero M2 eigenvalues:', np.round(ev[:10], 6))

    print('== 2. inequality (C): 1 + u5 - u3 - u4 >= 0 ? ==')
    def cfun(v):
        u2, u3, u4, u5 = u_inv(unpack(v))
        return 1 + u5 - u3 - u4
    vals = [cfun(pack(rand_H())) for _ in range(20000)]
    print('random sample: min', min(vals), ' mean', np.mean(vals))
    best = []
    for s in range(300):
        r = minimize(cfun, pack(rand_H()), method='L-BFGS-B', options={'maxiter': 3000, 'gtol': 1e-12, 'ftol': 1e-16})
        best.append(r.fun)
    best = np.array(best)
    print('300 minimisations: min', best.min(), ' max', best.max(), ' #below -1e-9:', np.sum(best < -1e-9))
