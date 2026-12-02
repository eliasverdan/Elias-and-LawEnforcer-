"""Pati-Salam (10,1,3): does the first-level crossing LP reproduce the proven range 0 < t = gR^2/g4^2 < 6?
If not, the lemma used in PROOF_trM4_maximum.md is beyond s- and t-channel positivity."""
import sys
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '.')
from crossing import distinct_eigs, merge, weights

rng = np.random.default_rng(3)
np.set_printoptions(precision=5, suppress=True, linewidth=170)


def su4():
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


basis = []
for i in range(4):
    for j in range(i, 4):
        v = np.zeros((4, 4), complex)
        if i == j:
            v[i, i] = 1
        else:
            v[i, j] = v[j, i] = 1 / np.sqrt(2)
        basis.append(v.ravel())
B = np.array(basis).T
T10 = [B.conj().T @ (np.kron(T, np.eye(4)) + np.kron(np.eye(4), T)) @ B for T in su4()]
eps = np.zeros((3, 3, 3))
eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
S3 = [-1j * eps[j] for j in range(3)]
T4s = [np.kron(T, np.eye(3)) for T in T10]          # SU(4) on V = 10 (x) 3
TRs = [np.kron(np.eye(10), S) for S in S3]          # SU(2)_R
d = 30
hw = np.kron(B.conj().T @ np.outer([1, 0, 0, 0], [1, 0, 0, 0]).ravel(), np.array([1, 1j, 0]) / np.sqrt(2))
hw = hw / np.linalg.norm(hw)
c = 0.3713                                           # generic combination separating the joint eigenvalues


def ops(X):
    return sum(T @ X @ T.T for T in T4s) + c * sum(T @ X @ T.T for T in TRs)


def opt(X):
    return sum(T @ X @ T for T in T4s) + c * sum(T @ X @ T for T in TRs)


def F(H, x, y):
    V = np.array([np.sqrt(x) * (T @ H) for T in T4s] + [np.sqrt(y) * (T @ H) for T in TRs])
    M = np.real(V.conj() @ V.T)
    return np.sum(M * M)


es, et = [], []
for _ in range(4):
    H = rng.normal(size=d) + 1j * rng.normal(size=d); H /= np.linalg.norm(H)
    es += list(distinct_eigs(ops, np.outer(H, H))); et += list(distinct_eigs(opt, np.outer(H, H.conj())))
es, et = merge(es), merge(et)
print('s-channel joint eigenvalues (', len(es), '):', es)
print('t-channel joint eigenvalues (', len(et), '):', et)
Hs = []
for i in range(80):
    H = rng.normal(size=d) + 1j * rng.normal(size=d)
    if i % 3 == 1:
        H = H * (rng.random(d) < 0.15)
        H[rng.integers(d)] += 1
    if i % 3 == 2:
        H = hw + rng.choice([0.1, 0.5, 1.0]) * H / np.linalg.norm(H)
    Hs.append(H / np.linalg.norm(H))
P = np.array([weights(ops, np.outer(H, H), es) for H in Hs])
Q = np.array([weights(opt, np.outer(H, H.conj()), et) for H in Hs])
X = np.linalg.lstsq(P, Q, rcond=None)[0].T
print('crossing fit residual', np.abs(P @ X.T - Q).max(), ' rank', np.linalg.matrix_rank(P, tol=1e-9))
ph = weights(ops, np.outer(hw, hw), es)
print('p(hw) =', ph)
print('X =\n', X)
print('\n   t      F(hw)     LP bound    gap/F(hw)   LP optimum p')
for t in [0.05, 0.2, 0.5, 0.73, 0.91, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 5.5, 5.9, 6.0, 6.1, 7.0]:
    Fs = np.array([F(H, 1.0, t) for H in Hs])
    k = np.linalg.lstsq(P, Fs, rcond=None)[0]
    assert np.abs(P @ k - Fs).max() < 1e-9
    res = linprog(-k, A_ub=-X, b_ub=np.zeros(len(et)), A_eq=np.ones((1, len(es))), b_eq=[1.0],
                  bounds=[(0, None)] * len(es), method='highs')
    Fh = F(hw, 1.0, t)
    print(f'  {t:5.2f}  {Fh:9.5f}  {-res.fun:9.5f}   {(-res.fun - Fh) / Fh:+.2e}   {res.x}   k = {k}')
