"""SO(10) 126 as symmetric 16x16 matrices S with vanishing 10-part.  Matrix invariants:
   rho = S S^dag (tr rho = 1), e2 = (1 - tr rho^2)/2 = |Lambda^2 S|^2, T_ab = tr(S E_a^dag S E_b^dag) (E_a: the 10 in Sym^2 16).
Questions: (1) express p54 and (1 - tr rho^2) through the channel weights; (2) is |T|^2 <= K e2 with K small enough
to give the theorem p54 <= p1050/5 + 2 p4125/5 ?"""
import sys, itertools
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.')
from c1_so10_126 import so10_16
from crossing import distinct_eigs, merge, weights, F_direct

rng = np.random.default_rng(8)
np.set_printoptions(precision=6, suppress=True, linewidth=160)
T16, hw16 = so10_16()
d = 16
basis = []
for i in range(d):
    for j in range(i, d):
        v = np.zeros((d, d), complex)
        if i == j:
            v[i, i] = 1
        else:
            v[i, j] = v[j, i] = 1 / np.sqrt(2)
        basis.append(v.ravel())
B = np.array(basis).T                                           # 256 x 136
TS = [B.conj().T @ (np.kron(T, np.eye(d)) + np.kron(np.eye(d), T)) @ B for T in T16]
Cas = sum(T @ T for T in TS)
wc, Uc = np.linalg.eigh(Cas)
sel = wc > 0.5 * (wc.min() + wc.max())
P126 = Uc[:, sel]; P10 = Uc[:, ~sel]
T126 = [P126.conj().T @ T @ P126 for T in TS]
E = [(B @ P10[:, a]).reshape(d, d) for a in range(10)]          # the 10 as symmetric 16x16 matrices, orthonormal
Tarr = np.array(T126)


def S_of(H):
    return (B @ (P126 @ H)).reshape(d, d)


def invariants(H):
    S = S_of(H)
    rho = S @ S.conj().T
    Tm = np.array([[np.trace(S @ Ea.conj().T @ S @ Eb.conj().T) for Eb in E] for Ea in E])
    return np.real(np.trace(rho @ rho)), np.real(np.sum(abs(Tm) ** 2)), Tm, rho


eigs = np.array([-15.0, -7.0, -1.0, 5.0])


def Om(X):
    return np.einsum('aij,jk,alk->il', Tarr, X, Tarr, optimize=True)


def pvec(H):
    Psi = np.outer(H, H)
    return weights(Om, Psi, eigs)


if __name__ == '__main__':
    rows = []
    for i in range(14):
        H = rng.normal(size=126) + 1j * rng.normal(size=126)
        if i % 2:
            H = H * (rng.random(126) < 0.06); H[rng.integers(126)] += 1
        H /= np.linalg.norm(H)
        trr2, T2, Tm, rho = invariants(H)
        rows.append((pvec(H), trr2, T2, abs(np.trace(S_of(H) @ E[0].conj().T))))
    Pm = np.array([r[0] for r in rows])
    c1 = np.linalg.lstsq(Pm, np.array([1 - r[1] for r in rows]), rcond=None)
    c2 = np.linalg.lstsq(Pm, np.array([r[2] for r in rows]), rcond=None)
    print('1 - tr rho^2 = c . p with c =', c1[0], ' residual', np.abs(Pm @ c1[0] - np.array([1 - r[1] for r in rows])).max())
    print('|T|^2        = c . p with c =', c2[0], ' residual', np.abs(Pm @ c2[0] - np.array([r[2] for r in rows])).max())
    print('10-part of S (should vanish):', max(r[3] for r in rows))
    cT = c2[0][0]
    cr = c1[0]

    # maximise the ratio |T|^2 / e2 over the 126 (numerical gradient-free on a ratio is slow; use L-BFGS with finite
    # differences on 252 real coordinates is too slow -> use analytic structure: ratio = cT p54 / (c1.p / 2))
    def ratio(H):
        p = pvec(H)
        return cT * p[0] / (0.5 * (cr @ p)), p
    best = (0, None)
    # structured candidates: sums of two and three weight-like vectors, random sparse, random dense
    for trial in range(400):
        k = rng.choice([2, 3, 4, 6, 126])
        H = np.zeros(126, complex)
        idx = rng.choice(126, size=min(k, 126), replace=False)
        H[idx] = rng.normal(size=len(idx)) + 1j * rng.normal(size=len(idx))
        H /= np.linalg.norm(H)
        r, p = ratio(H)
        if r > best[0]:
            best = (r, p)
    print('largest ratio |T|^2/e2 on 400 random/sparse samples:', best[0], ' at p =', best[1])
    print('needed for the theorem via  p54 <= x (p4125 + s1 p1050 + s2 p54): see c6')
