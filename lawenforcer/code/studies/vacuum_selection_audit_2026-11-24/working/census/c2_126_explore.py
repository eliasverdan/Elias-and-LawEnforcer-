"""SO(10) 126: explore the true range of the channel weights p = (p54, p1050, p4125, p2772) of H (x) H.
The theorem 'F <= F(hw)' is equivalent to  p54 <= 0.2 p1050 + 0.4 p4125  (k = 165, 21, -3, 45)."""
import sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.')
from crossing import omega_s, F_direct
from c1_so10_126 import so10_16, so10_126

T16, hw16 = so10_16()
Ts, hw = so10_126(T16, hw16)
Tarr = np.array(Ts)
d = 126
eigs = np.array([-15.0, -7.0, -1.0, 5.0])
names = ['54', '1050', '4125', '2772']
rng = np.random.default_rng(5)


TB = np.ascontiguousarray(Tarr.transpose(0, 2, 1).reshape(45 * d, d))      # rows (a, j): T_a[l, j] -> [(a,j), l]


def Om(X):
    TX = Tarr @ X                                                       # (a, i, j)
    return TX.transpose(1, 0, 2).reshape(d, 45 * d) @ TB.conj().conj()  # sum_a (T_a X)[i, j] T_a[l, j]


def lagrange_coeffs(c):
    # monomial coefficients of W(w) = sum_j c_j prod_{i != j} (w - w_i)/(w_j - w_i)
    poly = np.zeros(4)
    for j in range(4):
        if c[j] == 0:
            continue
        pj = np.poly1d([1.0])
        for i in range(4):
            if i != j:
                pj = pj * np.poly1d([1.0, -eigs[i]]) / (eigs[j] - eigs[i])
        poly = poly + c[j] * np.concatenate([np.zeros(4 - len(pj.coeffs)), pj.coeffs])
    return poly                                                         # highest power first


def applyW(Psi, coef):
    Y = coef[0] * Psi
    for a in coef[1:]:
        Y = Om(Y) + a * Psi
    return Y


def proj(X, j):
    Y = X
    for i, w2 in enumerate(eigs):
        if i != j:
            Y = (Om(Y) - w2 * Y) / (eigs[j] - w2)
    return Y


def pvec(H):
    Psi = np.outer(H, H)
    return np.array([np.real(np.vdot(Psi, proj(Psi, j))) for j in range(4)])


def maximise(c, nstart=8, seeds=()):
    """maximise sum_j c_j p_j(H) on the unit sphere."""
    coef = lagrange_coeffs(c)
    def f(v):
        H = v[:d] + 1j * v[d:]
        nrm = np.linalg.norm(H); Hn = H / nrm
        Psi = np.outer(Hn, Hn)
        W = applyW(Psi, coef)
        val = np.real(np.vdot(Psi, W))
        g = 4 * (W @ Hn.conj())                      # d/d conj(H) of <Psi|W|Psi>, times 2 for real coordinates
        g = g - np.real(np.vdot(Hn, g)) * Hn
        g = g / nrm
        return -val, -np.concatenate([g.real, g.imag])
    best = []
    for s in range(nstart):
        H0 = rng.normal(size=d) + 1j * rng.normal(size=d)
        if s < len(seeds):
            H0 = seeds[s] + 0.3 * H0 / np.linalg.norm(H0)
        r = minimize(f, np.concatenate([H0.real, H0.imag]), jac=True, method='L-BFGS-B',
                     options={'maxiter': 1500, 'gtol': 1e-9, 'ftol': 1e-14})
        H = r.x[:d] + 1j * r.x[d:]
        best.append((-r.fun, H / np.linalg.norm(H)))
    best.sort(key=lambda z: -z[0])
    return best


if __name__ == '__main__':
    np.set_printoptions(precision=6, suppress=True, linewidth=150)
    print('p(hw) =', pvec(hw))
    # gradient check
    c = np.array([1.0, -0.2, -0.4, 0.0])
    for j, nm in enumerate(names):
        e = np.zeros(4); e[j] = 1
        res = maximise(e, nstart=3)
        H = res[0][1]
        F, M = F_direct(H, Ts)
        ev = np.sort(np.linalg.eigvalsh(M))[::-1]
        print(f'max p_{nm} = {res[0][0]:.6f}  (ends: {np.round([r[0] for r in res], 5)})  p = {pvec(H)}  F = {F:.4f}')
        print('      vector spectrum:', np.round(ev[ev > 1e-7], 4))
    res = maximise(c, nstart=6, seeds=[hw])
    print('max of p54 - 0.2 p1050 - 0.4 p4125:', np.round([r[0] for r in res], 8))
    for a, b in [(0.2, 0.3), (0.2, 0.2), (0.1, 0.4), (0.0, 0.4), (0.2, 0.0), (0.0, 0.0), (0.1, 0.3), (0.15, 0.35)]:
        res = maximise(np.array([1.0, -a, -b, 0.0]), nstart=4, seeds=[hw])
        print(f'max of p54 - {a} p1050 - {b} p4125 = {res[0][0]:.8f}   at p = {pvec(res[0][1])}')
