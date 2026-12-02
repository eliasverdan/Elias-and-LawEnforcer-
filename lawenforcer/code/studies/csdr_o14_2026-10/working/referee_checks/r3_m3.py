"""Referee check r3: model M3 (SO(13) on 5 x R^2 + R^3 over S^5), by another construction.

Base point x0 = e0 of R^6 (the note uses e5); interleaved index layout for 5 x R^2; scalar space found by solving
the equivariance equations; V brute force; minimisation by BFGS from 40 starts; closed form V = 20 |Z^T Z - 1|^2.
"""
import itertools
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(3)
out = []


def say(s=''):
    print(s, flush=True)
    out.append(s)


def E(n, i, j):
    M = np.zeros((n, n)); M[i, j], M[j, i] = 1.0, -1.0
    return M


def comm(A, B):
    return A @ B - B @ A


# S^5 = SO(6)/SO(5), base point e0: r = so(5) on e1..e5, m = E(0, a)
r6 = [E(6, i, j) for i in range(1, 6) for j in range(i + 1, 6)]
m6 = [E(6, 0, a) for a in range(1, 6)]
# structure constants [m_a, m_b] = f_ab^I r_I  and [r_I, m_a] = g_Ia^b m_b, by least squares
Rr = np.array([x.ravel() for x in r6]).T
Rm = np.array([x.ravel() for x in m6]).T
f = np.zeros((5, 5, 10)); g = np.zeros((10, 5, 5)); fm = 0.0
for a in range(5):
    for b in range(5):
        C = comm(m6[a], m6[b]).ravel()
        c, *_ = np.linalg.lstsq(np.hstack([Rr, Rm]), C, rcond=None)
        f[a, b] = c[:10]; fm = max(fm, np.abs(c[10:]).max())
for I in range(10):
    for a in range(5):
        c, *_ = np.linalg.lstsq(np.hstack([Rr, Rm]), comm(r6[I], m6[a]).ravel(), rcond=None)
        g[I, a] = c[10:]
say(f'S^5 presentation symmetric: max |f_ab^c| = {fm:.1e}')

# rho: so(5) -> so(13) on 5 x R^2 (index 2*(a-1) + j for a = 1..5, j = 0,1) + R^3 (10, 11, 12)
def idx(a, j):
    return 2 * (a - 1) + j


def rho_of(X6):
    Rm_ = np.zeros((13, 13))
    for a in range(1, 6):
        for b in range(1, 6):
            for j in range(2):
                Rm_[idx(a, j), idx(b, j)] = X6[a, b]
    return Rm_


rho = [rho_of(x) for x in r6]
# equivariance equations for phi_a in so(13): [rho_I, phi_a] = g_Ia^b phi_b
so13 = [E(13, i, j) for i in range(13) for j in range(i + 1, 13)]
B13 = np.array([x.ravel() for x in so13]).T / np.sqrt(2)
coord = lambda X: B13.T @ X.ravel()
n = len(so13)
adm = [np.array([coord(comm(rr, x / np.sqrt(2))) for x in so13]).T for rr in rho]
rows = []
for I in range(10):
    for a in range(5):
        blk = np.zeros((n, 5 * n))
        blk[:, a * n:(a + 1) * n] += adm[I]
        for b in range(5):
            blk[:, b * n:(b + 1) * n] -= g[I, a, b] * np.eye(n)
        rows.append(blk)
s = np.linalg.svd(np.vstack(rows), compute_uv=False)
kdim = int(np.sum(s < 1e-9 * s[0])) + max(0, 5 * n - len(s))
say(f'dim Hom_R(5, so(13)) = {kdim} (note: 6)')


def phis(Z):           # Z: 3 x 2 real, phi_a = sum Z_kj E(idx(a,j), 10+k)
    return [sum(Z[k, j] * E(13, idx(a, j), 10 + k) for k in range(3) for j in range(2)) for a in range(1, 6)]


eqd = 0.0
for _ in range(5):
    Z = rng.standard_normal((3, 2)); ph = phis(Z)
    for I in range(10):
        for a in range(5):
            eqd = max(eqd, np.abs(comm(rho[I], ph[a]) - sum(g[I, a, b] * ph[b] for b in range(5))).max())
say(f'  explicit 6-parameter family is equivariant: defect {eqd:.1e}')


def V(Z):
    ph = phis(Z)
    tot = 0.0
    for a in range(5):
        for b in range(a + 1, 5):
            F = sum(f[a, b, I] * rho[I] for I in range(10)) - comm(ph[a], ph[b])
            tot += np.sum(F * F)
    return tot


dev = max(abs(V(Z) - 20 * np.sum((Z.T @ Z - np.eye(2)) ** 2)) for Z in rng.standard_normal((10, 3, 2)))
say(f'V(Z) = 20 |Z^T Z - 1_2|^2: max deviation {dev:.1e}; V(0) = {V(np.zeros((3, 2))):.4f} (note: 40)')
cls = set()
for k in range(40):
    r = minimize(lambda p: V(p.reshape(3, 2)), rng.standard_normal(6) * 1.5, method='BFGS', options={'gtol': 1e-12})
    Z = r.x.reshape(3, 2); z = Z[:, 0] + 1j * Z[:, 1]
    cls.add((round(r.fun, 9), tuple(np.round(np.linalg.svd(Z, compute_uv=False), 6)), round(abs(z @ z) / np.vdot(z, z).real, 6)))
say(f'40 BFGS starts: (V, singular values, |z.z|/|z|^2) -> {sorted(cls)}')
for name, Z in (('real z', np.array([[1.0, 0], [0, 0], [0, 0]])), ('parallel columns', np.array([[1.0, 1.0], [0, 0], [0, 0]]) / np.sqrt(2))):
    r = minimize(lambda s_: V(s_[0] * Z), [1.0], method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14})
    say(f'  V_min over scale, {name}: {r.fun:.6f} (note: 20)')
# unbroken group at the isotropic vacuum: stabiliser in so(2) + so(3) (rotations of R^2 and R^3)
Ziso = np.array([[1.0, 0], [0, 1.0], [0, 0]])
hgen = [E(13, idx(a, 0), idx(a, 1)) for a in [1]]       # placeholder, replaced below
H2 = sum(E(13, idx(a, 0), idx(a, 1)) for a in range(1, 6))   # so(2) acting on R^2 (same on every a)
H3 = [E(13, 10 + i, 10 + j) for i in range(3) for j in range(i + 1, 3)]
hb = [H2] + H3
cols = [np.concatenate([comm(h, p).ravel() for p in phis(Ziso)]) for h in hb]
K = len(hb) - np.linalg.matrix_rank(np.array(cols).T, tol=1e-9)
say(f'unbroken dimension at the isotropic vacuum: {K} (note: K = so(2), i.e. 1: a diagonal U(1) = charge)')
# the (charge) U(1): combination of the so(2) phase and the rotation about the third axis
say('  isotropic z = x + i y with x.y = 0, |x| = |y| (Z^T Z = 1) is the unique orbit: charge-conserving (m = +-1 component).')
# Z2 on N, correct (even) rule: tau must commute with rho and square to rho(-1 in Spin(5)) = 1 here
tau = np.diag([-1.0] * 10 + [1.0] * 3)
odd = all(np.allclose(tau @ p @ tau.T, -p) for p in phis(rng.standard_normal((3, 2))))
say(f'  with tau = (-1 on 5 x R^2, +1 on R^3), z is Ad(tau)-odd: {odd} -> projected OUT under the even rule (note sec 4.5 says "compatible");')
say('  with tau = 1 every scalar survives, so M3 on N3 is unchanged by the Z2 with the trivial twist.')
open(__file__.replace('.py', '_output.txt'), 'w').write('\n'.join(out) + '\n')
