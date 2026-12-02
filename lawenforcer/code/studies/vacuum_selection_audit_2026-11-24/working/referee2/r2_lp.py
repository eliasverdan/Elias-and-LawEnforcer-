"""Referee 2, check (e): the first-level linear programme for the SO(10) 126 (crossing matrix from r1) and, built
independently, for Pati-Salam (10,1,3)."""
from fractions import Fraction
import itertools
import numpy as np
from scipy.optimize import linprog, brentq

np.set_printoptions(precision=6, suppress=True, linewidth=170)

print('=== SO(10) 126')
X = np.load('X126.npy')
k = np.array([165.0, 21.0, -3.0, 45.0])
Xr = [[Fraction(float(x)).limit_denominator(1000) for x in row] for row in X]
print('rationalised crossing matrix:')
for row in Xr:
    print('   ', [str(x) for x in row])
print('max |X - rational| =', max(abs(float(Xr[i][j]) - X[i, j]) for i in range(6) for j in range(4)))
print('column sums (should be 1):', X.sum(0))
res = linprog(-k, A_ub=-X, b_ub=np.zeros(6), A_eq=np.ones((1, 4)), b_eq=[1.0], bounds=[(0, None)] * 4, method='highs')
print('LP: max k.p s.t. p >= 0, X p >= 0, sum p = 1 :', -res.fun, ' at p =', res.x, ' (2475/47 =', 2475 / 47, ')')
print('   q at the optimum:', X @ res.x)
# exact check of the vertex p = (3/47, 0, 0, 44/47)
p = [Fraction(3, 47), Fraction(0), Fraction(0), Fraction(44, 47)]
q = [sum(Xr[i][j] * p[j] for j in range(4)) for i in range(6)]
print('   exact vertex p = (3/47,0,0,44/47): q =', [str(x) for x in q], ' F =', str(165 * p[0] + 45 * p[3]))
# dual certificate: 45+gap - F = sum a_R p_R + sum b_S q_S with a, b >= 0  (weak duality check)
# minimise z s.t. z*1 - k = a + X^T b, a,b >= 0  -> variables (z, a(4), b(6))
c = np.zeros(11); c[0] = 1
Aeq = np.hstack([np.ones((4, 1)), -np.eye(4), -X.T]); beq = k
r2 = linprog(c, A_eq=Aeq, b_eq=beq, bounds=[(None, None)] + [(0, None)] * 10, method='highs')
print('dual LP (smallest z with z - F = a.p + b.q, a,b >= 0): z =', r2.fun, ' a =', r2.x[1:5], ' b =', r2.x[5:])
# with the singlet row removed (it is the constant 1/126) and with the adjoint weight capped by its true maximum 1/14
res3 = linprog(-k, A_ub=np.vstack([-X, X[4:5]]), b_ub=np.concatenate([np.zeros(6), [1 / 14]]), A_eq=np.ones((1, 4)), b_eq=[1.0],
               bounds=[(0, None)] * 4, method='highs')
print('LP with the extra valid bound q_45 <= 1/14 (moment map maximal on the hw orbit):', -res3.fun, ' p =', res3.x)
# what the true extreme points do
for name, pp in [('hw', [0, 0, 0, 1]), ('Spin(7)', [1 / 35, 2 / 7, 0, 24 / 35]), ('SO(5)xSO(5)', [1 / 14, 0, 25 / 42, 1 / 3])]:
    pp = np.array(pp)
    print(f'   {name}: F = {k @ pp:.6f}, q = {X @ pp}')

print('\n=== Pati-Salam (10,1,3), own construction')
rng = np.random.default_rng(5)
# SU(4) fundamental generators, tr = 1/2
gens4 = []
for a in range(4):
    for b in range(a + 1, 4):
        m = np.zeros((4, 4), complex); m[a, b] = m[b, a] = 0.5; gens4.append(m)
        m = np.zeros((4, 4), complex); m[a, b] = -0.5j; m[b, a] = 0.5j; gens4.append(m)
for n in range(1, 4):
    d = np.zeros(4); d[:n] = 1; d[n] = -n
    gens4.append(np.diag(d).astype(complex) / np.sqrt(2 * n * (n + 1)))
# symmetric tensor 10: orthonormal basis of Sym^2 C^4
E = []
for i in range(4):
    for j in range(i, 4):
        v = np.zeros((4, 4), complex)
        v[i, j] = v[j, i] = 1 if i == j else 1 / np.sqrt(2)
        E.append(v)
E = np.array(E)
T10 = np.array([np.einsum('mij,nij->mn', E.conj(), np.einsum('ij,njk->nik', T, E) + np.einsum('nij,kj->nik', E, T)) for T in gens4])
# spin 1 in the spherical basis
sq = 1 / np.sqrt(2)
J3 = np.diag([1.0, 0.0, -1.0]).astype(complex)
Jp = np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]], complex) * np.sqrt(2)
J1 = 0.5 * (Jp + Jp.conj().T); J2 = -0.5j * (Jp - Jp.conj().T)
A4 = np.array([np.kron(T, np.eye(3)) for T in T10]); AR = np.array([np.kron(np.eye(10), J) for J in (J1, J2, J3)])
d = 30
hw = np.kron(np.einsum('mij,ij->m', E.conj(), np.outer([1, 0, 0, 0], [1, 0, 0, 0])), np.array([1, 0, 0])).astype(complex)
print('tr checks: SU(4) on 4:', np.trace(gens4[0] @ gens4[0]).real, ' Casimir of the 10:', np.real(sum(T @ T for T in T10)[0, 0]), ' of the 3:', np.real(sum(J @ J for J in (J1, J2, J3))[0, 0]))


def Fps(H, t):
    V = np.concatenate([A4 @ H, np.sqrt(t) * (AR @ H)])
    M = np.real(V.conj() @ V.T)
    return float(np.sum(M * M))


def projectors(conj_second):
    I = np.eye(d)
    def cas(A):
        C = np.zeros((d * d, d * d), complex)
        for T in A:
            G = np.kron(T, I) + np.kron(I, -T.conj() if conj_second else T)
            C += G @ G
        return C
    C4, CR = cas(A4), cas(AR)
    w, U = np.linalg.eigh(C4 + 0.31830988 * CR)
    c4 = np.real(np.einsum('ij,ij->j', U.conj(), C4 @ U)); cR = np.real(np.einsum('ij,ij->j', U.conj(), CR @ U))
    labels = sorted(set((round(a, 5), round(b, 5)) for a, b in zip(c4, cR)))
    projs = []
    for lab in labels:
        sel = [i for i in range(d * d) if (round(c4[i], 5), round(cR[i], 5)) == lab]
        projs.append((lab, U[:, sel]))
    return projs


ps = projectors(False); pt = projectors(True)
Hs = []
for i in range(60):
    H = rng.normal(size=d) + 1j * rng.normal(size=d)
    if i % 3 == 1:
        H = H * (rng.random(d) < 0.15); H[rng.integers(d)] += 1
    if i % 3 == 2:
        H = hw + rng.choice([0.1, 0.5, 1.0]) * H / np.linalg.norm(H)
    Hs.append(H / np.linalg.norm(H))
P = np.array([[np.sum(abs(U.conj().T @ np.kron(H, H)) ** 2) for lab, U in ps] for H in Hs])
Q = np.array([[np.sum(abs(U.conj().T @ np.kron(H, H.conj())) ** 2) for lab, U in pt] for H in Hs])
keep = P.max(0) > 1e-10                                   # antisymmetric channels carry nothing
P = P[:, keep]; slab = [lab for (lab, U), kk in zip(ps, keep) if kk]
print('s-channel (C2_SU4, C2_SU2R) labels with weight:', slab, ' dims:', [U.shape[1] for (lab, U), kk in zip(ps, keep) if kk])
print('t-channel labels:', [lab for lab, U in pt], ' dims:', [U.shape[1] for lab, U in pt])
Xps = np.linalg.lstsq(P, Q, rcond=None)[0].T
print('rank of p samples', np.linalg.matrix_rank(P, tol=1e-9), ' crossing fit residual', np.abs(P @ Xps.T - Q).max())
C4V, CRV = 4.5, 2.0
w4 = np.array([(lab[0] - 2 * C4V) / 2 for lab in slab]); wR = np.array([(lab[1] - 2 * CRV) / 2 for lab in slab])
phw = np.array([np.sum(abs(U.conj().T @ np.kron(hw, hw)) ** 2) for (lab, U), kk in zip(ps, keep) if kk])
print('p(hw) =', phw)


def kvec(t):
    return (w4 + t * wR) ** 2 + w4 + 0.5 * t * t * wR      # <Omega^2> + (1/4) sum_f g_f^4 C_A(f) <Omega_f>, C_A = 4, 2


for t in [0.3, 0.91, 2.0]:
    Fs = np.array([Fps(H, t) for H in Hs])
    print(f'   t = {t}: max |F - k(t).p| = {np.abs(Fs - P @ kvec(t)).max():.2e}')


def gap(t):
    kk = kvec(t)
    r = linprog(-kk, A_ub=-Xps, b_ub=np.zeros(Xps.shape[0]), A_eq=np.ones((1, len(kk))), b_eq=[1.0], bounds=[(0, None)] * len(kk), method='highs')
    return -r.fun - kk @ phw, r.x


for t in [0.05, 0.5, 0.70, 0.73, 0.74, 0.80, 0.91, 1.0, 2.0, 4.0, 6.0]:
    g, x = gap(t)
    print(f'   t = {t:5.2f}: F(hw) = {kvec(t) @ phw:9.5f}  LP - F(hw) = {g:+.3e}   p* = {np.round(x, 5)}')
lo, hi = 0.5, 1.0
for _ in range(50):
    mid = 0.5 * (lo + hi)
    if gap(mid)[0] > 1e-9:
        hi = mid
    else:
        lo = mid
print('LP stops proving the Pati-Salam statement at t = gR^2/g4^2 =', 0.5 * (lo + hi), '  sqrt(3) - 1 =', np.sqrt(3) - 1)
