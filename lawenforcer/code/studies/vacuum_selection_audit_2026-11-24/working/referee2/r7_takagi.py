"""Referee 2, proof route: Takagi frame S = sum_i s_i f_i f_i^T, c_ij = f_i^T Gamma^dag f_j in C^10,
T = T_o + T_d with T_o = sum_{i != j} s_i s_j c_ij c_ij^T, T_d = sum_i s_i^2 c_ii c_ii^T.
Lemma A (Schur product theorem): |T_o|^2 <= 32 (1 - tr rho^2) for EVERY symmetric S (no constraint).
Tests: Lemma A numerically; the Fierz identity; |c_ij|^2 <= 2; and how T_d enters on the 126."""
import numpy as np
from scipy.optimize import minimize
import rc

rng = np.random.default_rng(9)
np.set_printoptions(precision=5, suppress=True, linewidth=170)
Gd = rc.Gd


def takagi(S):
    W, s, Vh = np.linalg.svd(S)
    D = W.conj().T @ S @ W.conj()                       # diagonal for non-degenerate s
    ph = np.exp(0.5j * np.angle(np.diagonal(D)))
    U = W * ph[None, :]
    return U, s


def pieces(S):
    U, s = takagi(S)
    assert np.abs(U @ np.diag(s) @ U.T - S).max() < 1e-8, 'Takagi failed (degenerate singular values?)'
    c = np.einsum('ki,akl,lj->ija', U, Gd, U)           # c_ij^a
    w = np.outer(s, s)
    Tfull = np.einsum('ij,ija,ijb->ab', w, c, c)
    wd = np.diag(np.diagonal(w))
    Td = np.einsum('ij,ija,ijb->ab', wd, c, c)
    To = Tfull - Td
    return s, c, Tfull, To, Td


# Fierz identity c_ij.c_kl + c_ik.c_jl + c_il.c_jk = 0 in a random frame; |c_ij|^2 <= 2
A = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); U, _ = np.linalg.qr(A)
c = np.einsum('ki,akl,lj->ija', U, Gd, U)
dots = np.einsum('ija,kla->ijkl', c, c)
print('Fierz: max |c_ij.c_kl + c_ik.c_jl + c_il.c_jk| =', np.abs(dots + dots.transpose(0, 2, 1, 3) + dots.transpose(0, 3, 2, 1)).max())
n2 = np.sum(abs(c) ** 2, axis=2)
print('random frame: max |c_ij|^2 =', n2.max(), ' sum_j |c_ij|^2 =', np.unique(np.round(n2.sum(1), 8)))
# sup of |f^T G^dag g|^2 over unit f, g
best = 0
for _ in range(10):
    def fn(v):
        f = v[:16] + 1j * v[16:32]; g = v[32:48] + 1j * v[48:]
        f = f / np.linalg.norm(f); g = g / np.linalg.norm(g)
        cc = np.einsum('i,aij,j->a', f, Gd, g)
        return -np.vdot(cc, cc).real
    r = minimize(fn, rng.normal(size=64), method='BFGS')
    best = max(best, -r.fun)
print('sup over unit f, g of sum_a |f^T G_a^dag g|^2 =', best, ' (bound 2 from N = 1 + iA <= 2)')
# operator norm of Pi o Pi in a random frame
C = c.reshape(256, 10)
Pi = C.conj() @ C.T                                     # Pi_{(kl),(ij)} = conj(c_kl).c_ij
ev = np.linalg.eigvalsh(Pi)
HP = Pi * Pi
print('lambda_max(Pi) =', ev.max(), ' max diag =', np.real(np.diagonal(Pi)).max(), ' lambda_max(Pi o Pi) =', np.linalg.eigvalsh(0.5 * (HP + HP.conj().T)).max(), ' (<= 32)')


def sample(kind):
    if kind == 0:
        H = rng.normal(size=126) + 1j * rng.normal(size=126)
        S = rc.S_of(H)
    elif kind == 1:
        chi = rng.normal(size=16) + 1j * rng.normal(size=16)
        S = rc.proj126(np.outer(chi, chi)) + 0.02 * rc.S_of(rng.normal(size=126) + 1j * rng.normal(size=126))
    elif kind == 2:
        S = rc.hw_S() + rng.choice([0.03, 0.1, 0.3]) * rc.S_of(rng.normal(size=126) + 1j * rng.normal(size=126)) / 11
    else:
        r = rng.integers(2, 6)
        X = sum(np.outer(v, v) for v in (rng.normal(size=(r, 16)) + 1j * rng.normal(size=(r, 16))))
        S = rc.proj126(X) + 0.01 * rc.S_of(rng.normal(size=126) + 1j * rng.normal(size=126))
    return S / np.linalg.norm(S)


print('\non the 126 (samples of four kinds): ratios to 32 (1 - tr rho^2)')
rows = []
for i in range(400):
    S = sample(i % 4)
    s, c, T, To, Td = pieces(S)
    den = 32 * (1 - np.sum(s ** 4))
    rows.append((np.sum(abs(T) ** 2) / den, np.sum(abs(To) ** 2) / den, np.sum(abs(Td) ** 2) / den, 2 * np.real(np.vdot(To, Td)) / den,
                 np.abs(T - rc.Tmat(S)).max(), np.abs(np.einsum('i,iia->a', s, c)).max()))
R = np.array(rows)
print('   check T (frame) = T (direct):', R[:, 4].max(), ' constraint sum_i s_i c_ii = 0:', R[:, 5].max())
print('   |T|^2 ratio: max', R[:, 0].max(), '  |T_o|^2 ratio: max', R[:, 1].max(), '  |T_d|^2 ratio: max', R[:, 2].max())
print('   |T|^2 - |T_o|^2 (ratio units): max', (R[:, 0] - R[:, 1]).max(), ' min', (R[:, 0] - R[:, 1]).min(), '  -> is |T| <= |T_o| always?', bool(np.all(R[:, 0] <= R[:, 1] + 1e-12)))

print('\noff the 126 (random symmetric S, no constraint): Lemma A')
mx = 0
for i in range(300):
    X = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); X = X + X.T
    if i % 3 == 1:
        r = rng.integers(1, 4)
        X = sum(np.outer(v, v) for v in (rng.normal(size=(r, 16)) + 1j * rng.normal(size=(r, 16)))) + 0.05 * X
    if i % 3 == 2:
        v = rng.normal(size=10) + 1j * rng.normal(size=10)
        X = np.einsum('a,aij->ij', v, rc.Gam) + 0.05 * X
    S = X / np.linalg.norm(X)
    s, c, T, To, Td = pieces(S)
    mx = max(mx, np.sum(abs(To) ** 2) / (32 * (1 - np.sum(s ** 4))))
print('   max of |T_o|^2 / (32 (1 - tr rho^2)) over 300 unconstrained samples:', mx, ' (Lemma A: <= 1)')


# adversarial: maximise |T_o|^2/(32(1-tr rho^2)) over all symmetric S, and (|T|^2 - |T_o|^2)/(32(1 - tr rho^2)) over the 126
def obj_all(v):
    X = (v[:256] + 1j * v[256:]).reshape(16, 16); X = X + X.T
    S = X / np.linalg.norm(X)
    try:
        s, c, T, To, Td = pieces(S)
    except AssertionError:
        return 0.0
    return -np.sum(abs(To) ** 2) / (32 * (1 - np.sum(s ** 4)) + 1e-300)


def obj_126(v, which):
    S = rc.S_of(v[:126] + 1j * v[126:]); S = S / np.linalg.norm(S)
    try:
        s, c, T, To, Td = pieces(S)
    except AssertionError:
        return 0.0
    den = 32 * (1 - np.sum(s ** 4)) + 1e-300
    if which == 'diff':
        return -(np.sum(abs(T) ** 2) - np.sum(abs(To) ** 2)) / den
    return -np.sum(abs(To) ** 2) / den


b1 = 0
for k in range(3):
    r = minimize(obj_all, rng.normal(size=512), method='L-BFGS-B', options={'maxiter': 150})
    b1 = max(b1, -r.fun)
print('   adversarial (3 starts, numerical gradients, 150 its): sup |T_o|^2 ratio over all symmetric S ~', b1)
for which in ['diff', 'To']:
    b = -1e9
    for k in range(3):
        r = minimize(obj_126, rng.normal(size=252), args=(which,), method='L-BFGS-B', options={'maxiter': 150})
        b = max(b, -r.fun)
    print(f'   adversarial on the 126, objective {which}: sup ~', b)
# the Spin(7) point
H7 = np.load('H_bestR.npy')
S = rc.S_of(H7)
s, c, T, To, Td = pieces(S + 1e-9 * rc.S_of(rng.normal(size=126) + 1j * rng.normal(size=126)))
den = 32 * (1 - np.sum(s ** 4))
print('at the R = 7/13 point: |T|^2, |T_o|^2, |T_d|^2, 2Re<T_o,T_d> over 32(1 - tr rho^2):', np.sum(abs(T) ** 2) / den, np.sum(abs(To) ** 2) / den, np.sum(abs(Td) ** 2) / den, 2 * np.real(np.vdot(To, Td)) / den)
print('    |c_ii|^2 of the Takagi vectors:', np.round(np.sum(abs(np.einsum("iia->ia", c)) ** 2, axis=1), 4), ' s^2:', np.round(s ** 2, 5))
