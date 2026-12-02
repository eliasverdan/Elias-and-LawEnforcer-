"""Referee 2: channel weights p of the three named points (own construction), and the Takagi split T = T_o + T_d there."""
import numpy as np
from scipy.optimize import minimize
import rc
from r7_takagi_lib import pieces

rng = np.random.default_rng(2)
np.set_printoptions(precision=6, suppress=True, linewidth=170)
H7 = np.load('H_bestR.npy')


def negT(th):
    S = np.diag(np.exp(1j * th)) / 4
    return -rc.invariants(S)[1]


best = (0, None)
for _ in range(8):
    r = minimize(negT, 2 * np.pi * rng.random(16), method='BFGS')
    if -r.fun > best[0]:
        best = (-r.fun, r.x)
S55 = np.diag(np.exp(1j * best[1])) / 4
print('SO(5)xSO(5) point as diag(phases)/4 in the weight basis: |T|^2 =', best[0], ' phases/pi =', np.round((best[1] % (2 * np.pi)) / np.pi, 4))
for name, S in [('hw', rc.hw_S()), ('R = 7/13 point', rc.S_of(H7)), ('SO(5)xSO(5)', S55)]:
    H = rc.H_of(S); H = H / np.linalg.norm(H)
    p = rc.pvec(H); q = rc.qvec(H)
    F = rc.F_direct(H)[0]
    print(f'{name}: p = {p}  (x 210: {np.round(p * 210, 6)})  F = {F:.8f}  k.p = {np.array([165., 21., -3., 45.]) @ p:.8f}')
    print(f'      q = {q}')
    if name != 'hw':
        Sp = S / np.linalg.norm(S)                       # degenerate singular values: one (non-unique) Takagi frame
        s, c, T, To, Td = pieces(Sp)
        den = 32 * (1 - np.sum(s ** 4))
        cii = np.sum(abs(np.einsum('iia->ia', c)) ** 2, axis=1)
        print(f'      Takagi split: |T|^2 = {np.sum(abs(T) ** 2):.6f}, |T_o|^2 = {np.sum(abs(To) ** 2):.6f}, |T_d|^2 = {np.sum(abs(Td) ** 2):.6f}, 2Re<T_o,T_d> = {2 * np.real(np.vdot(To, Td)):.6f}, 32(1 - tr rho^2) = {den:.6f}')
        print(f'      s^2 = {np.round(s ** 2, 5)}')
        print(f'      |c_ii|^2 = {np.round(cii, 4)}')
