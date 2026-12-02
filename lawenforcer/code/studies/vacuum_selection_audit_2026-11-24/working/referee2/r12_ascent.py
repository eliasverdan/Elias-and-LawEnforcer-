"""Referee 2: small-step gradient ascent of F from slightly perturbed copies of the Spin(7) point and of the
SO(5)xSO(5) point (no line search, so no jumping between basins)."""
import numpy as np
import rc

rng = np.random.default_rng(10)
Ta = rc.T126


def FG(H):
    V = Ta @ H
    M = np.real(V.conj() @ V.T)
    g = 4 * np.einsum('aij,aj->i', Ta, M @ V)
    return np.sum(M * M), g - np.vdot(H, g).real * H


H7 = np.load('H_bestR.npy'); H7 /= np.linalg.norm(H7)
F7 = FG(H7)[0]
for eps in [0.01, 0.03]:
    for trial in range(2):
        d = rng.normal(size=126) + 1j * rng.normal(size=126); d /= np.linalg.norm(d)
        H = H7 + eps * d; H /= np.linalg.norm(H)
        log = []
        for it in range(60001):
            F, g = FG(H)
            if it in (0, 100, 1000, 5000, 20000, 60000):
                log.append((it, round(F - F7, 6), round(float(np.linalg.norm(H - H7 * np.vdot(H7, H) / abs(np.vdot(H7, H)))), 4)))
            if F > F7 + 0.5:
                log.append((it, round(F - F7, 6), 'left upward'))
                break
            H = H + 0.002 * g; H /= np.linalg.norm(H)
        print(f'Spin(7) point, perturbation {eps}, trial {trial}: (iteration, F - F0, distance) = {log}', flush=True)
