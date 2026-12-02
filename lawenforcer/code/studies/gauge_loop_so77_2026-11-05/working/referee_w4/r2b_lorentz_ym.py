"""Referee W4, novelty check: does W3 M4's 'tachyon at -1 for kappa_L = +1' (tree-level Lorentz Yang-Mills term,
W3 normalisation kL = -(1/4) sum eta^mm eta^nn tr(F_mn F_mn) on the Lorentz block) sit in the axial torsion mode?
Computes the Lorentz-YM kinetic form restricted to S^d (omega_ab mu = eps_ab mu d S^d) and the resulting pole with the
tree algebraic form A = -6 eta (referee r2, healthy-graviton sign). Pure numpy, referee parametrisation."""
import sys
import numpy as np
sys.path.insert(0, '.')
from r_common import *
sys.stdout.reconfigure(encoding='utf-8')
def kinetic_form(k_up):
    """M(k)_{de} for the term kL, field S^d e^{-ikx}: F_mn = -i(k_m W_n - k_n W_m)."""
    k_lo = ETA4 @ k_up
    Ws = [W_from_lorentz(axial_to_lorentz(np.eye(4)[d]))[:, :4, :4] for d in range(4)]
    M = np.zeros((4, 4), complex)
    for d in range(4):
        for e in range(4):
            val = 0
            for m in range(4):
                for n in range(4):
                    Fd = -1j * (k_lo[m] * Ws[d][n] - k_lo[n] * Ws[d][m])
                    Fe = -1j * (k_lo[m] * Ws[e][n] - k_lo[n] * Ws[e][m])
                    # Hessian of -(1/4) eta eta tr(F F) for complex amplitudes: M_de = -(1/2) eta eta tr(conj(Fd) Fe)
                    val += -0.5 * ETA4[m, m] * ETA4[n, n] * np.trace(np.conj(Fd) @ Fe)
            M[d, e] = val
    return np.real(0.5 * (M + M.conj().T))
Mr = kinetic_form(np.array([1.0, 0, 0, 0]))
Ms = kinetic_form(np.array([0, 0, 0, 1.0]))
print('Lorentz-YM (W3 kL normalisation) restricted to the axial S^d, rest frame (coefficient of w^2):\n', np.round(Mr, 6))
print('spacelike frame (k_z = 1):\n', np.round(Ms, 6))
A = -6 * ETA4
for kL in (1.0, -1.0):
    Dsp = kL * Mr[1:, 1:]; Asp = A[1:, 1:]
    s = -np.linalg.eigvals(np.linalg.solve(Dsp, Asp))
    print(f'kappa_L = {kL:+.0f}: rest-frame poles of the axial sector s = {np.round(np.sort(np.real(s)), 6)} '
          f'(kinetic sign on spatial S: {"healthy" if np.all(np.diag(Dsp) > 0) else "ghost"})')
