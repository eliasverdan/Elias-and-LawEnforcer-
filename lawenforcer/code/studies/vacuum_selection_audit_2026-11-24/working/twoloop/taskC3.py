"""Task C (c), corrected pairing of the O(128) sectors of the linearised flow at c = lam c_N (gauge, Yukawa off):
J1 = d(beta_1)/dc x 16pi^2 and J2 = d(beta_2)/dc x (16pi^2)^2 commute; the sectors are identified from the spectrum of
J1 + theta J2 (eigenvalue = e1 + theta e2). (taskC2.py's restriction to the degenerate one-loop eigenspace used the
real parts of numpy's eigenvectors and is not reliable; this replaces it.) Usage: py -3.11 taskC3.py > taskC3.log"""
import sys
import numpy as np
import tl_paths
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
m = T.model(); poly = T.Poly(); w = m.w
U = poly.U; K16 = T.K16
g_z = {'4': 0.0, 'L': 0.0, 'R': 0.0}; fam_z = [{'f': 0.0, 'y': 0.0}] * 3
def jac(fun, a, h=1e-3):
    J = np.zeros((13, 13))
    for k in range(13):
        e = np.zeros(13); e[k] = 1.0
        D1 = (fun(a + h * e) - fun(a - h * e)) / (2 * h); D2 = (fun(a + 2 * h * e) - fun(a - 2 * h * e)) / (4 * h)
        J[:, k] = (4 * D1 - D2) / 3
    return J
a0 = U.T @ w.cN
J1 = jac(lambda a: U.T @ w.beta_c(U @ a, g_z, fam_z) * K16, a0)
J2 = jac(lambda a: poly.beta2_a(a, g_z, fam_z) * K16 ** 2, a0)
print('spectrum of J1:', np.round(np.sort(np.linalg.eigvals(J1).real), 6).tolist())
print('spectrum of J2:', np.round(np.sort(np.linalg.eigvals(J2).real), 4).tolist())
print('commutator norm (relative):', np.linalg.norm(J1 @ J2 - J2 @ J1) / (np.linalg.norm(J1) * np.linalg.norm(J2)))
for th in (1e-3, -2e-3):
    ev = np.sort(np.linalg.eigvals(J1 + th * J2).real)
    print(f'spectrum of J1 + ({th}) J2:', np.round(ev, 6).tolist())
# minimal polynomial checks: (J1 - 24)(J1 - 288)(J1 - 544) = 0 and (J2 + 2888)(J2 + 8696)(J2 + 14328) = 0; joint projectors
I = np.eye(13)
P4 = (J1 - 288 * I) @ (J1 - 544 * I) / ((24 - 288) * (24 - 544))
P2 = (J1 - 24 * I) @ (J1 - 544 * I) / ((288 - 24) * (288 - 544))
P0 = (J1 - 24 * I) @ (J1 - 288 * I) / ((544 - 24) * (544 - 288))
print('projector checks: P4^2 = P4', np.abs(P4 @ P4 - P4).max(), '; ranks', [int(round(np.trace(P))) for P in (P4, P2, P0)])
for nm, P, e1 in (('rank-4 (shape) sector', P4, 24.0), ('rank-2 (norm-fraction) sector', P2, 288.0), ('singlet', P0, 544.0)):
    e2 = np.trace(J2 @ P) / np.trace(P)
    dev = np.abs(J2 @ P - e2 * P).max()
    print(f'{nm:30s}: one-loop exponent {e1:.1f} lam; two-loop {e2:.3f} lam^2 (J2 P = e2 P to {dev:.1e}); two-loop/one-loop = {e2 / e1 / K16:+.4f} lam; '
          f'|.| = 25 % at lam = {0.25 * e1 * K16 / abs(e2):.3f}, 50 % at lam = {0.5 * e1 * K16 / abs(e2):.3f}')
print('literature [H]: rank-4: -4(5n+82) = %.0f; singlet: -36(3n+14) = %.0f (n = 128)' % (-4 * (5 * 128 + 82), -36 * (3 * 128 + 14)))
