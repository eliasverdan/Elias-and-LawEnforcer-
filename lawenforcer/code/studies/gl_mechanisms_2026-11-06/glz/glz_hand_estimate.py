"""GL-Z hand estimate, before the freeze (ESTIMATE; not decisive; no window, GW point or D5 check is computed).
(a) f(m_R) from f(Lambda_b) = infinity with the gauge couplings frozen at m_R and no Dirac Yukawas, from the one-loop
    f equation with FastYuk's coefficients (control K1): 16 pi^2 df/dt = f (a f^2 - G), a = 21/4 (pattern D) or 17/4
    (one family), G = 45/4 g4^2 + 9/2 gR^2: f^2(m_R) = (G/a) / (1 - exp(-2 G eps/16 pi^2)), eps = ln(Lambda_b/m_R).
(b) The pole ratios of Z-F (f_3, y_3, s_3 all at their pole, no gauge terms): x^2 = 16 pi^2 q_x/eps with
    sum_t M[x,t] q_t = 1/2, M[x,t] = A[x,t] + T[x] delta_xt; and the exponents of ratio deviations in ln eps
    (eigenvalues of -2 diag(q) M); likewise for Z-A's f alone (patterns D and S).
(c) GL-W's B parts at (0.5681, D), F(0.5) (record, glw_windows.json) scaled with f^4 in the fermion part only."""
import sys, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
K16 = 16 * math.pi ** 2
MR = 4.518e13
g4, gR = 0.568090, 0.540755
G = 45 / 4 * g4 ** 2 + 9 / 2 * gR ** 2
print(f'(a) G(m_R) = {G:.4f}; quasi-fixed points f* = sqrt(G/a): D {math.sqrt(G / 5.25):.4f}, one family {math.sqrt(G / 4.25):.4f}')
print('    Lambda_b      eps     f_D(m_R)  f_S(m_R)   (f(Lambda_b) = infinity, gauge frozen at m_R)')
for Lb in (1e15, 2e15, 5e15, 1e16, 3e16, 1e17, 1e18, 2.4e18):
    eps = math.log(Lb / MR); d = 1 - math.exp(-2 * G * eps / K16)
    print(f'    {Lb:9.2e}  {eps:6.3f}   {math.sqrt(G / 5.25 / d):.4f}    {math.sqrt(G / 4.25 / d):.4f}')
A = np.array([[3.75, 2.0, 7.5]] * 3); T = np.array([0.5, 4.0, 1.0])
M = A + np.diag(T)
q = np.linalg.solve(M, 0.5 * np.ones(3))
ev = np.linalg.eigvals(-2 * np.diag(q) @ M)
print(f'(b) Z-F pole: q = {np.round(q, 6)}; f^2 : y^2 : s^2 = {np.round(q / q[1], 4)}; exponents in ln eps {np.round(ev, 4)}')
print(f'    x^2 eps at the pole: f^2 eps = {K16 * q[0]:.3f}, y^2 eps = {K16 * q[1]:.3f}, s^2 eps = {K16 * q[2]:.3f}')
for eps in (3.5, 5.0):
    print(f'    pole values at eps = {eps}: f {math.sqrt(K16 * q[0] / eps):.3f}, y {math.sqrt(K16 * q[1] / eps):.3f}, '
          f'|s| {math.sqrt(K16 * q[2] / eps):.3f}; y_t^max = sqrt(y^2 + s^2/12) = '
          f'{math.sqrt(K16 * (q[1] + q[2] / 12) / eps):.3f} (no gauge terms)')
for pat, nf in (('D', 3), ('S', 1)):
    Mf = 3.75 * np.eye(nf) + 0.5 * np.ones((nf, nf))
    qf = np.linalg.solve(Mf, 0.5 * np.ones(nf))
    evf = np.linalg.eigvals(-2 * np.diag(qf) @ Mf)
    print(f'    Z-A f alone, pattern {pat}: q = {np.round(qf, 6)}; exponents {np.round(np.sort(evf.real), 4)}')
Bs, Bv, Bf = 0.004247511100334695, 0.0038088721887086087, -0.000247331585089516
for pat, w in (('D', 1.0), ('S', 1 / 3)):
    fz = 0.5681 * ((Bs + Bv) / (-Bf * w)) ** 0.25
    print(f'(c) B = 0 with only the fermion part scaled as f^4 (pattern {pat}): f(mu*) ~ {fz:.3f}')
