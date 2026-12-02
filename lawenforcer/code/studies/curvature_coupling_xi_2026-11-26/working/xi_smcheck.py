"""Scoping XI: check of the general one-loop xi beta function used in xi_run.py on the Standard Model Higgs.
General (real canonical scalars, V = (1/24) lam_abcd phi^4, 2-component fermions with mass matrix M = Y^a phi_a):
  16 pi^2 beta(xi_ab - delta/6) = lam_abef (xi-1/6)_ef + 2 Re tr(Y^a+ Y^a) (xi-1/6)_ab - 6 g^2 C2 (xi-1/6)_ab  (diagonal case)
built numerically for the SM Higgs (4 real fields, V = lam |H|^4, top Yukawa, 3 colours) and compared with the known
16 pi^2 beta_xi = (xi - 1/6)(12 lam + 6 y_t^2 - 9/2 g^2 - 3/2 g'^2). Also an O(n) check of the Hessian-trace route."""
import itertools
import numpy as np

lam, yt, g2, g1 = 0.13, 0.94, 0.65, 0.36
n = 4


def V(p):  # lam |H|^4 with H = (p0 + i p1, p2 + i p3)/sqrt2
    return lam * (p @ p / 2) ** 2


def hessV(p, h=1e-4):
    H = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            ea = np.eye(n)[a] * h; eb = np.eye(n)[b] * h
            H[a, b] = (V(p + ea + eb) - V(p + ea - eb) - V(p - ea + eb) + V(p - ea - eb)) / (4 * h * h)
    return H


# Hessian-trace route: sum_e lam_aaee = 2 [Hess V(e_a)]_ee summed over e
A = np.mean([2 * np.trace(hessV(np.eye(n)[a])) for a in range(n)])
# Yukawa: neutral component phi_2 (real part of H^0) couples t t^c with y_t/sqrt2, 3 colours; the charged/other
# components couple b-t combinations; for the trace per real component, SU(2) symmetry gives the same for all 4.
# Build explicitly: fermions per colour (t, b, t^c); M = y_t (H^0 t - H^+ b) t^c ; 2-comp symmetric matrix on 3x3 colours
def Ymat(a):
    Y = np.zeros((9, 9), complex)
    # basis per colour c: t_c (0..2), b_c (3..5), tc_c (6..8)
    coef = {0: (0, 0), 1: (0, 0), 2: (0, 0), 3: (0, 0)}
    for c in range(3):
        # H^+ = (p0 + i p1)/sqrt2, H^0 = (p2 + i p3)/sqrt2; mass term y_t (H^0 t - H^+ b) tc
        if a in (2, 3):
            val = yt / np.sqrt(2) * (1 if a == 2 else 1j)
            Y[c, 6 + c] = Y[6 + c, c] = val
        else:
            val = -yt / np.sqrt(2) * (1 if a == 0 else 1j)
            Y[3 + c, 6 + c] = Y[6 + c, 3 + c] = val
    return Y


Y2 = np.mean([np.real(np.trace(Ymat(a).conj().T @ Ymat(a))) for a in range(n)])
gauge = 6 * (g2 ** 2 * 0.75 + g1 ** 2 * 0.25)
coef = A + 2 * Y2 - gauge
known = 12 * lam + 6 * yt ** 2 - 4.5 * g2 ** 2 - 1.5 * g1 ** 2
print(f'quartic part {A:.6f} (12 lam = {12 * lam:.6f}); Yukawa 2 Y2 = {2 * Y2:.6f} (6 y_t^2 = {6 * yt ** 2:.6f}); '
      f'total {coef:.6f} vs known {known:.6f}: diff {coef - known:.2e}')
# O(n) norm check
for nn in (4, 10, 60):
    lam2 = 0.7
    f = lambda p: lam2 / 4 * (p @ p) ** 2
    def hs(p, h=1e-4):
        H = np.zeros((nn, nn))
        for a in range(nn):
            ea = np.eye(nn)[a] * h
            H[a, a] = (f(p + ea) - 2 * f(p) + f(p - ea)) / h ** 2
        return H
    Ao = 2 * np.trace(hs(np.eye(nn)[0]))
    print(f'O({nn}): Hessian-trace route {Ao:.6f} vs 2 lam (n + 2) = {2 * lam2 * (nn + 2):.6f}')
