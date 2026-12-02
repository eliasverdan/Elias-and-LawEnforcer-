# r8_fibre_check2.py  (referee 8 of S8, 20 Nov 2026) -- second run of check F2 only.
#
# WHY: in r8_fibre_check.py, F2 FAILED its stated threshold (relative residual < 1e-6): the residuals were 1.4e-6 to
# 5.2e-4, against 0.17-1.75 without the kappa term.  The derivative there was a central finite difference.  Here the
# derivative of the (analytic) connection formula is taken by the complex-step method, which has no cancellation error.
#
# EXPECTED (written before this run): relative residual of the curvature formula
#   R(h1,h2)h3 = -(1/4) g[[A1,A2],A3] + kappa (G(h2^,h3) h1^ - G(h1^,h3) h2^),  kappa = -s^2/(1+4 lambda),
# below 1e-10 for the same (s, lambda) and fresh random points; and above 1e-2 if kappa is replaced by +s^2/(1+4 lambda).
#
# Run: py -3.11 r8_fibre_check2.py > r8_fibre_check2_out.txt

import numpy as np

rng = np.random.default_rng(777)


def Gl(A, B, lam):
    return np.trace(A @ B) + lam * np.trace(A) * np.trace(B)


def conn(g, s, lam, h, k):
    gi = np.linalg.inv(g)
    A, B = gi @ h, gi @ k
    I = np.eye(4)
    t = s / (2 * (1 + 4 * lam))
    c = s / 2
    alpha = t * (Gl(I, B, lam) * A - Gl(A, B, lam) * I) + c * np.trace(A) * B
    return -0.5 * (h @ gi @ k + k @ gi @ h) + g @ alpha


def dconn(g, s, lam, X, h, k, eps=1e-30):
    return np.imag(conn(g + 1j * eps * X, s, lam, h, k)) / eps


def curvature(g, s, lam, X, Y, Z):
    return (dconn(g, s, lam, X, Y, Z) - dconn(g, s, lam, Y, X, Z)
            + conn(g, s, lam, X, conn(g, s, lam, Y, Z)) - conn(g, s, lam, Y, conn(g, s, lam, X, Z)))


def claim(g, s, lam, X, Y, Z, kappa):
    gi = np.linalg.inv(g)
    A1, A2, A3 = gi @ X, gi @ Y, gi @ Z
    hat = lambda h: h - 0.25 * np.trace(gi @ h) * g
    Gh = lambda h, k: Gl(gi @ h, gi @ k, lam)
    C = A1 @ A2 - A2 @ A1
    return -0.25 * g @ (C @ A3 - A3 @ C) + kappa * (Gh(hat(Y), Z) * hat(X) - Gh(hat(X), Z) * hat(Y))


def random_lorentzian():
    while True:
        P = rng.normal(size=(4, 4))
        if abs(np.linalg.det(P)) > 0.3:
            return P.T @ np.diag([-1.0, 1, 1, 1]) @ P


def rs():
    S = rng.normal(size=(4, 4))
    return S + S.T


ok = True
for (s, lam) in [(0.5, -0.5), (1.0, -0.5), (0.3, -1.3), (0.7, 0.3), (-0.4, -0.5)]:
    g = random_lorentzian()
    kap = -s ** 2 / (1 + 4 * lam)
    w, wf = 0.0, 0.0
    for _ in range(6):
        X, Y, Z = rs(), rs(), rs()
        R = curvature(g, s, lam, X, Y, Z)
        w = max(w, np.linalg.norm(R - claim(g, s, lam, X, Y, Z, kap)) / np.linalg.norm(R))
        wf = max(wf, np.linalg.norm(R - claim(g, s, lam, X, Y, Z, -kap)) / np.linalg.norm(R))
    print(f"s={s:+.2f} lambda={lam:+.2f} kappa={kap:+.4f}: rel. residual {w:.1e}; with -kappa {wf:.2e}")
    ok = ok and w < 1e-10 and wf > 1e-2
print("F2 (complex step) holds:", ok)
