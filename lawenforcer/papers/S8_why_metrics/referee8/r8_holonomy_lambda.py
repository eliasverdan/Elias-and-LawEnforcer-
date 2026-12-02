# r8_holonomy_lambda.py  (referee 8 of S8, 20 Nov 2026)
#
# PURPOSE. The record computed the holonomy so(6,4) of the densitised fibre metric at lambda = -1/2 only (FH referee:
# "Numerics at lambda = -1/2 except out_rf1").  S8 states the curvature for general lambda and then "So the full
# holonomy is the generic case".  Check the infinitesimal holonomy at a second value lambda < -1/4.
#
# EXPECTED (written before the first run): at g = eta, for lambda = -1/2 and lambda = -1.3 and s = 1/2, 1:
#   rank of the point values R(X,Y) = 36; rank of {R(X,Y), (nabla_W R)(X,Y)} = 45 = dim so(6,4); all values lie in
#   so(V,G).  For s = 0: 6 and 6.
# The curvature uses the closed formula verified in r8_fibre_check2.py; nabla R by the complex-step derivative.
#
# Run: py -3.11 r8_holonomy_lambda.py > r8_holonomy_lambda_out.txt

import itertools
import numpy as np

IDX = [(i, j) for i in range(4) for j in range(i, 4)]


def E(i, j):
    m = np.zeros((4, 4))
    m[i, j] = m[j, i] = 1.0
    return m


BASIS = [E(i, j) for (i, j) in IDX]
coords = lambda h: np.array([h[i, j] for (i, j) in IDX])


def Gl(A, B, lam):
    return np.trace(A @ B) + lam * np.trace(A) * np.trace(B)


def conn(g, s, lam, h, k):
    gi = np.linalg.inv(g)
    A, B = gi @ h, gi @ k
    I = np.eye(4)
    t = s / (2 * (1 + 4 * lam))
    alpha = t * (Gl(I, B, lam) * A - Gl(A, B, lam) * I) + (s / 2) * np.trace(A) * B
    return -0.5 * (h @ gi @ k + k @ gi @ h) + g @ alpha


def R(g, s, lam, X, Y, Z):
    gi = np.linalg.inv(g)
    A1, A2, A3 = gi @ X, gi @ Y, gi @ Z
    hat = lambda h: h - 0.25 * np.trace(gi @ h) * g
    Gh = lambda h, k: Gl(gi @ h, gi @ k, lam)
    C = A1 @ A2 - A2 @ A1
    kap = -s ** 2 / (1 + 4 * lam)
    return -0.25 * g @ (C @ A3 - A3 @ C) + kap * (Gh(hat(Y), Z) * hat(X) - Gh(hat(X), Z) * hat(Y))


def nablaR(g, s, lam, W, X, Y, Z, eps=1e-30):
    dR = np.imag(R(g + 1j * eps * W, s, lam, X, Y, Z)) / eps
    return (dR + conn(g, s, lam, W, R(g, s, lam, X, Y, Z)) - R(g, s, lam, conn(g, s, lam, W, X), Y, Z)
            - R(g, s, lam, X, conn(g, s, lam, W, Y), Z) - R(g, s, lam, X, Y, conn(g, s, lam, W, Z)))


def endo(f):
    return np.array([coords(f(Z)) for Z in BASIS]).T


eta = np.diag([1.0, -1.0, -1.0, -1.0])   # S8's convention
ok = True
for lam in [-0.5, -1.3]:
    M = np.array([[Gl(np.linalg.inv(eta) @ a, np.linalg.inv(eta) @ b, lam) for b in BASIS] for a in BASIS])
    ev = np.linalg.eigvalsh(M)
    for s in [0.0, 0.5, 1.0]:
        pts = [endo(lambda Z: R(eta, s, lam, BASIS[a], BASIS[b], Z)) for a, b in itertools.combinations(range(10), 2)]
        ders = [endo(lambda Z: nablaR(eta, s, lam, BASIS[w], BASIS[a], BASIS[b], Z))
                for w in range(10) for a, b in itertools.combinations(range(10), 2)]
        r0 = np.linalg.matrix_rank(np.array([p.reshape(-1) for p in pts]), tol=1e-8)
        r1 = np.linalg.matrix_rank(np.array([p.reshape(-1) for p in pts + ders]), tol=1e-8)
        inso = max(np.abs(p.T @ M + M @ p).max() for p in pts + ders)
        exp0, exp1 = (6, 6) if s == 0 else (36, 45)
        print(f"lambda={lam:+.2f} (signature {int((ev > 0).sum())},{int((ev < 0).sum())}), s={s}: "
              f"point span {r0} (exp {exp0}), with nabla R {r1} (exp {exp1}); max |X^T G + G X| = {inso:.1e}")
        ok = ok and r0 == exp0 and r1 == exp1 and inso < 1e-9
print("holds:", ok)
