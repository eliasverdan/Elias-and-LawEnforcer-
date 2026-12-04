"""Quick checks behind the 7 Oct screen of dynamics sources (NOTE.md section 1; chat of 7 Oct 2026).

Not a frozen protocol. Estimates are labelled as such.
  1. DeWitt inertia on Sym^2(R^{1,3}) for several lambda; the negative block at lambda = -1/2.
  2. The unimodular fibre (traceless h): inertia (6,3) for every lambda.
  3. The minimal-representation K-types of O(6,4) (dimensions only; minrep_check.py does the real check).
  4. One-loop SM couplings at m_R = 4.52e13 GeV: the PS matching, and g4^2/gL^2 there (the CSDR screen).
  5. Rough gauge-mediated p -> e+ pi0 lifetime for (6,2,2) X/Y vectors at M_X (the linear SO(10) screen).
"""
import math
import sys

import numpy as np

sys.stdout.reconfigure(newline="\n")

eta = np.diag([-1.0, 1.0, 1.0, 1.0])
n = 4

basis, labels = [], []
for i in range(n):
    for j in range(i, n):
        E = np.zeros((n, n))
        E[i, j] = E[j, i] = 1.0
        if i != j:
            E /= math.sqrt(2)
        basis.append(E)
        labels.append((i, j))


def dewitt(h, k, lam):
    hu = eta @ h @ eta
    return np.trace(hu @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)


def gram(lam, B):
    return np.array([[dewitt(a, b, lam) for b in B] for a in B])


def inertia(M, tol=1e-12):
    w = np.linalg.eigvalsh(M)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


print("1. DeWitt inertia on Sym^2(R^{1,3}), G = h.h + lambda (tr h)^2")
for lam in (-1.0, -0.5, -0.25, 0.0):
    print(f"   lambda={lam:+.2f}: (pos,neg,zero) = {inertia(gram(lam, basis))}")
G = gram(-0.5, basis)
w, V = np.linalg.eigh(G)
neg = V[:, w < 0]
print("   negative eigenvectors at lambda=-1/2 (components on (i,j)); they span {h_0i, eta}:")
for c in neg.T:
    nz = {labels[k]: round(float(c[k]), 3) for k in range(len(c)) if abs(c[k]) > 1e-9}
    print("     ", nz)

print("\n2. Unimodular fibre: traceless h (eta^{mu nu} h_{mu nu} = 0)")
T = np.array([np.trace(eta @ E) for E in basis])
_, s, vt = np.linalg.svd(T.reshape(1, -1))
B9 = [sum(c * E for c, E in zip(row, basis)) for row in vt[1:]]
for lam in (-1.0, -0.5, 0.0, 0.7):
    print(f"   lambda={lam:+.2f}: inertia on traceless = {inertia(gram(lam, B9))}")
print("   so(6,3): compact part so(6)+so(3) = su(4)+su(2); Spin(9) 16 -> (4,2)+(4bar,2): vector-like")

print("\n3. Minimal rep of O(6,4): K-types H^a(R^6) x H^b(R^4) with a + 2 = b + 1")


def harm_dim(a, m):
    c = lambda N, K: math.comb(N, K) if N >= K >= 0 else 0  # noqa: E731
    return c(a + m - 1, m - 1) - c(a + m - 3, m - 1)


for a in range(4):
    b = a + 1
    yam = a * (a + 4) - b * (b + 2) + (6 + 4 - 4) * (6 - 4) / 4
    su4 = {0: "1", 1: "6", 2: "20'", 3: "50"}[a]
    print(f"   a={a}, b={b}: dims {harm_dim(a, 6)} x {harm_dim(b, 4)} -> ({su4},{b + 1},{b + 1}),"
          f" Yamabe eigenvalue {yam:+.1f}")

print("\n4. One-loop SM couplings at m_R = 4.52e13 GeV (GUT-normalised alpha_1; rough MS-bar inputs at MZ)")
MZ = 91.1876
a_inv = {1: 59.0, 2: 29.6, 3: 8.5}
bcoef = {1: 41 / 10, 2: -19 / 6, 3: -7}
L = math.log(4.52e13 / MZ)
ai = {k: a_inv[k] - bcoef[k] / (2 * math.pi) * L for k in a_inv}
print(f"   1/alpha_1,2,3 = {ai[1]:.2f}, {ai[2]:.2f}, {ai[3]:.2f}")
print(f"   PS matching (3/5)/alpha_R + (2/5)/alpha_4 with alpha_R = alpha_2, alpha_4 = alpha_3:"
      f" {0.6 * ai[2] + 0.4 * ai[3]:.2f} vs 1/alpha_1 = {ai[1]:.2f}")
print(f"   g4^2/gL^2 at m_R = alpha_3/alpha_2 = {ai[2] / ai[3]:.3f}")

print("\n5. Rough gauge-mediated p -> e+ pi0 for (6,2,2) vectors at M_X (one SU(5)-type operator pair;"
      " SO(10)'s extra vectors only shorten it)")
mp, fpi, alphaH, AR, DF, Vud = 0.938, 0.130, 0.0144, 2.5, 1.267, 0.974
hbar_s, yr = 6.582e-25, 3.156e7
for alphaU in (1 / 40, 1 / 45):
    gU2 = 4 * math.pi * alphaU
    for MX in (1.35e15, 2.4e15, 4.7e15, 1e16):
        k = gU2 / (2 * MX ** 2)
        Gam = mp / (32 * math.pi * fpi ** 2) * alphaH ** 2 * AR ** 2 * (1 + DF) ** 2 * k ** 2 \
            * (1 + (1 + Vud ** 2) ** 2)
        print(f"   alpha_U=1/{1 / alphaU:.0f}, M_X={MX:.2e}: tau ~ {hbar_s / Gam / yr:.1e} yr  (Super-K: > 2.4e34)")
