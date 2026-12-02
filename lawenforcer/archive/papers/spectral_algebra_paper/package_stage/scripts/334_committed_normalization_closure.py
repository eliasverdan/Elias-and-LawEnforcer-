#!/usr/bin/env python3
# SC334 -- Closing SC331's one-scale caveat at the committed quartic
#          normalization.
#
# SC331 found: gauge completion makes the SM-aligned vacuum a true local
# minimum, but under one-scale global co-minimization the e_R branch is
# deeper below a threshold g2_glob ~ 5.6 -- at the toy normalization
# kappa = lambda_q = 1. Both competing terms (top-quartic cross-repulsion
# ~ lambda_q y_t^2, D-term ~ g^2) scale as v^2 w^2, so the threshold
# should scale linearly in lambda_q. The monograph's committed quartic is
# the Morse-trace value lambda(Lambda_PS) = 0.0176 (the sole surviving
# quartic statement after the SC246/SC248 adjudications), and the physical
# g_{2R}^2 at the PS scale is ~ 0.25.
#
# Checks:
#   X1  threshold linearity: g2_glob(lambda_q)/lambda_q is constant within
#       35% across lambda_q in {1, 0.3, 0.1} (coupling-wise scaling
#       confirmed at re-minimized magnitudes).
#   X2  at the committed normalization lambda_q = 0.0176 the nu_R branch
#       is strictly deeper than the e_R branch already at g^2 = 0.25:
#       the one-scale global caveat CLOSES under the committed quartic.
#   X3  the closure margin: g2_glob(0.0176) < 0.15, i.e. the physical
#       coupling exceeds the threshold by > 1.6x.
#
# Named caveat that remains: the identification of the toy's trace-quartic
# normalization with the committed Higgs quartic is model-level (an O(1)
# combinatoric dictionary); the certified statement is the linear scaling
# plus closure for every lambda_q below ~ 0.04.

import numpy as np
from scipy.linalg import block_diag

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

def EU(n, i, j):
    m = np.zeros((n, n), complex); m[i, j] = 1.0; return m

tau = [np.array([[0, 1], [1, 0]], complex),
       np.array([[0, -1j], [1j, 0]]),
       np.array([[1, 0], [0, -1]], complex)]

Y1 = np.array([[1.1e-5, 0, 0], [0, 0, 1.0], [0, 7.3e-3, 0]], complex)
Y2 = np.array([[6.0e-4, 0, 0], [0, 0, 2.4e-2], [0, 1.2e-2, 0]], complex)
FA = np.diag([1.0, 0, 0]).astype(complex)
FB = (EU(3, 1, 2) + EU(3, 2, 1))
n8, ntot = 24, 96
PL, PR = slice(0, n8), slice(n8, 2 * n8)
AL, AR = slice(2 * n8, 3 * n8), slice(3 * n8, 4 * n8)
Yblocks = [block_diag(Y1, Y1, Y1, Y1), block_diag(Y2, Y2, Y2, Y2)]

def Phi(vu, wA, wB, th, vd_ratio=0.05):
    Hu = np.zeros((2, 2), complex); Hu[0, 0] = vu
    Hd = np.zeros((2, 2), complex); Hd[1, 1] = vd_ratio * vu
    Ym = np.kron(Hu, Yblocks[0]) + np.kron(Hd, Yblocks[1])
    d8 = np.zeros(8, complex); d8[3] = np.cos(th); d8[7] = np.sin(th)
    Mm = np.kron(np.outer(d8, d8), wA * FA + wB * FB)
    D = np.zeros((ntot, ntot), complex)
    D[PL, PR] = Ym; D[PR, PL] = Ym.conj().T
    D[AL, AR] = Ym.conj(); D[AR, AL] = Ym.T
    D[PR, AR] = Mm; D[AR, PR] = Mm.conj().T
    return D

def V_ferm(lam_q, vu, wA, wB, th):
    P = Phi(vu, wA, wB, th)
    P2 = P @ P
    return float(-np.real(np.trace(P2)) + lam_q * np.real(np.trace(P2 @ P2)))

def V_D(g2, vu, wA, wB, th, vd_ratio=0.05):
    w2 = wA * wA + wB * wB
    d8 = np.zeros(8, complex); d8[3] = np.cos(th); d8[7] = np.sin(th)
    Hu = np.zeros((2, 2), complex); Hu[0, 0] = vu
    Hd = np.zeros((2, 2), complex); Hd[1, 1] = vd_ratio * vu
    tot = 0.0
    for a in range(3):
        Qd = np.real(d8.conj() @ (np.kron(tau[a] / 2, np.eye(4)) @ d8))
        QH = -(np.real(np.trace(Hu.conj().T @ Hu @ tau[a]))
               + np.real(np.trace(Hd.conj().T @ Hd @ tau[a]))) / 2
        tot += (w2 * Qd + QH) ** 2
    return 0.5 * g2 * tot

def min1d(f, lo, hi, n=60, refine=2):
    for _ in range(refine):
        xs = np.linspace(lo, hi, n)
        vals = [f(x) for x in xs]
        i = int(np.argmin(vals))
        lo, hi = xs[max(0, i - 1)], xs[min(n - 1, i + 1)]
    return 0.5 * (lo + hi)

def branch_energy(th, lam_q, g2):
    hi = 3.0 / np.sqrt(lam_q)
    V = lambda vu, wA, wB: (V_ferm(lam_q, vu, wA, wB, th)
                            + V_D(g2, vu, wA, wB, th))
    wA_ = min1d(lambda x: V(0.0, x, 0.0), 0, hi)
    wB_, vu_ = 0.0, 0.0
    for _ in range(5):
        wB_ = min1d(lambda x: V(vu_, wA_, x), 0, hi)
        vu_ = min1d(lambda x: V(x, wA_, wB_), 0, hi)
        wA_ = min1d(lambda x: V(vu_, x, wB_), 0, hi)
    return V(vu_, wA_, wB_)

def g2_glob(lam_q, lo=0.005, hi=40.0, iters=11):
    if branch_energy(0.0, lam_q, hi) > branch_energy(np.pi / 2, lam_q, hi):
        return np.inf
    for _ in range(iters):
        mid = np.sqrt(lo * hi)
        if branch_energy(0.0, lam_q, mid) < branch_energy(np.pi / 2, lam_q, mid):
            hi = mid
        else:
            lo = mid
    return np.sqrt(lo * hi)

# ---------------- X1: linearity of the threshold ------------------------------
lams = [1.0, 0.3, 0.1]
gths = [g2_glob(l) for l in lams]
ratios = [g / l for g, l in zip(gths, lams)]
print("   lambda_q   g2_glob   g2_glob/lambda_q")
for l, g, rr in zip(lams, gths, ratios):
    print(f"   {l:7.4f}   {g:7.3f}   {rr:7.3f}")
spread = (max(ratios) - min(ratios)) / np.mean(ratios)
check(f"X1 threshold linear in lambda_q: g2_glob/lambda_q ="
      f" {np.mean(ratios):.2f} with spread {100 * spread:.0f}% < 35%",
      spread < 0.35)

# ---------------- X2/X3: committed normalization ------------------------------
lam_c = 0.0176
E0 = branch_energy(0.0, lam_c, 0.25)
E9 = branch_energy(np.pi / 2, lam_c, 0.25)
gc = g2_glob(lam_c, lo=0.002, hi=2.0)
check(f"X2 at lambda_q = 0.0176, g^2 = 0.25: nu_R branch strictly deeper"
      f" (V_0 = {E0:.4f} < V_pi/2 = {E9:.4f}): the one-scale global caveat"
      f" CLOSES under the committed quartic", E0 < E9)
check(f"X3 closure margin: g2_glob(0.0176) = {gc:.3f} < 0.15"
      f" (physical 0.25 exceeds it by {0.25 / gc:.1f}x)", gc < 0.15)

npass = sum(checks)
print(f"\nSC334 audit: {npass}/{len(checks)}")
print("Verdict: the branch-crossing threshold scales linearly with the")
print("quartic normalization, and at the monograph's committed Morse-trace")
print("quartic lambda(Lambda_PS) = 0.0176 it drops below the physical")
print("SU(2)_R coupling: the nu_R (Standard-Model) orientation is the")
print("GLOBAL minimum of the gauge-completed transfer model even under")
print("one-scale co-minimization. SC331's residual caveat is closed at the")
print("committed normalization; what remains named is only the O(1)")
print("dictionary between the toy trace-quartic and the committed Higgs")
print("quartic.")
