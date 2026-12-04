# Referee A: checks A1 (DJ3 identity, norms, one-loop factor) and A2 (E(b,t) at D5).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from refA_base import *

rng = np.random.default_rng(20261111)
print("=== A1: Dynkin indices on S = (10,1,3) ===")
TA = np.array([[np.trace(RA[a] @ RA[b]).real for b in range(15)] for a in range(15)])
TB = np.array([[np.trace(RB[i] @ RB[j]).real for j in range(3)] for i in range(3)])
print("tr_S rho(T_a)rho(T_b) = %.6f delta (expect 3*T(10)=9)" % TA[0, 0], np.allclose(TA, 9 * np.eye(15)))
print("tr_S rho(R_i)rho(R_j) = %.6f delta (expect 10*T(3)=20)" % TB[0, 0], np.allclose(TB, 20 * np.eye(3)))
x = np.trace(RAB[0][0] @ RAB[0][0]).real
print("tr_S (rho(T_a)rho(R_i))^2 = %.6f (expect 3*2=6)" % x)
# cross traces
cr = max(abs(np.trace(RA[a] @ RB[i])) for a in range(15) for i in range(3))
cr2 = max(abs(np.trace(RA[a] @ RAB[b][i])) for a in range(15) for b in range(15) for i in range(3))
cr3 = max(abs(np.trace(RB[j] @ RAB[b][i])) for j in range(3) for b in range(15) for i in range(3))
print("max cross traces (A,B), (A,AB), (B,AB):", cr, cr2, cr3)

print("\n=== A1: HS norms vs crux purity formulas (density matrices) ===")
worst = 0
for _ in range(200):
    H = rand_sym(rng)
    G = G_of(H); G = G / np.trace(G).real
    n11, n151, n13, n153 = hs_norms(G)
    rA = np.trace(G.reshape(4, 2, 4, 2), axis1=1, axis2=3)
    rB = np.trace(G.reshape(4, 2, 4, 2), axis1=0, axis2=2)
    pA = np.trace(rA @ rA).real; pB = np.trace(rB @ rB).real; q = np.trace(G @ G).real
    worst = max(worst, abs(n151 - 0.5 * (pA - 0.25)), abs(n13 - 0.25 * (pB - 0.5)), abs(n11 - 1 / 8),
                abs(n11 + n151 + n13 + n153 - q))
    # generator-sum forms used in the portal
    tg, gA, gB, gAB = channel_coeffs(G)
    worst = max(worst, abs(np.sum(gA ** 2) - n151), abs(np.sum(gB ** 2) / 2 - n13), abs(4 * np.sum(gAB ** 2) - n153))
print("max deviation (crux formulas and generator sums):", worst)

print("\n=== A1: identity tr_S M^2 = 30 l0^2 (trG)^2 + 9 lA^2|G15|^2 + 40 lB^2|G3|^2 + 1.5 lAB^2|G153|^2 ===")
worst = 0; worst_rel = 0
for _ in range(200):
    H = rand_sym(rng); G = G_of(H)
    lam = rng.normal(size=4) * 2
    M = M_of(G, lam)
    assert np.allclose(M, M.conj().T)
    lhs = np.trace(M @ M).real
    n11, n151, n13, n153 = hs_norms(G)
    tg = np.trace(G).real
    rhs = 30 * lam[0] ** 2 * tg ** 2 + 9 * lam[1] ** 2 * n151 + 40 * lam[2] ** 2 * n13 + 1.5 * lam[3] ** 2 * n153
    worst = max(worst, abs(lhs - rhs)); worst_rel = max(worst_rel, abs(lhs - rhs) / abs(rhs))
print("max abs / rel deviation:", worst, worst_rel)
print("tr_S M (should be 30 l0 trG):", end=" ")
H = rand_sym(rng); G = G_of(H); lam = [0.7, -1.1, 0.4, 2.0]
print(np.trace(M_of(G, lam)).real, 30 * 0.7 * np.trace(G).real)

print("\n=== A1: one-loop small-field coefficient ===")
# V1 = (2 real dof per complex comp) * 1/(64 pi^2) * sum_k f(mS2 + mu_k), f(x)=x^2(ln(x/mu^2)-3/2)
def f(x, mu2):
    return x ** 2 * (np.log(x / mu2) - 1.5)
mS2, mu2 = 3.0, 100.0
H = rand_sym(rng); G = G_of(H); G = G / np.trace(G).real
lam = [0.3, -0.5, 0.4, -0.8]
M = M_of(G, lam); ev = np.linalg.eigvalsh(M)
for eps in (1e-2, 5e-3, 2.5e-3):
    V = lambda e: 2 / (64 * np.pi ** 2) * np.sum(f(mS2 + e * ev, mu2))
    second = (V(eps) - 2 * V(0) + V(-eps)) / 2  # = eps^2 * (coefficient of quadratic term)
    L = np.log(mu2 / mS2)
    pred = -(2 * L / (64 * np.pi ** 2)) * eps ** 2 * np.sum(ev ** 2)
    print("eps=%.4f: finite-diff quadratic part %.6e, predicted -(2L/64pi^2) tr M^2 eps^2 = %.6e" % (eps, second, pred))
print("K = L/(32 pi^2): c1 = 9 K lA^2, c3 = 40 K lB^2, c13 = 1.5 K lAB^2, d = 30 K l0^2 [W = K tr_S M^2]")

print("\n=== A2: spectrum of M at D5 (w=1) vs E(b,t) = l0 - 3/8 lA b + 1/2 lB t - 3/16 lAB b t ===")
GD5 = G_of(cfg_D5())
worst = 0
for _ in range(50):
    lam = rng.normal(size=4) * 2
    M = M_of(GD5, lam)
    offd = np.max(np.abs(M - np.diag(np.diag(M))))
    pred = np.array([lam[0] - 3 / 8 * lam[1] * b - 0 + 0.5 * lam[2] * t - 3 / 16 * lam[3] * b * t
                     for b in w10_bl for t in w3_t])
    worst = max(worst, offd, np.max(np.abs(np.diag(M).real - pred)))
print("max deviation (off-diagonal and E(b,t)):", worst)
lam = (0.0, -1.0, -1.0, -1.0)
M = M_of(GD5, lam)
d = np.diag(M).real
order = np.argsort(d)
print("lambda = (0,-1,-1,-1): lowest levels (E, colour pair, B-L, T3R, Q):")
for k in order[:6]:
    i10, i3 = divmod(k, 3)
    b = w10_bl[i10]; t = w3_t[i3]
    print("  %.4f  %s  b=%.3f t=%.1f Q=%.3f" % (d[k], L10[i10], b, t, t + b / 2))
