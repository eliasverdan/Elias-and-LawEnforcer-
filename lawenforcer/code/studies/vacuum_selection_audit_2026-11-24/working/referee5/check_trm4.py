"""Referee 5: independent brute-force checks of the Proposition's displayed statements.
(10,1,3) as three complex symmetric 4x4 matrices A_i (real basis of the SU(2)_R triplet).
SU(4) generators T_a (tr T_a T_b = 1/2) act as T A + A T^T; spin-1 generators (J_j H)_i = -i eps_{jik} A_k.
M^2_AB = 2 g_A g_B Re<delta_A H, delta_B H>, tr M_V^4 = sum_AB (M^2_AB)^2.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from itertools import product

rng = np.random.default_rng(20261125)

def su_gens(n):
    g = []
    for a in range(n):
        for b in range(a + 1, n):
            m = np.zeros((n, n), complex); m[a, b] = m[b, a] = 0.5; g.append(m)
            m = np.zeros((n, n), complex); m[a, b] = -0.5j; m[b, a] = 0.5j; g.append(m)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        g.append(np.diag(d).astype(complex) / np.sqrt(2 * k * (k + 1)))
    return g

T4 = su_gens(4)
for a, b in product(range(15), repeat=2):
    assert abs(np.trace(T4[a] @ T4[b]) - (0.5 if a == b else 0)) < 1e-12
eps = np.zeros((3, 3, 3))
eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1

def deltas(H, g4, gR):
    out = []
    for T in T4:
        out.append(g4 * np.array([T @ A + A @ T.T for A in H]))
    for j in range(3):
        out.append(gR * np.array([sum(-1j * eps[j, i, k] * H[k] for k in range(3)) for i in range(3)]))
    return out

def trM4(H, g4, gR):
    d = deltas(H, g4, gR)
    v = np.array([x.ravel() for x in d])
    M2 = 2 * np.real(v.conj() @ v.T)
    return np.sum(M2 ** 2), M2

def rand_H():
    H = rng.normal(size=(3, 4, 4)) + 1j * rng.normal(size=(3, 4, 4))
    H = H + H.transpose(0, 2, 1)
    return H / np.linalg.norm(H)

def sm_point():
    e = np.zeros(4); e[0] = 1
    c = np.array([1, 1j, 0]) / np.sqrt(2)
    return np.array([ci * np.outer(e, e) for ci in c])

def real_point():
    e = np.zeros(4); e[0] = 1
    c = np.array([1, 0, 0])
    return np.array([ci * np.outer(e, e) for ci in c]).astype(complex)

def invariants(H):
    G = np.array([[np.trace(H[i].conj().T @ H[k]) for k in range(3)] for i in range(3)])
    rho = sum(A @ A.conj().T for A in H)
    B = sum(np.kron(A, A) for A in H)
    return np.real(np.trace(G @ G.conj().T)), np.real(np.trace(rho @ rho)), np.linalg.norm(B) ** 2

print("== SM point value vs 15x^2+12xy+6y^2, and spectrum ==")
for g4, gR in [(1, 1), (1.06, 1), (1, 1.2), (1.2, 1), (0.568, 0.541), (1, 2.5)]:
    x, y = g4 ** 2, gR ** 2
    val, M2 = trM4(sm_point(), g4, gR)
    ev = np.sort(np.linalg.eigvalsh(M2))
    print(f"g4={g4} gR={gR}: trM4={val:.6f} closed={15*x*x+12*x*y+6*y*y:.6f}  nonzero eig={np.round(ev[ev>1e-9],4)}  (x={x:.4f}, y={y:.4f}, 3x+2y={3*x+2*y:.4f})")

print("== real-c point: excess over SM vs 2y(y-6x) ==")
for g4, gR in [(1, 1), (1, 2.5), (1, np.sqrt(6.5)), (1, 3)]:
    x, y = g4 ** 2, gR ** 2
    d = trM4(real_point(), g4, gR)[0] - trM4(sm_point(), g4, gR)[0]
    print(f"t={y/x:.3f}: excess={d:.6f}  2y(y-6x)={2*y*(y-6*x):.6f}")

print("== displayed inequality on random points (min slack; must be >= 0) ==")
for t in [0.05, 0.3, 0.906, 1.5, 3, 5.9, 6.0]:
    g4, gR = 1.0, np.sqrt(t); x = 1.0
    sm = trM4(sm_point(), g4, gR)[0]
    worst = 1e9
    for _ in range(400):
        H = rand_H()
        # mix in structured points to probe near-saturation
        if rng.random() < 0.5:
            e = rng.normal(size=4) + 1j * rng.normal(size=4)
            c = rng.normal(size=3) + 1j * rng.normal(size=3)
            H0 = np.array([ci * np.outer(e, e) for ci in c]); H0 /= np.linalg.norm(H0)
            H = H0 + rng.random() * 0.3 * H; H /= np.linalg.norm(H)
        u2, u4, u3 = invariants(H)
        rhs = 4 * x * x * ((1 - t + t * t / 2) * (1 - u2) + 2 * (1 - u4) + (t / 2) * (6 - t) * u3)
        worst = min(worst, sm - trM4(H, g4, gR)[0] - rhs)
    print(f"t={t}: min slack = {worst:.3e}")

print("== crude multistart maximisation (projected gradient ascent, numerical gradient-free: random local search) ==")
def local_max(g4, gR, H, iters=4000, step=0.3):
    best = trM4(H, g4, gR)[0]
    for i in range(iters):
        K = rand_H()
        Hn = H + step * K; Hn /= np.linalg.norm(Hn)
        v = trM4(Hn, g4, gR)[0]
        if v > best:
            best, H = v, Hn
        else:
            step = max(step * 0.999, 1e-3)
    return best
for t in [0.906, 5.5, 6.5]:
    g4, gR = 1.0, np.sqrt(t)
    sm = trM4(sm_point(), g4, gR)[0]
    vals = [local_max(g4, gR, rand_H()) for _ in range(4)]
    print(f"t={t}: SM={sm:.4f} real-c={trM4(real_point(), g4, gR)[0]:.4f} local-search maxima={np.round(vals,3)}")

print("== bidoublet maximum (g_L=g_R=g, unit norm) vs 3y^2 ==")
sig = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.array([[1, 0], [0, -1]], complex) / 2]
def trM4_bid(P, g):
    d = [g * (s @ P) for s in sig] + [-g * (P @ s) for s in sig]
    v = np.array([q.ravel() for q in d])
    M2 = 2 * np.real(v.conj() @ v.T)
    return np.sum(M2 ** 2)
g = 1.0
best = 0
for _ in range(20000):
    P = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); P /= np.linalg.norm(P)
    best = max(best, trM4_bid(P, g))
Pu = np.eye(2, dtype=complex) / np.sqrt(2)
P1 = np.array([[1, 0], [0, 0]], complex)
print(f"random-search max={best:.5f}; Phi~1: {trM4_bid(Pu, g):.5f}; Phi=diag(1,0): {trM4_bid(P1, g):.5f}; 3y^2={3*g**4}")
# closed form on diag(a,b): scan
grid = [(np.cos(th), np.sin(th) * np.exp(1j * ph)) for th in np.linspace(0, np.pi / 2, 91) for ph in np.linspace(0, np.pi, 19)]
print("max over diag(a,b):", max(trM4_bid(np.diag([a, b]), g) for a, b in grid))
