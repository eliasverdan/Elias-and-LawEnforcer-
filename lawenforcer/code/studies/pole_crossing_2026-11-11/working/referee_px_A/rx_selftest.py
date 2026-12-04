"""Referee A self-test: the block-model beta functions of rx_lib against a brute-force one-loop functional.
16 pi^2 dV/dt = 1/2 tr (V'')^2 + sum_a gam_a phi_a . grad_a V  (+ sources), evaluated at random points with a
finite-difference-free analytic Hessian, and compared with the quartic rebuilt from the coupling derivatives."""
import numpy as np
import rx_lib as rx

rng = np.random.default_rng(1)


def V_of(model, c, phi_blocks):
    Lam, g = model.unpack(c)
    rho = np.array([p @ p for p in phi_blocks])
    v = 0.25 * rho @ Lam @ rho
    for a, p in enumerate(phi_blocks):
        v += 0.25 * g[a] * np.sum(p ** 4)
    return v


def hess(model, c, phi_blocks):
    Lam, g = model.unpack(c)
    n = [len(p) for p in phi_blocks]; off = np.concatenate([[0], np.cumsum(n)])
    rho = np.array([p @ p for p in phi_blocks])
    m = Lam @ rho
    H = np.zeros((off[-1], off[-1]))
    for a, pa in enumerate(phi_blocks):
        sa = slice(off[a], off[a + 1])
        H[sa, sa] += np.diag(m[a] + 3 * g[a] * pa ** 2)
        for b, pb in enumerate(phi_blocks):
            sb = slice(off[b], off[b + 1])
            H[sa, sb] += 2 * Lam[a, b] * np.outer(pa, pb)
    return H


def grad_dot(model, c, phi_blocks):
    """sum_a gam_a phi_a . grad_a V"""
    Lam, g = model.unpack(c)
    rho = np.array([p @ p for p in phi_blocks])
    out = 0.0
    for a, pa in enumerate(phi_blocks):
        ga = (Lam[a] @ rho) * pa + g[a] * pa ** 3
        out += model.gam[a] * (pa @ ga)
    return out


worst = 0.0
for trial in range(6):
    n = [5, 3, 4][: 2 + trial % 2]
    K = len(n)
    S = np.zeros((K, K))
    gam = rng.normal(size=K)
    model = rx.BlockModel(n, S, gam=gam, cubic=list(range(K)))
    c = rng.normal(size=model.dim)
    dc = model.rhs(0.0, c) * rx.K16
    for _ in range(20):
        phi = [rng.normal(size=k) for k in n]
        H = hess(model, c, phi)
        lhs = 0.5 * np.trace(H @ H) + grad_dot(model, c, phi)
        rhs = V_of(model, dc, phi)
        worst = max(worst, abs(lhs - rhs) / abs(lhs))
print(f'block beta functions against the brute-force functional: worst relative difference {worst:.2e}')
assert worst < 1e-12

# Hessian itself against finite differences (one case)
n = [4, 3]; model = rx.BlockModel(n, np.zeros((2, 2)), cubic=[0, 1]); c = rng.normal(size=model.dim)
phi = [rng.normal(size=k) for k in n]
x0 = np.concatenate(phi)
def Vx(x): return V_of(model, c, [x[:4], x[4:]])
h = 1e-4; Hfd = np.zeros((7, 7))
for i in range(7):
    for j in range(7):
        ei = np.zeros(7); ej = np.zeros(7); ei[i] = h; ej[j] = h
        Hfd[i, j] = (Vx(x0 + ei + ej) - Vx(x0 + ei - ej) - Vx(x0 - ei + ej) + Vx(x0 - ei - ej)) / (4 * h * h)
print(f'analytic Hessian against finite differences: {np.abs(Hfd - hess(model, c, phi)).max():.2e}')

# single block: 16 pi^2 dlam/dt = 2 (n + 8) lam^2
model = rx.BlockModel([128], [[0.0]])
print('single block n = 128: 16pi^2 beta / lam^2 =', model.rhs(0, np.array([1.0]))[0] * rx.K16, '(expected 272)')
# minV: perfect square with weights w: min on the block with the smallest weight
model = rx.BlockModel([60, 60, 8], np.zeros((3, 3)))
w = np.array([1, 1, 0.12]); c = model.pack(np.outer(w, w), np.zeros(3))
print('minV of the perfect square (1,1,0.12):', model.minV(c)[:2], '(expected 0.0144 on block 2)')
print('singlet part of cN:', model.singlet(model.cN()), '(expected 1)')
print('SELFTEST PASS')
