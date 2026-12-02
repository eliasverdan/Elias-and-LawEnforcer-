"""r2_A1_density_scan.py -- referee check of A1 = Tr f(D_A^dag D_A) on the twisted arena (independent of twr_common.py).
(a) V from the full 128-dim operator in the referee's basis (r_common.py), D_A(xi) = slash(xi) (x) 1 + PS+ (x) D(H+)
    - PS- (x) D(H-), integrated with scipy quad (adaptive), against (b) the 16 x 16 reduction Q = [[H+, k], [k, -H-^dag]]
    evaluated with an exp-sinh rule (not the test's Gauss-Legendre map), and against RS lem:density at Delta = 0.
(c) The twist-field landscape at fixed ||H||^2 = M, including ||Delta||/||H|| far outside the test's box B = 1.
(d) A multi-start minimisation with NO box (numerical gradients, L-BFGS-B) for two (f, M).
V is normalised as in the report: V = int_0^inf k^3 dk sum_j [f(lam_j(k)) - f(k^2)]  (= sum_k [F(sigma_k^2) - F(0)] at
Delta = 0). Run: python r2_A1_density_scan.py > r2_A1_density_scan_output.txt
"""
import sys
import time
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from r_common import *

rng = np.random.default_rng(777002)

# ---------------- (a) 128-dim reference
ehat = np.array([0.3, -0.5, 0.2, 0.7]); ehat /= np.linalg.norm(ehat)


def V128(Hp, Hm, name):
    f = FCUT[name]
    Dp, Dm = np.kron(PS_p, DmajF(Hp)), -np.kron(PS_m, DmajF(Hm))

    def integrand(k):
        D = np.kron(slash(k * ehat), np.eye(NF)) + Dp + Dm
        lam = np.linalg.eigvalsh(D)
        return k ** 3 * (np.sum(f(lam ** 2)) - NT * f(k * k)) / 4.0

    pts = [0.5, 1, 2, 4, 8]
    v = 0.0
    edges = [0.0] + pts + [np.inf]
    for a_, b_ in zip(edges[:-1], edges[1:]):
        v += quad(integrand, a_, b_, limit=200, epsabs=1e-13, epsrel=1e-11)[0]
    return v


# ---------------- (b) reduced form with an exp-sinh rule
hh, TT = 0.05, 3.6
tt = np.arange(-TT, TT + 1e-12, hh)
KN = np.exp(0.5 * np.pi * np.sinh(tt)); KW = hh * 0.5 * np.pi * np.cosh(tt) * KN
sel = (KN > 1e-9) & (KN < 40)
KN, KW = KN[sel], KW[sel]
KW3 = KW * KN ** 3
E8 = np.eye(8)


def Vred(Hp, Hm, name):
    f = FCUT[name]
    n = len(KN)
    Q = np.zeros((n, 16, 16), complex)
    Q[:, :8, :8] = Hp
    Q[:, 8:, 8:] = -Hm.conj().T
    Q[:, :8, 8:] = KN[:, None, None] * E8
    Q[:, 8:, :8] = KN[:, None, None] * E8
    lam = np.linalg.eigvalsh(np.conj(np.transpose(Q, (0, 2, 1))) @ Q)
    return float(np.sum(KW3[:, None] * (f(lam) - f(KN[:, None] ** 2))))


def Vexact0(H, name):
    s = np.linalg.svd(H, compute_uv=False)
    return float(np.sum(Fbig(s ** 2, name) - Fbig(0.0, name)))


print('(a)/(b) 128-dim quad vs reduced exp-sinh vs closed form (Delta = 0):')
for name in ('exp', 'pow3'):
    for lab, H in [('D5', H_D5), ('cone spread', H_SP), ('S8', H_S8), ('E', H_E)]:
        Hs = np.sqrt(0.3) * H / np.linalg.norm(H)
        a1, b1, c1 = V128(Hs, Hs, name), Vred(Hs, Hs, name), Vexact0(Hs, name)
        print(f'  [{name}, M = 0.3, {lab:11s}] V128 = {a1:.12f}  Vred = {b1:.12f}  lem:density = {c1:.12f}')
for name in ('exp', 'pow3'):
    for trial in range(2):
        Xp = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); Xm = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
        Hp, Hm = 0.25 * comp(Xp), 0.25 * comp(Xm)
        a1, b1 = V128(Hp, Hm, name), Vred(Hp, Hm, name)
        print(f'  [{name}, arena point with Delta != 0 #{trial}] V128 = {a1:.12f}  Vred = {b1:.12f}  '
              f'(||Delta||/||H|| = {np.linalg.norm(Hp - Hm) / np.linalg.norm(Hp + Hm):.3f})')

# headline numbers (exp, M = 0.3 and pow3, M = 0.3 / 1e-2)
for name, M in [('exp', 0.3), ('exp', 1e-2), ('pow3', 0.3), ('pow3', 1e-2)]:
    s = np.sqrt(M)
    d5, sp = Vred(s * H_D5, s * H_D5, name), Vred(s * H_SP, s * H_SP, name)
    an = Fbig(M, name) - 4 * Fbig(M / 4, name) + 3 * Fbig(0.0, name)
    print(f'  V(D5) - V(cone spread) [{name}, M = {M:g}]: quadrature {d5 - sp:.6e}, closed form {an:.6e}')


# ---------------- (c) landscape outside the box
def arena_point(z):
    Xp = (z[0:8] + 1j * z[8:16]).reshape(4, 2); Xm = (z[16:24] + 1j * z[24:32]).reshape(4, 2)
    return comp(Xp), comp(Xm)


def scaled(Hp, Hm, M):
    H = (Hp + Hm) / 2
    c = np.sqrt(M) / np.linalg.norm(H)
    return c * Hp, c * Hm


print('(c) landscape: random arena points rescaled to ||H||^2 = M, ratios r = ||Delta||/||H|| up to ~100')
for name, M in [('exp', 0.3), ('pow3', 0.3), ('exp', 1e-2), ('pow3', 1e-2), ('exp', 3e-4)]:
    Vsp = Vred(np.sqrt(M) * H_SP, np.sqrt(M) * H_SP, name)
    worst, ratios = np.inf, []
    for i in range(240):
        z = rng.normal(size=32)
        if i % 3 == 1:          # near-cancelling pair: X- = i X+ (1 + small): large ratio
            z[16:32] = np.r_[-z[8:16], z[0:8]] + 0.05 * (i % 7 + 1) * rng.normal(size=16)
        if i % 3 == 2:          # nearly equal pair: small ratio
            z[16:32] = z[0:16] + 0.1 * (i % 5) * rng.normal(size=16)
        Hp, Hm = scaled(*arena_point(z), M)
        r = np.linalg.norm(Hp - Hm) / np.linalg.norm(Hp + Hm)
        dv = (Vred(Hp, Hm, name) - Vsp) / M ** 2
        ratios.append(r)
        worst = min(worst, dv)
    print(f'  [{name}, M = {M:g}] 240 points, r in [{min(ratios):.2e}, {max(ratios):.2e}]: min (V - V(cone spread, Delta=0))/M^2 = '
          f'{worst:.4e} (> 0 means no sampled point lies below the reported minimum)')
# rays in Delta at the cone spread point: X- = X+ e^{i theta}... keep H fixed by construction X+- = sqrt(1 +- eps) X_SP
for name, M in [('exp', 0.3), ('pow3', 0.3), ('exp', 1e-2)]:
    vals = []
    for eps in (0.0, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0):
        a_ = np.sqrt(1 + eps + 0j); b_ = np.sqrt(1 - eps + 0j)
        Hp, Hm = comp(a_ * X_SP), comp(b_ * X_SP)          # H = H_SP, Delta = eps H_SP exactly
        Hp, Hm = scaled(Hp, Hm, M)
        vals.append((eps, Vred(Hp, Hm, name)))
    v0 = vals[0][1]
    print(f'  [{name}, M = {M:g}] ray H = cone spread fixed, Delta = eps H: ' +
          ', '.join(f'eps={e_:g}: {(v - v0) / M ** 2:+.3e}' for e_, v in vals) + '  ((V - V(eps=0))/M^2)')
sys.stdout.flush()

# ---------------- (d) multi-start, no box
print('(d) multi-start L-BFGS-B, numerical gradient, NO twist box, 12 starts each')
for name, M in [('exp', 0.3), ('pow3', 1e-2)]:
    Vsp = Vred(np.sqrt(M) * H_SP, np.sqrt(M) * H_SP, name)
    Vd5 = Vred(np.sqrt(M) * H_D5, np.sqrt(M) * H_D5, name)

    def obj(z):
        Hp, Hm = arena_point(z)
        if np.linalg.norm(Hp + Hm) < 1e-12:
            return 1e6
        Hp, Hm = scaled(Hp, Hm, M)
        return (Vred(Hp, Hm, name) - Vsp) / M ** 2

    best = None
    t0 = time.time()
    rk1, rows = 0, []
    for i in range(12):
        z0 = np.random.default_rng(779000 + i).normal(size=32)
        o = minimize(obj, z0, method='L-BFGS-B', options={'maxiter': 4000, 'ftol': 1e-15, 'gtol': 1e-9, 'eps': 1e-7})
        Hp, Hm = scaled(*arena_point(o.x), M)
        H = (Hp + Hm) / 2
        s = np.linalg.svd(H, compute_uv=False)
        r = np.linalg.norm(Hp - Hm) / np.linalg.norm(Hp + Hm)
        rows.append((o.fun, r, s[1] / s[0], s[4] / s[0]))
        rk1 += int(s[1] / s[0] < 1e-3)
        if best is None or o.fun < best[0]:
            best = (o.fun, r, np.round(s / s[0], 4))
    print(f'  [{name}, M = {M:g}] best (V - V(cone spread))/M^2 = {best[0]:.3e}, ||Delta||/||H|| = {best[1]:.2e}, '
          f'Takagi/s1 = {best[2]}; starts ending rank one: {rk1}/12; worst end (V - V_sp)/M^2 = {max(r_[0] for r_ in rows):.3e}; '
          f'(V(D5) - V(cone spread))/M^2 = {(Vd5 - Vsp) / M ** 2:.4e}  [{time.time() - t0:.0f}s]')
    sys.stdout.flush()
