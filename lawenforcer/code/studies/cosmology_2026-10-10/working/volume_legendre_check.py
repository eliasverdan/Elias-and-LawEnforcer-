"""The volume density as the source of the lambda = -1/2 structures (follow-up of 10 Oct; NOT a frozen protocol).

Checks, numerically on random Lorentzian metrics and exactly where stated:
 1. The gradient map of vol(g) = |det g|^(1/2) is g -> gothic(g) = |det g|^(1/2) g^-1 (times 1/2).  Applied twice it
    gives |det g|^((n-4)/4) g: an involution exactly in n = 4, where det(gothic) = det(g).
 2. Its differential at eta is minus the trace reversal T h = h - (1/2) eta tr(eta^-1 h) (indices raised).
 3. T is an involution iff n = 4, and G_{-1/2}(h, T k) = G_0(h, k) iff n = 4.
 4. With the observer's time reflection tau (h_0i -> -h_0i), G_{-1/2}(h, tau T h) is the Frobenius norm: R = tau o T is
    a majorant (the record's E-series / Q1 statement), with stabiliser so(6) + so(4) (dimension 21) inside so(G).
 5. The linearised de Donder condition d_mu gothic^{mu nu} = 0 is the trace-reversed divergence (sign convention only).
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
DEPS = HERE.parents[3] / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

import numpy as np

rng = np.random.default_rng(20261010)


def lorentz_metric(n):
    A = rng.normal(size=(n, n)) + 2 * np.eye(n)
    eta = np.diag([-1.0] + [1.0] * (n - 1))
    return A.T @ eta @ A


def gothic(g):
    return np.sqrt(abs(np.linalg.det(g))) * np.linalg.inv(g)


def sym(n):
    X = rng.normal(size=(n, n))
    return (X + X.T) / 2


print('1. gothic(gothic(g)) = |det g|^((n-4)/4) g')
for n in (3, 4, 5, 6):
    g = lorentz_metric(n)
    gg = gothic(gothic(g))
    pred = abs(np.linalg.det(g)) ** ((n - 4) / 4) * g
    print('   n = %d : |gothic^2(g) - |det g|^((n-4)/4) g| = %.1e ; |gothic^2(g) - g| = %.2e ; det ratio %.4f'
          % (n, np.linalg.norm(gg - pred), np.linalg.norm(gg - g),
             np.linalg.det(gothic(g)) / np.linalg.det(g)))

print('2. differential of gothic at eta = - raise(T h)')
for n in (3, 4, 5):
    eta = np.diag([-1.0] + [1.0] * (n - 1))
    ei = np.linalg.inv(eta)
    h = sym(n)
    eps = 1e-6
    d = (gothic(eta + eps * h) - gothic(eta - eps * h)) / (2 * eps)
    Th = h - 0.5 * eta * np.trace(ei @ h)
    print('   n = %d : |d gothic(h) + eta^-1 (T h) eta^-1| = %.1e' % (n, np.linalg.norm(d + ei @ Th @ ei)))

print('3. T^2 = 1 and G_{-1/2}(h, Tk) = G_0(h, k) only in n = 4')
for n in (3, 4, 5):
    eta = np.diag([-1.0] + [1.0] * (n - 1))
    ei = np.linalg.inv(eta)
    T = lambda x: x - 0.5 * eta * np.trace(ei @ x)
    G = lambda x, y, lam: np.trace(ei @ x @ ei @ y) + lam * np.trace(ei @ x) * np.trace(ei @ y)
    h, k = sym(n), sym(n)
    print('   n = %d : |T T h - h| = %.2e ; G_{-1/2}(h,Tk) - G_0(h,k) = %+.2e'
          % (n, np.linalg.norm(T(T(h)) - h), G(h, T(k), -0.5) - G(h, k, 0.0)))

print('4. R = tau o T is a majorant in n = 4')
n = 4
eta = np.diag([-1.0, 1.0, 1.0, 1.0])
ei = np.linalg.inv(eta)
T = lambda x: x - 0.5 * eta * np.trace(ei @ x)


def tau(x):
    y = x.copy()
    y[0, 1:] *= -1
    y[1:, 0] *= -1
    return y


G = lambda x, y: np.trace(ei @ x @ ei @ y) - 0.5 * np.trace(ei @ x) * np.trace(ei @ y)
worst = 0.0
for _ in range(200):
    h = sym(4)
    worst = max(worst, abs(G(h, tau(T(h))) - np.sum(h * h)))
print('   max |G(h, tau T h) - Frobenius(h)| over 200 random h = %.1e' % worst)
# stabiliser of (G, R) in gl(Sym^2): build matrices in the Frobenius-orthonormal basis
basis = []
for i in range(4):
    for j in range(i, 4):
        E = np.zeros((4, 4))
        if i == j:
            E[i, i] = 1.0
        else:
            E[i, j] = E[j, i] = 2 ** -0.5
        basis.append(E)
coords = lambda M: np.array([np.trace(E @ M) for E in basis])
Gm = np.array([[G(a, b) for b in basis] for a in basis])
Rm = np.array([coords(tau(T(b))) for b in basis]).T
print('   R^2 = 1: %.1e ; G R symmetric positive definite: min eig %.3f'
      % (np.linalg.norm(Rm @ Rm - np.eye(10)), np.linalg.eigvalsh((Gm @ Rm + (Gm @ Rm).T) / 2).min()))
rows = []
N = 10
for a in range(N):
    for b in range(N):
        r1 = np.zeros(N * N)
        for c in range(N):
            r1[c * N + a] += Gm[c, b]
            r1[c * N + b] += Gm[a, c]
        rows.append(r1)
for a in range(N):
    for b in range(N):
        r2 = np.zeros(N * N)
        for c in range(N):
            r2[a * N + c] += Rm[c, b]
            r2[c * N + b] -= Rm[a, c]
        rows.append(r2)
s = np.linalg.svd(np.array(rows), compute_uv=False)
print('   dim {X in so(G) : [X, R] = 0} = %d  (so(6) + so(4) = 21)' % int((s < 1e-9).sum()))

print('5. linearised de Donder: gothic^{mu nu} = eta^{mu nu} - (h^{mu nu} - (1/2) eta^{mu nu} h) + O(h^2)')
h = 1e-6 * sym(4)
lin = gothic(eta + h) - (np.linalg.inv(eta) - ei @ T(h) @ ei)
print('   residual / |h|^2 = %.2f (second order only)' % (np.linalg.norm(lin) / np.linalg.norm(h) ** 2))
