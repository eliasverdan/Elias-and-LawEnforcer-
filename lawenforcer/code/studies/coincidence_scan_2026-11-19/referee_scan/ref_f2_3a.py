"""Referee check of REPORT_F2 s.3a: GW scalon with xi phi^2 R as inflaton (metric formalism, first-order slow roll).
Own code. Units Mbar = 1."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
MBAR = 2.435e18; AS = 2.10e-9


def model(B, v, xi):
    F = lambda p: 1 + xi * (p * p - v * v)
    V = lambda p: B * p ** 4 * (math.log(p * p / (v * v)) - 0.5) + B * v ** 4 / 2
    dV = lambda p: 4 * B * p ** 3 * (math.log(p * p / (v * v)) - 0.5) + 2 * B * p ** 3
    U = lambda p: V(p) / F(p) ** 2
    dU = lambda p: dV(p) / F(p) ** 2 - 2 * V(p) * 2 * xi * p / F(p) ** 3
    chip = lambda p: math.sqrt(F(p) + 6 * xi * xi * p * p) / F(p)
    w = lambda p: dU(p) / chip(p)                       # dU/dchi
    eps = lambda p: 0.5 * (w(p) / U(p)) ** 2
    def eta(p):
        h = p * 1e-5
        return (w(p + h) - w(p - h)) / (2 * h) / chip(p) / U(p)
    return U, eps, eta, chip, dU


def solve(B, v, xi, N):
    U, eps, eta, chip, dU = model(B, v, xi)
    # end of inflation: eps = 1, searched above the vacuum
    grid = np.exp(np.linspace(math.log(v * 1.5), math.log(50.0), 4000))
    e = np.array([eps(p) for p in grid])
    i = np.where((e[:-1] > 1) & (e[1:] <= 1))[0][-1]
    pe = brentq(lambda p: eps(p) - 1, grid[i], grid[i + 1])
    Nof = lambda p: quad(lambda q: U(q) * chip(q) ** 2 / dU(q), pe, p, limit=400)[0]
    ps = brentq(lambda p: Nof(p) - N, pe * 1.0001, 49.0)
    return ps, U(ps) / (24 * math.pi ** 2 * eps(ps)), 1 - 6 * eps(ps) + 2 * eta(ps), 16 * eps(ps), U(ps)


for tag, B, vG in [("C1", 8.1306e-3, 1.36337e14), ("X5", 8.0498e-3, 1.34565e14)]:
    v = vG / MBAR
    for N in (50, 55, 60):
        f = lambda lx: math.log(solve(B, v, math.exp(lx), N)[1] / AS)
        lx = brentq(f, math.log(1e3), math.log(1e6), xtol=1e-6)
        xi = math.exp(lx); ps, As, ns, r, Us = solve(B, v, xi, N)
        Lq = 4 * B * (math.log(ps * ps / (v * v)) - 0.5)
        plateau = math.sqrt(Lq / 3) / xi * MBAR
        ms = math.sqrt(8 * B) * vG
        print(f"{tag} N={N}: xi = {xi:.3e} = {xi*v:.2f} Mbar/v; n_s = {ns:.4f}; r = {r:.4f}; phi* = {ps*MBAR:.2e} GeV;"
              f" eff quartic {Lq:.2f}; plateau scale sqrt(lam/3)Mbar/xi = {plateau:.2e}; m_s/plateau = {ms/plateau:.2f}")
