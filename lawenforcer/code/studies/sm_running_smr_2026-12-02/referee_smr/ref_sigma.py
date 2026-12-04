"""Referee SMR: the de Sitter spread of the light doublet (per real component) for m^2 = 12 xi H^2, xi ~ 0.155.
(1) exact Bunch-Davies super-Hubble variance int_0^eps dx/x P(x), P = (H^2/8pi) x^3 |H_nu^(1)(x)|^2, against the brief's
    light-field formula 3 H^4/(8 pi^2 m^2);
(2) the lag of the variance behind a falling H in the last e-folds (Fokker-Planck, d<phi^2>/dN = H^2/4pi^2 - (2/3)
    (m^2/H^2) <phi^2>, m^2/H^2 = 12 xi fixed), for simple H(n) profiles with H_* = 2 H_end;
(3) the Hubble-patch count and the 4-component tail: P(|h| > h_c) = e^-u (1 + u) for 4 real Gaussian components."""
import math
import numpy as np
from scipy.special import hankel1
from scipy.integrate import quad

PI = math.pi
out = []
for xi in (0.1407, 0.1549, 0.1639, 0.1650):
    m2 = 12 * xi
    nu = math.sqrt(2.25 - m2)
    P = lambda x: x ** 3 * abs(hankel1(nu, x)) ** 2 / (8 * PI)
    stoch = 3 / (8 * PI ** 2 * m2)
    row = [xi, nu, math.sqrt(stoch)]
    for eps in (1.0, 0.5, 0.3, 0.1):
        v = quad(lambda lx: P(math.exp(lx)), -60, math.log(eps), limit=400)[0]
        row.append(math.sqrt(v))
    out.append(row)
    print(f'xi {xi:.4f} nu {nu:.4f}: sigma/H stochastic {row[2]:.4f}; exact x<1 {row[3]:.4f} (ratio {row[3]/row[2]:.3f}, '
          f'u x {(row[2]/row[3])**2:.2f}); x<0.5 {row[4]:.4f} (u x {(row[2]/row[4])**2:.2f}); x<0.3 {row[5]:.4f} '
          f'(u x {(row[2]/row[5])**2:.2f}); x<0.1 {row[6]:.4f} (u x {(row[2]/row[6])**2:.1f})')

# (2) lag: n = e-folds before the end; variance at the end relative to equilibrium at H_end
a = (2 / 3) * 12 * 0.155
for nm, Hof in (('linear fall over last 1 e-fold', lambda n: 1 + min(n, 1.0)),
                ('linear fall over last 2 e-folds', lambda n: 1 + min(n, 2.0) / 2),
                ('linear fall over last 3 e-folds', lambda n: 1 + min(n, 3.0) / 3),
                ('Starobinsky-like H ~ (1 - e^-(n+n0)/c) (H_end/H_* = 0.5)', None)):
    if Hof is None:
        # H(n)/H_* = 1 - 0.5 exp(-n/1.2): H(0) = 0.5 H_*, 0.9 H_* at n ~ 1.9
        Hof = lambda n: 2 * (1 - 0.5 * math.exp(-n / 1.2))
    r = a * quad(lambda n: Hof(n) ** 2 * math.exp(-a * n), 0, 60)[0]
    print(f'lag, {nm}: variance / equilibrium(H_end) = {r:.2f}, sigma x {math.sqrt(r):.2f}, u / {r:.2f}')

# (3) tail with 4 components and the patch count
for N in (50, 56, 60):
    for u in (160, 170, 180):
        pass
for N in (52, 56, 60):
    # need e^-u (1+u) e^{3N} < 1
    u = 3 * N
    for _ in range(50):
        u = 3 * N + math.log(1 + u)
    print(f'N_* = {N}: u_req (4 components, e^(3N) patches) = {u:.1f} (protocol: 180)')
# N_* for this inflaton (Liddle-Leach; k = a0 H0), H_* = 0.35-0.42 m_R, H_end = H_*/2, matter-dominated reheating
MP = 2.435e18; MR = 4.518e13
for hs, TRH in ((0.35, 1.369e9), (0.42, 1.25e9), (0.35, 5.6e8), (0.35, 1.1e11)):
    Hs = hs * MR; He = Hs / 2
    V = 3 * MP ** 2 * Hs ** 2; rho_e = 3 * MP ** 2 * He ** 2; rho_r = PI ** 2 / 30 * 106.75 * TRH ** 4
    N = 67 + 0.25 * math.log(V * V / (MP ** 4 * rho_e)) + (1 / 12) * math.log(rho_r / rho_e) - (1 / 12) * math.log(106.75)
    print(f'H_* {hs} m_R, T_RH {TRH:.2e}: N_* (k = a0 H0) ~ {N:.1f}; 3N = {3*N:.0f}')
