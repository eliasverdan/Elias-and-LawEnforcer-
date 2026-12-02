"""Thermal leptogenesis through reheating (follow-up to leptogenesis_feasibility.py).

Question. leptogenesis_feasibility.py starts the Boltzmann equations at T = T_rh, with zero or thermal
N1. During reheating the plasma is hotter: T rises to T_max >> T_rh soon after inflation and then falls
as a^(-3/8) while the inflaton is still decaying. N1 can be produced in that phase. This script follows
the whole history, so the "zero" and "thermal" rows of the earlier script are replaced by one answer.

Model (paper 3, Prop. 6). After inflation the inflaton oscillates (w = 0) and decays to Higgs pairs
through the Weyl vector, Gamma = 4 (1 + 6 xi_H)^2 m^3 / (192 pi M_P^2 (1 + 6 eta)):
  m = 3.2e13 GeV, Gamma = 37 GeV at xi_H = 0, H_end ~ 1.2e13 GeV (Gamma/H_end ~ 3e-12),
  T_rh = (90/pi^2 g*)^(1/4) sqrt(Gamma M_P) ~ 5e9 GeV, g* = 106.75.
  Other xi_H rescale Gamma by (1 + 6 xi_H)^2 (m and H_end fixed): xi_H = -0.06 (the Higgs-stability
  proposal) gives T_rh ~ 3e9, xi_H = -0.15 gives T_rh ~ 5e8, xi_H = 1 and 10 give 3.5e10 and 3e11.

Equations, with x = ln a (a = 1 at the end of inflation), comoving quantities
  F = rho_phi a^3, R = rho_rad a^4, N = n_N1 a^3, L = n_(B-L) a^3:
  dF/dx = -Gamma F / H,   dR/dx = Gamma F a / H,   H = sqrt((rho_phi + rho_rad) / 3 M_P^2),
  T from rho_rad = (pi^2/30) g* T^4,
  dN/dx = -(Gamma_D / H) (N - N_eq),            Gamma_D = Gamma_N K1(z)/K2(z),  z = M1/T,
  dL/dx = -(eps Gamma_D / H)(N - N_eq) - (Gamma_W / H) L,   Gamma_W = Gamma_N z^2 K1(z) / 4,
  n_N^eq = (3/8) z^2 K2(z) n_gamma(T) (the Buchmuller-Di Bari-Plumacher normalisation, 3/4 n_gamma when
  relativistic),  Gamma_N = K H_rad(T = M1)  (the usual decay parameter K).
  Decays and inverse decays only, as in the earlier script (Delta L = 1 scatterings, which help
  production at weak washout, are left out: conservative). The washout term reproduces
  W_ID = K z^3 K1 / 4 of Buchmuller-Di Bari-Plumacher.
  Final: eta_B = 7.04 x (28/79) x n_(B-L)/s once the inflaton has decayed and z >> 1.
CP asymmetry at its Davidson-Ibarra maximum, eps = (3/16 pi) M1 m_atm / v^2, as before.

Check A: with the inflaton already decayed (pure radiation from T_rh, zero N1) the code must reproduce
leptogenesis_feasibility.py's "zero" row.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import kn, zeta

MP = 2.435e18                 # reduced Planck mass, GeV
MPl = 1.221e19                # Planck mass, GeV
gs = 106.75
m_star, m_atm, v_ew = 1.08e-3, 0.05, 174.0
eta_obs = 6.1e-10
Gamma0, H_end = 37.0, 1.2e13

def eps_DI(M1):
    return 3 / (16 * np.pi) * M1 * (m_atm * 1e-9) / v_ew ** 2

def H_rad(T):
    return 1.66 * np.sqrt(gs) * T ** 2 / MPl

def T_of(rho_r):
    return (30 * max(rho_r, 0.0) / (np.pi ** 2 * gs)) ** 0.25

def n_gamma(T):
    return 2 * zeta(3) / np.pi ** 2 * T ** 3

def T_rh_of(Gamma):
    return (90 / (np.pi ** 2 * gs)) ** 0.25 * np.sqrt(Gamma * MP)

def k1k2(z):
    # K1/K2 and z^2 K1 without underflow for large z
    if z > 600:
        return 1.0 - 1.5 / z, 0.0
    return kn(1, z) / kn(2, z), z ** 2 * kn(1, z)

def run(M1, K, Gamma, start="reheating", x_extra=6.0):
    eps = eps_DI(M1)
    GN = K * H_rad(M1)
    if start == "reheating":
        F0, R0 = 3 * MP ** 2 * H_end ** 2, 0.0
        # end: inflaton gone (Gamma t >> 1) and z >> 1; radiation era after a_rh
        a_rh = (H_end / Gamma) ** (2 / 3)
    else:                                    # check A: pure radiation from T_rh
        F0, R0 = 0.0, (np.pi ** 2 / 30) * gs * T_rh_of(Gamma) ** 4
        a_rh = 1.0
    T_end = M1 / 60.0
    x_max = np.log(a_rh) + np.log(max(T_rh_of(Gamma), M1) / T_end) + x_extra

    def rhs(x, y):
        F, R, N, L = y
        a = np.exp(x)
        rho_phi, rho_r = max(F, 0.0) / a ** 3, max(R, 0.0) / a ** 4
        H = np.sqrt((rho_phi + rho_r) / (3 * MP ** 2))
        T = T_of(rho_r)
        dF = -Gamma * F / H
        dR = Gamma * F * a / H
        if T <= 0:
            return [dF, dR, 0.0, 0.0]
        z = M1 / T
        r12, z2k1 = k1k2(z)
        neq = 0.375 * z ** 2 * (kn(2, z) if z < 600 else 0.0) * n_gamma(T) * a ** 3
        GD = GN * r12
        GW = GN * z2k1 / 4
        dN = -GD / H * (N - neq)
        dL = -eps * GD / H * (N - neq) - GW / H * L
        return [dF, dR, dN, dL]

    # small seed so that T > 0 at x = 0 in the reheating case (rho_r grows from Gamma rho_phi / H)
    if start == "reheating":
        R0 = 0.4 * Gamma / H_end * F0 * 1e-3
    sol = solve_ivp(rhs, (0.0, x_max), [F0, R0, 0.0, 0.0], method='LSODA',
                    rtol=1e-7, atol=[1e-30 * F0 if F0 else 1e-30, 1e-30, 1e-40, 1e-50],
                    dense_output=False, max_step=0.05)
    F, R, N, L = sol.y[:, -1]
    a = np.exp(sol.t[-1])
    T = T_of(R / a ** 4)
    s = (2 * np.pi ** 2 / 45) * gs * T ** 3
    etaB = 7.04 * (28 / 79) * abs(L / a ** 3) / s
    # T_max along the path
    Ts = [T_of(sol.y[1, i] / np.exp(4 * sol.t[i])) for i in range(len(sol.t))]
    return etaB / eta_obs, max(Ts), F / a ** 3 / (R / a ** 4 + 1e-300)

Ks = np.logspace(np.log10(0.3), 2, 12)
Ms = np.logspace(8, 12, 17)

print("=== Check A: pure radiation from T_rh = 5e9 GeV, zero N1 (compare leptogenesis_feasibility.log) ===")
for M1 in [1e9, 1e10, 3e10]:
    best = max(run(M1, K, Gamma0, start="radiation")[0] for K in Ks)
    print("  M1 = %.0e GeV: max_K eta_B/eta_obs = %.2g" % (M1, best))
print("  (earlier script, zero N1: 1e9 -> 0.19, 1e10 -> 1.2, 3e10 -> 0.23. Point by point the ratio is 1.35 at\n"
      "   small M1: the earlier script converted N_BL to eta_B with 0.96e-2, which is the factor for eps*kappa\n"
      "   (N_BL = (3/4) eps kappa); for N_BL itself it is 1.28e-2. The rest at larger M1 is T_rh = 5.13e9 here\n"
      "   against 5e9 there, through exp(-M1/T_rh). The earlier margins are therefore low by about 4/3.)\n")

print("=== The full history: inflaton decay, T_max, then radiation ===")
cases = [("xi_H = -0.15", -0.15), ("xi_H = -0.06", -0.06), ("xi_H = 0    ", 0.0),
         ("xi_H = 1    ", 1.0), ("xi_H = 10   ", 10.0)]
summary = []
for label, xi in cases:
    G = Gamma0 * (1 + 6 * xi) ** 2
    Trh = T_rh_of(G)
    rows, ok, Tmax = [], [], None
    for M1 in Ms:
        vals = [run(M1, K, G) for K in Ks]
        best = max(v[0] for v in vals)
        Tmax = vals[0][1]
        rows.append(best)
        if best >= 1:
            ok.append(M1)
    rng = "M1 in [%.1e, %.1e] GeV" % (min(ok), max(ok)) if ok else "NO viable M1"
    peak = max(rows)
    summary.append((label, Trh, Tmax, rng, peak, Ms[int(np.argmax(rows))]))
    print("%s  Gamma = %.3g GeV  T_rh = %.2g GeV  T_max = %.2g GeV  -> %s; best %.2g at M1 = %.1e"
          % (label, G, Trh, Tmax, rng, peak, Ms[int(np.argmax(rows))]))
    print("   " + "  ".join("%.0e:%.2g" % (m, r) for m, r in zip(Ms[::2], rows[::2])))
print()
print("=== Summary (Davidson-Ibarra maximum CP asymmetry; >= 1 means enough baryons) ===")
for label, Trh, Tmax, rng, peak, Mpk in summary:
    print("  %s T_rh = %.1e, T_max = %.1e: %s (best margin %.2g)" % (label, Trh, Tmax, rng, peak))
