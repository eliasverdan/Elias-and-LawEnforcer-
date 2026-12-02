"""Can the framework make the baryon asymmetry? (feasibility for omega_b)

Ingredients from the framework:
  - reheating temperature T_rh ~ 5e9 GeV (paper 3, xi_H = 0); 3e10 (xi_H = 1), 3e11 (xi_H = 10)
  - CP violation is spontaneous (paper 4), from a CP-odd sigma with v_CP in [5e14, 2e16] GeV
    (fermions_rp4/tests/cp_walls_test.py), already broken during inflation, so CP phases
    are present at reheating.
  - right-handed neutrinos are allowed, not required (paper 4); Principle S forbids bare
    Majorana masses, so M_N = y_N * (a Weyl-weight -1 vev): sigma, or Phi_v, or M.

Method: hierarchical thermal leptogenesis from N1 decays, standard Boltzmann equations
(Buchmuller, Di Bari, Plumacher 2005 normalisation):
  z = M1/T,  D = K z K1/K2,  W_ID = K z^3 K1 / 4,  N_eq = (3/8) z^2 K2  (N_eq -> 3/4),
  dN_N/dz = -D (N_N - N_eq),   dN_BL/dz = -eps D (N_N - N_eq) - W_ID N_BL,
  eta_B = 0.96e-2 N_BL;  observed eta_B = 6.1e-10.
CP asymmetry at its Davidson-Ibarra maximum, eps = (3/16 pi) M1 m_atm / v^2.
Start at T = T_rh (conservative: ignores production at T up to T_max during reheating,
which entropy release partly dilutes), with zero or thermal initial N1.
K = m~1 / m*, m* = 1.08e-3 eV, scanned from 0.3 to 100.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import kn

m_star, m_atm, v_ew = 1.08e-3, 0.05, 174.0          # eV, eV, GeV
eta_obs = 6.1e-10

def eps_DI(M1):
    return 3 / (16 * np.pi) * M1 * (m_atm * 1e-9) / v_ew ** 2

def N_eq(z):
    return 0.375 * z ** 2 * kn(2, z)

def run(M1, K, T_start, thermal_init):
    zi = M1 / T_start
    eps = eps_DI(M1)
    def rhs(z, y):
        NN, NBL = y
        k1, k2 = kn(1, z), kn(2, z)
        D = K * z * k1 / k2
        W = 0.25 * K * z ** 3 * k1
        neq = 0.375 * z ** 2 * k2
        return [-D * (NN - neq), -eps * D * (NN - neq) - W * NBL]
    y0 = [N_eq(zi) if thermal_init else 0.0, 0.0]
    sol = solve_ivp(rhs, (zi, max(60.0, 3 * zi)), y0, method='Radau', rtol=1e-8, atol=1e-14)
    return abs(0.96e-2 * sol.y[1, -1])

Ks = np.logspace(np.log10(0.3), 2, 18)
Ms = np.logspace(8, 12, 33)
print("Max over K of eta_B/eta_obs at the Davidson-Ibarra eps (>= 1 means enough asymmetry)\n")
summary = {}
for label, Trh in [("xi_H = 0 ", 5e9), ("xi_H = 1 ", 3e10), ("xi_H = 10", 3e11)]:
    for init in [False, True]:
        ok = []
        row = []
        for M1 in Ms:
            best = max(run(M1, K, Trh, init) for K in Ks) / eta_obs
            row.append(best)
            if best >= 1: ok.append(M1)
        tag = "%s T_rh=%.0e, N1(z_i) %s" % (label, Trh, "thermal" if init else "zero   ")
        rng = "M1 in [%.1e, %.1e] GeV" % (min(ok), max(ok)) if ok else "NO viable M1"
        summary[tag] = rng
        print("%-42s -> %s" % (tag, rng))
        print("   " + "  ".join("%.0e:%.2g" % (m, r) for m, r in zip(Ms[::4], row[::4])))
print()

print("=== Link to the CP-breaking window (Majorana masses from sigma, M_N = y v_CP) ===")
for M1 in [2e9, 5e9]:
    for v in [5e14, 2e16]:
        print("  M1 = %.0e GeV with v_CP = %.0e GeV needs y_1 = %.1e" % (M1, v, M1 / v))
print("  For comparison the electron Yukawa is 2.9e-6.")
for yD in [0.5, 1.0]:
    M3 = yD ** 2 * v_ew ** 2 / (m_atm * 1e-9)
    print("  seesaw: m_atm = 0.05 eV with Dirac Yukawa %.1f needs M3 = %.1e GeV" % (yD, M3))
print("  -> with an O(1) Dirac Yukawa the heaviest N sits at the lower edge of the v_CP window.")
