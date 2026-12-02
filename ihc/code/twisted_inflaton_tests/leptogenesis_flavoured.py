"""Flavoured thermal leptogenesis through reheating: can Higgs stability (xi_H <~ -0.06) and the baryon
asymmetry coexist?  (follow-up to leptogenesis_reheating.py)

Regime. For 1e9 GeV <~ T <~ 1e12 GeV the tau Yukawa is in equilibrium and the mu Yukawa is not: two
flavours, tau and a = (e + mu) combination (Abada et al. 2006; Nardi et al. 2006). The asymmetry is made at
T ~ M1 ~ 1e9-1e10 GeV, inside this regime. Production at T > 1e12 GeV (T_max ~ 2e12) is treated as
two-flavour too; whatever is made there is washed out or diluted anyway (leptogenesis_reheating.log).

Equations: as leptogenesis_reheating.py, with one asymmetry per flavour,
  dN_Delta_alpha/dx = -(eps_alpha Gamma_D/H)(N - N_eq) - P_alpha (Gamma_W/H) N_Delta_alpha,
  P_alpha = K_alpha/K (sum 1). The flavour-coupling matrix (A, C) is set to the identity (an O(1) effect).
  The final asymmetry is linear in eps_alpha: N_B-L = eps_tau c_tau + eps_a c_a, with c_alpha computed at
  unit eps_alpha.

CP asymmetries. Hierarchical N_j, light neutrinos hierarchical (m_max = m_atm = 0.05 eV, as cosmology's
Sigma m_nu bound allows). eps_bar(M1) = 3 M1 m_atm / (16 pi v^2) (Davidson-Ibarra).
  (A) "Projected": eps_alpha = P_alpha eps_bar (the unflavoured total split by branching ratio). Gains come
      only from weaker washout per flavour.
  (B) "Maximal": the bound of Abada, Davidson, Ibarra, Josse-Michaux, Losada and Riotto ("Flavour matters
      in leptogenesis", 2006, Eq. 23): |eps_alpha| <= eps_bar sqrt(P_alpha), with the total still within
      Davidson-Ibarra, |eps_tau + eps_a| <= eps_bar. The best case is a linear programme over this polytope.
      This is an upper bound on what flavour can do, not a typical value.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog
from scipy.special import kn, zeta

MP, MPl, gs = 2.435e18, 1.221e19, 106.75
m_atm, v_ew, eta_obs = 0.05, 174.0, 6.1e-10
Gamma0, H_end = 37.0, 1.2e13

def eps_bar(M1): return 3 / (16 * np.pi) * M1 * (m_atm * 1e-9) / v_ew ** 2
def H_rad(T): return 1.66 * np.sqrt(gs) * T ** 2 / MPl
def T_of(rho): return (30 * max(rho, 0.0) / (np.pi ** 2 * gs)) ** 0.25
def T_rh_of(G): return (90 / (np.pi ** 2 * gs)) ** 0.25 * np.sqrt(G * MP)
def n_gamma(T): return 2 * zeta(3) / np.pi ** 2 * T ** 3

def coeffs(M1, K, Ptau, Gamma):
    """eta_B / eta_obs per unit eps in each flavour (tau, a), full reheating history."""
    P = np.array([Ptau, 1 - Ptau])
    GN = K * H_rad(M1)
    F0 = 3 * MP ** 2 * H_end ** 2
    R0 = 0.4 * Gamma / H_end * F0 * 1e-3
    a_rh = (H_end / Gamma) ** (2 / 3)
    x_max = np.log(a_rh) + np.log(max(T_rh_of(Gamma), M1) / (M1 / 60.0)) + 6.0

    def rhs(x, y):
        F, R, N, L1, L2 = y
        a = np.exp(x)
        rho_phi, rho_r = max(F, 0.0) / a ** 3, max(R, 0.0) / a ** 4
        H = np.sqrt((rho_phi + rho_r) / (3 * MP ** 2))
        T = T_of(rho_r)
        dF, dR = -Gamma * F / H, Gamma * F * a / H
        z = M1 / T
        if z > 600:
            return [dF, dR, -GN / H * N, 0.0, 0.0]
        k1, k2 = kn(1, z), kn(2, z)
        neq = 0.375 * z ** 2 * k2 * n_gamma(T) * a ** 3
        GD, GW = GN * k1 / k2, GN * z ** 2 * k1 / 4
        src = -GD / H * (N - neq)
        return [dF, dR, -GD / H * (N - neq), src - P[0] * GW / H * L1, src - P[1] * GW / H * L2]

    sol = solve_ivp(rhs, (0.0, x_max), [F0, R0, 0.0, 0.0, 0.0], method='LSODA', rtol=1e-7,
                    atol=[1e-30 * F0, 1e-30, 1e-40, 1e-50, 1e-50], max_step=0.05)
    F, R, N, L1, L2 = sol.y[:, -1]
    a = np.exp(sol.t[-1])
    s = (2 * np.pi ** 2 / 45) * gs * T_of(R / a ** 4) ** 3
    conv = 7.04 * (28 / 79) / s / a ** 3 / eta_obs
    return np.array([L1, L2]) * conv            # signed, per unit eps_alpha

def best(c, Ptau, eb):
    """Max |c . eps| for (A) and (B)."""
    A = abs(eb * (Ptau * c[0] + (1 - Ptau) * c[1]))
    bt, ba = eb * np.sqrt(Ptau), eb * np.sqrt(1 - Ptau)
    vals = []
    for sgn in (1, -1):
        res = linprog(-sgn * c, A_ub=[[1, 1], [-1, -1]], b_ub=[eb, eb],
                      bounds=[(-bt, bt), (-ba, ba)], method='highs')
        vals.append(-res.fun)
    return A, max(vals)

Ks = np.logspace(np.log10(0.3), 2, 10)
Ms = np.logspace(np.log10(5e8), np.log10(3e10), 9)
Ptaus = [0.05, 0.1, 0.2, 0.35, 0.5]

print("=== Check: P_tau = 1 (one flavour) reproduces leptogenesis_reheating at xi_H = 0, M1 = 1e10, K = 3 ===")
c = coeffs(1e10, 3.0, 1.0 - 1e-12, Gamma0)
print("  eta_B/eta_obs = %.3f  (leptogenesis_reheating convergence check: 1.0075)\n" % abs(c[0] * eps_bar(1e10)))

for label, xi in [("xi_H = -0.06", -0.06), ("xi_H = -0.15", -0.15), ("xi_H = 0    ", 0.0)]:
    G = Gamma0 * (1 + 6 * xi) ** 2
    bestA = (0, None); bestB = (0, None)
    table = {}
    for M1 in Ms:
        eb = eps_bar(M1)
        mA = mB = 0.0
        for K in Ks:
            for Pt in Ptaus:
                cc = coeffs(M1, K, Pt, G)
                a_, b_ = best(cc, Pt, eb)
                if a_ > bestA[0]: bestA = (a_, (M1, K, Pt))
                if b_ > bestB[0]: bestB = (b_, (M1, K, Pt))
                mA, mB = max(mA, a_), max(mB, b_)
        table[M1] = (mA, mB)
    print("%s  T_rh = %.2g GeV" % (label, T_rh_of(G)))
    print("   M1 [GeV]   (A) projected   (B) maximal flavoured")
    for M1 in Ms:
        print("   %.1e    %6.2f          %6.2f" % (M1, *table[M1]))
    print("   best (A) %.2f at M1 = %.1e, K = %.2g, P_tau = %.2f" % (bestA[0], *bestA[1]))
    print("   best (B) %.2f at M1 = %.1e, K = %.2g, P_tau = %.2f" % (bestB[0], *bestB[1]))
    okB = [M1 for M1 in Ms if table[M1][1] >= 1]
    okA = [M1 for M1 in Ms if table[M1][0] >= 1]
    print("   viable M1: (A) %s; (B) %s\n" % (
        "[%.1e, %.1e]" % (min(okA), max(okA)) if okA else "none",
        "[%.1e, %.1e]" % (min(okB), max(okB)) if okB else "none"))
