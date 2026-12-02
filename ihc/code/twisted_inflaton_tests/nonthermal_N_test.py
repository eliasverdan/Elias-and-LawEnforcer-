"""Can the twisted inflaton decay to right-handed neutrinos?  Non-thermal leptogenesis (paper 4, Section 8).

Part A, symmetry. The gauged reflection acts on the SM as CP (paper 4, Prop. 7). The inflaton Phi is twisted:
odd under it (paper 3, Prop. 2: f(Phi/sqrt F) R Rtilde is allowed because Phi and R Rtilde are both odd;
paper 4's c (Phi/sqrt F) G Gtilde for the same reason). N is an SM singlet. The two Lorentz-scalar N
bilinears, Nbar N and Nbar i gamma5 N, have opposite parity under any reflection (gamma5 anticommutes with
the reflection's gamma matrix); checked below with explicit Dirac matrices. Whichever is even gives the
reflection-invariant Majorana mass; the odd one couples to Phi. So
    L  >  -(y/2) Phi Nbar i gamma5 N        (Weyl weights: Phi -1, N -3/2 each: total -4, so Weyl
                                             invariant with y dimensionless, as Principle S requires)
is allowed, and Phi^2-type even couplings are suppressed by 1/sqrt F. At the vacuum Phi_v it gives N a
mass y Phi_v of the reflection-odd type (orthogonal in phase to any even mass, so no cancellation:
|M1|^2 = M_even^2 + (y Phi_v)^2 >= (y Phi_v)^2).

Part B, the coupling to the canonical inflaton. delta Phi = delta phi / sqrt K(Phi_v), K = 6 eta/(1 + 6 eta)
and Phi_v = M/sqrt(eta) (M = reduced Planck mass in the Einstein gauge). The coupling is
    g = y / sqrt(K) = (y Phi_v) sqrt(1 + 6 eta) / (sqrt 6 M)  <=  M1 / (sqrt 6 M_P)   (eta << 1),
independent of eta, saturated when N1's mass comes from Phi_v. Width (Majorana pair, pseudoscalar
coupling): Gamma_NN = g^2 m beta / (16 pi), beta = sqrt(1 - 4 M1^2/m^2). Compare the Higgs channel
Gamma_hh = (1 + 6 xi_H)^2 m^3 / (48 pi M_P^2): both are gravitational-strength, and
    BR(phi -> N1 N1) = Gamma_NN / (Gamma_NN + Gamma_hh) with Gamma_NN/Gamma_hh = M1^2 beta / (2 (1+6 xi_H)^2 m^2).

Part C, the asymmetry. For M1 >> T_rh the N1 from inflaton decay decay out of equilibrium with no washout
(inverse decays ~ exp(-M1/T)). Standard estimate (entropy release included):
    n_(B-L)/s = (3/2) BR eps T_rh / m,   eps <= eps_DI(M1) = 3 M1 m_atm / (16 pi v^2),
    observed: n_(B-L)/s = (79/28) n_B/s = (79/28) x 8.7e-11.
T_rh is recomputed with the extra channel. Inflaton decays while T > M1/10 are a fraction (10 T_rh/M1)^4 of
all decays and are neglected.
"""
import numpy as np

# --- Part A: bilinear parities under a reflection -------------------------------------------------
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]]); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1])
Z = np.zeros((2, 2))
g0 = np.block([[Z, s0], [s0, Z]])
gs = [np.block([[Z, s], [-s, Z]]) for s in (s1, s2, s3)]
g5 = 1j * g0 @ gs[0] @ gs[1] @ gs[2]
print("=== A. Parity of the two scalar bilinears under a reflection ===")
for name, Rg in [("spatial reflection x1 -> -x1 (gamma1)", gs[0]), ("time reflection (gamma0)", g0)]:
    # psi -> Rg psi (up to a phase), psibar -> psibar Rg^-1-type; bilinear psibar Gamma psi -> sign s with Rg^-1 Gamma Rg = s Gamma
    Rinv = np.linalg.inv(Rg)
    s_scal = np.allclose(Rinv @ np.eye(4) @ Rg, np.eye(4))
    s_ps = Rinv @ (1j * g5) @ Rg
    sign_ps = -1 if np.allclose(s_ps, -1j * g5) else (+1 if np.allclose(s_ps, 1j * g5) else 0)
    print("  %-40s Nbar N: +1 ; Nbar i g5 N relative sign: %+d" % (name, sign_ps))
print("  gamma5 anticommutes with every gamma^mu, so the two bilinears always have opposite reflection parity")
print("  (a phase convention for the reflection on N flips both together). One is even (the allowed mass),")
print("  the other odd: Phi (odd) couples to it. The coupling y Phi Nbar i g5 N is allowed.\n")

# --- Parts B and C --------------------------------------------------------------------------------
MP = 2.435e18; gstar = 106.75
m = 3.2e13                                   # inflaton mass (paper 3)
m_atm, v = 0.05e-9, 174.0
YBL_obs = 79 / 28 * 8.7e-11

def Gam_hh(xi): return (1 + 6 * xi) ** 2 * m ** 3 / (48 * np.pi * MP ** 2)
def Gam_NN(M1):
    b = np.sqrt(max(1 - 4 * M1 ** 2 / m ** 2, 0.0))
    g = M1 / (np.sqrt(6) * MP)
    return g ** 2 * m * b / (16 * np.pi)
def Trh(G): return (90 / (np.pi ** 2 * gstar)) ** 0.25 * np.sqrt(G * MP)
def eps_DI(M1): return 3 * M1 * m_atm / (16 * np.pi * v ** 2)

print("=== B/C. Non-thermal N1 from the inflaton, N1 mass from Phi_v (maximal coupling) ===")
print("  Check: Gamma_hh(xi_H = 0) = %.1f GeV (paper 3: 37 GeV)" % Gam_hh(0.0))
for xi in [-0.06, -0.15, 0.0, -0.3, -0.4, -0.5]:
    print("\n  xi_H = %+.2f" % xi)
    print("  %-10s %-10s %-10s %-10s %-10s %-12s" % ("M1 [GeV]", "BR", "T_rh", "M1/T_rh", "eps_DI", "Y_BL/obs"))
    need = None
    for M1 in np.logspace(10, np.log10(1.55e13), 14):
        Gn, Gh = Gam_NN(M1), Gam_hh(xi)
        BR = Gn / (Gn + Gh)
        T = Trh(Gn + Gh)
        e = min(eps_DI(M1), 1.0)
        Y = 1.5 * BR * e * T / m
        if need is None and Y >= YBL_obs and M1 / T > 20:
            need = M1
        print("  %-10.2e %-10.2e %-10.2e %-10.0f %-10.2e %-12.3g" % (M1, BR, T, M1 / T, e, Y / YBL_obs))
    print("  -> smallest M1 on this grid with enough asymmetry (at eps_DI): %s" % ("%.1e GeV" % need if need else "none"))

print("""
Reading.
 * The coupling is allowed: Phi is reflection-odd and couples to the odd N bilinear. Weyl invariance and
   Principle S allow it with a dimensionless y.
 * If N1's mass comes from Phi_v, the coupling to the inflaton is fixed by M1 (g = M1/sqrt6 M_P), and
   phi -> N1 N1 competes with the Higgs channel at gravitational strength: BR ~ M1^2/(2 (1+6 xi_H)^2 m^2).
 * The asymmetry grows as M1^3 (BR x eps). At the Davidson-Ibarra eps it reaches the observed value for
   M1 >~ 2-3e12 GeV, for every xi_H in the table, including the Higgs-stability values. Washout is
   negligible there (M1/T_rh ~ 1e3).
 * Conditions to check before relying on it: (i) hierarchical N (M2, M3 >> M1 ~ 3e12; the seesaw M3 ~ 6e14
   at the lower edge of the CP window gives a factor ~200); (ii) N1's mass then comes from the inflaton
   vacuum, so N1 is massless on the RP^4 saddle (Phi = 0 there): it counts as light in paper 4's Prop. 5,
   which changes l; (iii) the CP phase must be near its maximum (eps within a factor ~3 of eps_DI at M1 ~ 3e12,
   more room at larger M1).""")
