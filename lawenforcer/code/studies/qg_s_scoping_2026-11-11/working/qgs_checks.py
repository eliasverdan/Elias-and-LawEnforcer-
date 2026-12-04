# qgs_checks.py -- sanity numbers for the QG-S scoping (11 Nov 2026).
# Own code. Imports nothing from the record and reads no record file. Inputs are typed in from the record's
# reports, with the source named beside each. Nothing here is a frozen or decisive number: ESTIMATES only.
# Run: python qgs_checks.py > qgs_checks_run2_output.txt   (run 1 had two badly formatted prints; single thread, about 1 s)
import math

pi = math.pi
L16 = 16 * pi**2
Mbar = 2.435e18          # reduced Planck mass, GeV

# ---------------------------------------------------------------------------------------------------------
# Benchmark numbers (record)
B = 8.1306e-3            # GW coefficient at C1 [reheating scoping REPORT.txt s.3.1]
v = 1.36337e14           # GW vev (complex norm), GeV, at C1 [same]
K = 0.019560             # portal at C1 [same, s.3.1 Q-b]
Lam_b = 1.5e15           # boundary scale of point A, GeV [GL NOTE s.6.5: X1 band setting]
lamN = 1.0               # norm coupling at Lam_b at point A [same]
n = 248                  # real scalar fields of B2 + Sigma [B3 scoping s.3.2]
MWR = v / 2.615          # [B3 scoping header: v = 2.6 M_WR, sqrt(2)/g_R = 2.615]
m_scalon = math.sqrt(8 * B) * v
M2N_C1, M3N_C1 = 5.778e10, 7.19e12      # heavy neutrinos N_2, N_3 at C1 [reheating REPORT s.3.0, s.3.1]
row_C1 = dict(m=1.1568e11, T=3.852e9, BR=2.1463e-3, Mp=5.778e10)
row_X5 = dict(m=1.2932e10, T=5.383e8, BR=2.163e-2, Mp=6.460e9)
c_H = 1.4051e-18         # H = c T^2, 1/GeV [reheating REPORT s.3.0]
H_GLI = 0.78 * math.sqrt(B) * v          # GL-I survival bound at xi = 1/6 [reheating REPORT s.3.1 Q-d]

print("S1 benchmark (C1 / point A)")
print("   v = %.4e  M_WR = %.3e  scalon = %.3e  B v^2 = %.3e GeV^2 (|m| = %.3e GeV)" % (
    v, MWR, m_scalon, B * v * v, math.sqrt(B) * v))
print("   Lambda_b/v = %.2f  Lambda_b^2/v^2 = %.1f  B v^2/Lambda_b^2 = %.2e" % (
    Lam_b / v, (Lam_b / v)**2, B * v * v / Lam_b**2))
t_pole = L16 / (2 * (n + 8) * lamN)
print("   one-loop pole of the norm coupling: %.3f e-fold above Lambda_b, i.e. %.2e GeV" % (
    t_pole, Lam_b * math.exp(t_pole)))
print("   GL-I bound on H during inflation (xi = 1/6): %.2e GeV" % H_GLI)

# ---------------------------------------------------------------------------------------------------------
# S2 tolerances on a common (norm) mass^2 at m_R  [B3 scoping s.3.1 and DISPOSITIONS_B3 S1, S2]
tol = {
    "vacuum global (B v^2)": B * v * v,
    "vacuum exists (2 B v^2)": 2 * B * v * v,
    "Higgs 3 GeV (0.069 B v^2)": 0.069 * B * v * v,
    "Higgs 1 GeV (0.023 B v^2)": 0.023 * B * v * v,
}
print("\nS2 tolerances on the norm mass^2 (GeV^2; in Lambda_b^2)")
for k_, t_ in tol.items():
    print("   %-28s %.3e   %.2e" % (k_, t_, t_ / Lam_b**2))

# ---------------------------------------------------------------------------------------------------------
# S3 G1: agravity eq. 61 (induced Mbar) and eq. 58 (fundamental), as the 20 Oct scoping used them
def dm2(f0, f2, xiP, xis, ell, induced=True):
    br = 5 * f2**4 + f0**4 * (1 + 6 * xiP) * ((1 + 6 * xis) if induced else 1.0)
    return xiP * ell * Mbar**2 / L16 * br

def fmax(tolv, xiP, xis, ell, induced=True):
    # f0 = f2 = f ; dm2 = C f^4
    C = dm2(1.0, 1.0, xiP, xis, ell, induced)
    return (tolv / abs(C))**0.25

# control: reproduce the 20 Oct table's corner entries (tolerance 5.0e-4 mu0^2, mu0 = 9.766e14)
tol20 = 5.0e-4 * 9.766e14**2
print("\nS3 control: 20 Oct table, (xi_Phi, ell) = (0.01, 1): fundamental f < %.2e (record 2.1e-2); "
      "(1, 10), xi_s = 10: f < %.2e (record 1.3e-3)" % (fmax(tol20, 0.01, 0, 1, False), fmax(tol20, 1, 10, 10)))
print("   control: portal bound tol/Mbar^2 = %.1e xi_s (record 8e-11 xi_s)" % (tol20 / Mbar**2))

print("\nS3 G1 at the benchmark: largest f = f0 = f2 and M2 = f Mbar/sqrt2 (GeV), induced Mbar")
print("   xi_Phi ell xi_s |  vacuum B v^2          |  Higgs 3 GeV")
f_pole = math.sqrt(2) * Lam_b * math.exp(t_pole) / Mbar
for xiP in (0.01, 0.1, 1.0):
    for ell in (1, 10):
        for xis in (0.1, 1, 10):
            a = fmax(tol["vacuum global (B v^2)"], xiP, xis, ell)
            b = fmax(tol["Higgs 3 GeV (0.069 B v^2)"], xiP, xis, ell)
            print("   %5.2f %3d %5.1f |  f < %.2e  M2 < %.2e |  f < %.2e  M2 < %.2e" % (
                xiP, ell, xis, a, a * Mbar / math.sqrt(2), b, b * Mbar / math.sqrt(2)))
print("   for comparison: M2 at the scalar pole needs f = %.2e; M2 = Lambda_b needs f = %.2e" % (
    f_pole, math.sqrt(2) * Lam_b / Mbar))
print("   conformal coupling of the PS scalars (xi_Phi = -1/6 in agravity's sign): only the 5 f2^4 term is left")
a = (tol["vacuum global (B v^2)"] / ((1 / 6) * 1 * Mbar**2 / L16 * 5))**0.25
print("      |dm2| < B v^2 at ell = 1: f2 < %.2e, M2 < %.2e" % (a, a * Mbar / math.sqrt(2)))

# threshold-only estimate, usable when M2 lies below the pole: dm2 ~ 20 xi M2^4/(16 pi^2 Mbar^2)
for M2 in (1.0e15, 1.5e15, 2.0e15):
    d = 20 * 1.0 * M2**4 / (L16 * Mbar**2)
    print("   threshold piece at M2 = %.1e, xi = 1: dm2 = %.2e GeV^2 = %.2e B v^2" % (M2, d, d / (B * v * v)))

# ---------------------------------------------------------------------------------------------------------
# S4 G2: portal lambda_{Phi s}: mass^2 = lambda <s>^2, <s>^2 = Mbar^2/xi_s
print("\nS4 G2 portal bound lambda_Phi-s < tol xi_s/Mbar^2:")
for k_, t_ in tol.items():
    print("   %-28s %.2e xi_s" % (k_, t_ / Mbar**2))

# ---------------------------------------------------------------------------------------------------------
# S5 dilaton double criticality with N_D Dirac fermions of Yukawa y (mass y s/sqrt2):
#   (4pi)^2 beta(lambda_S) = (xi_s^2/2)(5 f2^4 + f0^4 (1+6 xi_s)^2) - 2 N_D y^4  (+ lambda_S, portal terms, dropped)
#   control: N_D = 3 gives -6 y_t^4, the record's copy of agravity eq. (27).
print("\nS5 dilaton sector at f0 = f2 = f: Yukawa from beta(lambda_S) = 0, fermion mass, dilaton mass")
g4sq = 0.30   # SU(4) coupling squared near 1e15 GeV: ASSUMED round value, not read from the record
print("   xi_s  N_D |  y/f     M_psi/M2 |  b/y^4      m_s/(f^2 Mbar)  light mode/(f^2 Mbar)")
for xis in (0.1, 1.0, 10.0):
    for ND in (4, 16):       # (4,1,1) Dirac: 4 ; vector-like 16 + 16bar: 16
        y4_over_f4 = xis**2 * (5 + (1 + 6 * xis)**2) / (4 * ND)
        y_over_f = y4_over_f4**0.25
        Mpsi_over_M2 = y_over_f / math.sqrt(xis)            # (y Mbar/sqrt(2 xi_s)) / (f Mbar/sqrt 2)
        # b = d beta(lambda_S)/dln mu at the vev, leading term -8 N_D y^3 beta_y/(4pi)^4, beta_y ~ -6 C2(4) g4^2 y
        b_over_y4 = 8 * ND * 6 * (15 / 8) * g4sq / L16**2
        ms_over = 0.5 / math.sqrt(xis) * math.sqrt(b_over_y4) * math.sqrt(y4_over_f4)   # m_s = <s> sqrt(b)/2
        light_over = ms_over / math.sqrt(1 + 6 * xis)       # eq. 47, m_s << m_chi
        print("   %4.1f %3d |  %.3f   %.3f     |  %.2e   %.3e       %.3e" % (
            xis, ND, y_over_f, Mpsi_over_M2, b_over_y4, ms_over, light_over))
print("   e.g. xi_s = 1, N_D = 4: light mode at f = 1e-4, 1e-3, 3e-3:",
      ", ".join("%.1e GeV" % (0.5 * math.sqrt(8 * 4 * 6 * (15 / 8) * g4sq / L16**2) *
                               math.sqrt(54 / 16.0) * f * f * Mbar / math.sqrt(7)) for f in (1e-4, 1e-3, 3e-3)))

# ---------------------------------------------------------------------------------------------------------
# S6 G6: the dilaton (or scalaron) as GL-NT's reheating field. Coupling to the trace: scale F >= sqrt6 Mbar.
#   Gamma(N_i N_i) = (M_i/F)^2 m beta^3/(16 pi)        (Majorana; same form as the scalon's width in the record)
#   Gamma(real scalar pair) = (1+6 xi)^2 m^3/(32 pi F^2) each   (xi in agravity's sign; minimal = 0, conformal = -1/6)
#   Gamma(gauge, anomaly) ~ sum (b alpha/4pi)^2 N m^3/(8 pi F^2)  -> 9.6e-5 m^3/F^2 for the SM (ESTIMATE)
#   Requirement, read off the stored rows: BR x T_RH/m_phi >= k, and T_RH <= M_p/z with z >= 10.
print("\nS6 G6 dilaton as the reheating field (requirement k from the stored rows)")
for name, row in (("C1", row_C1), ("X5", row_X5)):
    k = row["BR"] * row["T"] / row["m"]
    Mp = row["Mp"]
    best = (0, None)
    for xis in (0.1, 1.0, 10.0, 1e6):
        F = Mbar * math.sqrt((1 + 6 * xis) / xis)
        for xiH in (-1 / 6, 0.0):
            for i in range(1, 4000):
                m = 2 * Mp * (1 + 0.002 * i)**2
                if m > 1e14:
                    break
                beta2 = 1 - (2 * Mp / m)**2
                GN = (Mp / F)**2 * m * beta2**1.5 / (16 * pi)
                Gs = 4 * (1 + 6 * xiH)**2 * m**3 / (32 * pi * F**2)
                Gg = 9.6e-5 * m**3 / F**2
                Gt = GN + Gs + Gg
                T = math.sqrt(Gt / c_H)
                val = (GN / Gt) * T / m / k
                if val > best[0]:
                    best = (val, (xis, xiH, m, T, GN / Gt, Gt))
    xis, xiH, m, T, BR, Gt = best[1]
    print("   %s: k = %.2e ; best (BR T_RH/m)/k = %.3e at xi_s = %g, xi_H = %.3f, m = %.2e GeV, T_RH = %.2e GeV,"
          " BR = %.3f, Gamma = %.2e GeV" % (name, k, best[0], xis, xiH, m, T, BR, Gt))
    print("       short by a factor %.0f; and T_RH there is M_p/%.0f" % (1 / best[0], Mp / T))
# what coupling scale F would be needed at C1's row
F_need = math.sqrt((row_C1["Mp"])**2 * row_C1["m"] * (1 - (2 * row_C1["Mp"] / row_C1["m"])**2)**1.5 /
                   (16 * pi * row_C1["BR"] * c_H * row_C1["T"]**2))
print("   C1 row needs a coupling scale F = %.2e GeV = %.1e Mbar, i.e. M_p/F = %.2e (the dilaton has F >= %.2f Mbar)" % (
    F_need, F_need / Mbar, row_C1["Mp"] / F_need, math.sqrt(6)))

# ---------------------------------------------------------------------------------------------------------
# S7 dilaton as a modulus: dilution of an asymmetry made at T_RH if the dilaton is displaced by dsig
print("\nS7 dilaton oscillations: dilution D = (dsig^2/6 Mbar^2)(T_RH/T_dec), ESTIMATE")
for m in (1e9, 1e10, 1e11):
    F = math.sqrt(6) * Mbar
    G = 9.6e-5 * m**3 / F**2 + 4 * m**3 / (32 * pi * F**2) * 0.0     # conformal Higgs: anomaly channel only
    Tdec = math.sqrt(G / c_H)
    D1 = (1 / 6.0) * row_C1["T"] / Tdec
    print("   m = %.0e: Gamma = %.1e GeV, T_dec = %.1e GeV, D = %.1e (dsig/Mbar)^2 ; D < 457 needs dsig < %.3f Mbar;"
          " D < 1 needs dsig < %.1e Mbar" % (m, G, Tdec, D1, math.sqrt(457 / D1), math.sqrt(1 / D1)))

# ---------------------------------------------------------------------------------------------------------
# S8 inflation inside the scale-free sector against the GL-I bound
As = 2.1e-9
print("\nS8 H_inf = pi Mbar sqrt(A_s r/2) against the GL-I bound %.2e GeV (xi = 1/6):" % H_GLI)
for r in (0.13, 0.036, 0.003):
    H = pi * Mbar * math.sqrt(As * r / 2)
    print("   r = %.3f: H = %.2e GeV = %.1f x bound" % (r, H, H / H_GLI))
print("   bound met for r < %.1e" % (2 * (H_GLI / (pi * Mbar))**2 / As))

# ---------------------------------------------------------------------------------------------------------
# S9 charges of the K2-admissible dilaton fermions: Q = T3L + T3R + (B-L)/2
print("\nS9 electric charges")
print("   (4,1,1): colour triplet Q = %+.4f, colour singlet Q = %+.4f  -> half-integer hadrons and leptons" % (
    (1 / 3) / 2, (-1) / 2))
print("   (4,2,1): triplet Q = %+.4f, %+.4f ; singlet Q = %+.1f, %+.1f  -> a mirror family, integer charges" % (
    0.5 + 1 / 6, -0.5 + 1 / 6, 0.5 - 0.5, -0.5 - 0.5))

# ---------------------------------------------------------------------------------------------------------
# S10 R6 drift and the spin-0/spin-2 ratio
print("\nS10 R6: drift of ln(f0^2/f2^2) per e-fold = (0.18-0.27) f^2: at f = 1e-3: %.1e to %.1e ; "
      "M0/M2 = sqrt(1+6 xi_s) = %.2f, %.2f, %.2f at xi_s = 0.1, 1, 10" % (
          0.18e-6, 0.27e-6, math.sqrt(1.6), math.sqrt(7), math.sqrt(61)))

# S11 a Spin(7,7)-covariant Yang-Mills coefficient would set f2 ~ g
print("S11 f2 = g ~ 0.55 against G1's f < 1e-3: ratio %.0f" % (0.55 / 1e-3))
