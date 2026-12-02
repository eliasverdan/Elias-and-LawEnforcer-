# E1/E2 estimates for the QG-as-EFT statement at the benchmark (11 Nov 2026).
# Pure arithmetic, standard library only, single thread. Every coefficient is stated; none is derived here.
# Inputs are read from the record by hand (sources in REPORT.txt); nothing is imported from the engine.
import math

P = print
pi = math.pi
L16 = 16 * pi**2

# ---- inputs (record) ----
Mbar = 2.435e18          # reduced Planck mass, GeV
MPl = 1.2209e19          # Planck mass, GeV
m_R = 4.518e13           # BRIEF l.15
Lam_b = 1.5e15           # BRIEF l.15
M_WR_A = 1.123 * m_R     # GL-HE report l.16
v_A = 1.33e14            # BRIEF l.15 ("about")
B_A = 0.0085             # BRIEF l.15 ("about")
# GL-JN2 K1 (UNREFEREED), GLJN2_REPORT l.62-66, l.126-127
v_K1 = 1.351819e14
M_WR_K1 = 5.170632e13
f_K1 = (2.9525e-10, 7.0566e-5, 0.403191)
M_K1 = (2.8202e4, 6.7404e9, 3.8515e13)
M_Delta_K1 = 3.7755e13
slope_Mh = 325.0         # GeV per unit lambda(m_R), DISPOSITIONS_GLJN l.45
dlam_dlnB = 0.0521       # DISPOSITIONS_GLJN l.46 (at C1)
K_port, = (0.045,)       # GL NOTE l.596 (K = lam_h/2 about 0.045)
tol_B1 = 2.9e-3          # DISPOSITIONS_B1T l.10 (W1 content, Lambda_b = 1e16; not the benchmark's content)
tol_B3 = (1.9e-5, 5.2e-5)  # DISPOSITIONS_B3 l.15, in Lambda_b^2
Mstar = (5.1e15, 6.5e15)   # proton-decay audit s.0 item 2
tau_SK = 2.4e34            # yr, e+ pi0 bound used in the audit (row 4.6)
g_U2 = 0.30                # g^2 at the PS scale (g about 0.54-0.57), ESTIMATE

P("=== 1. scale ratios ===")
for name, mu in [("m_R", m_R), ("M_WR(A)", M_WR_A), ("v(K1)", v_K1), ("Lambda_b", Lam_b), ("W6 1.74e15", 1.74e15),
                 ("W6 3.2e15", 3.2e15), ("M* low", Mstar[0]), ("M* high", Mstar[1]), ("1e16", 1e16)]:
    r = (mu / Mbar) ** 2
    P(f"{name:12s} mu={mu:.3e}  mu^2/Mbar^2={r:.3e}  /(16pi^2)={r / L16:.3e}  G_N mu^2 = mu^2/(8 pi Mbar^2)={r / (8 * pi):.3e}"
      f"  Mbar/mu={Mbar / mu:.1f}")

P("\n=== 2. field count of the benchmark (content B2 + Sigma) and species scales ===")
Ns = 60 + 60 + 8 + 120   # Delta_R, Delta_L (10,1,3)+(10bar,3,1) complex; Phi (1,2,2) complex; Sigma (15,2,2) complex
Nv = 15 + 3 + 3          # PS gauge fields
Nw = 48                  # Weyl fermions: 3 x 16
dof = Ns + 2 * Nv + 2 * Nw
P(f"real scalars {Ns}, vectors {Nv}, Weyl fermions {Nw}; helicity states {dof} (+2 graviton)")
for N, lab in [(dof, "all helicity states"), (Ns + Nv + Nw, "fields"), (144, "record low"), (412, "record high")]:
    P(f"N={N:4d} ({lab:20s}) Mbar/sqrt(N) = {Mbar / math.sqrt(N):.3e} = 10^{math.log10(Mbar / math.sqrt(N)):.2f}"
      f"   M_Pl/sqrt(N) = {MPl / math.sqrt(N):.3e}   ratio to Lambda_b: {Mbar / math.sqrt(N) / Lam_b:.0f}")
# Han-Willenbrock J=2 partial-wave bound (from memory, UNCHECKED): E^2 = 20/(G_N N), N = 2Ns/3 + Nw + 4Nv
N_HW = 2 * Ns / 3 + Nw + 4 * Nv
E_HW = MPl * math.sqrt(20 / N_HW)
P(f"Han-Willenbrock-type weight N = 2Ns/3 + Nw + 4Nv = {N_HW:.1f}; sqrt(20/(G N)) = {E_HW:.3e} GeV (unchecked formula)")
P(f"species needed for Mbar/sqrt(N) = Lambda_b: {(Mbar / Lam_b) ** 2:.3e}")
P(f"gravity loop factor with species at Lambda_b: N (Lam_b/Mbar)^2/(16pi^2), N={dof}: {dof * (Lam_b / Mbar) ** 2 / L16:.3e}")

P("\n=== 3. graviton-loop corrections (size = a * mu^2/(16 pi^2 Mbar^2); a stated, not derived) ===")
eps_b = (Lam_b / Mbar) ** 2 / L16
eps_R = (m_R / Mbar) ** 2 / L16
P(f"eps(Lambda_b) = {eps_b:.3e}; eps(m_R) = {eps_R:.3e}; integrated m_R..Lambda_b (int eps dln mu) = {0.5 * (eps_b - eps_R):.3e}")
P(f"Robinson-Wilczek form (UNCHECKED, contested): |a0| E^2/M_Pl^2 with a0 = 3/pi at Lambda_b: {3 / pi * (Lam_b / MPl) ** 2:.3e}")
for a in (1, 10):
    d = a * 0.5 * eps_b                     # shift of a dimensionless coupling of order one
    P(f" a={a:2d}: delta(coupling) <= {d:.2e}")
    P(f"        direct: dM_h = 325 * delta = {slope_Mh * d:.2e} GeV")
    amp = 4 * (2 * K_port / (4 * B_A))      # d lambda / dK through -4 K^2/(4B)
    P(f"        via the portal K (d lambda/dK = {amp:.1f}): dM_h = {slope_Mh * amp * d:.2e} GeV")
    P(f"        via B (d lambda/d ln B = {dlam_dlnB}; dB/B = a eps_b): dM_h = {slope_Mh * dlam_dlnB * a * eps_b:.2e} GeV")
    P(f"        vacuum scale: d ln v = delta/(4B) = {d / (4 * B_A):.2e}")
    P(f"        against B1's tolerance {tol_B1}: ratio {d / tol_B1:.2e} (gravity loops are shape-blind at leading order)")

P("\n=== 4. gravity-induced scalar masses, GR alone, cutoff Lambda_b ===")
for a in (1, 10, 100):
    x = a * eps_b
    P(f" a_m={a:3d}: dm^2/Lambda_b^2 = {x:.2e};  tolerance {tol_B3[0]:.1e}..{tol_B3[1]:.1e};  margin {tol_B3[0] / x:.1e}..{tol_B3[1] / x:.1e}")
P(f" a_m needed to reach the tolerance: {tol_B3[0] / eps_b:.2e} .. {tol_B3[1] / eps_b:.2e}")
P(f" point A arithmetic with the brief's rounded numbers: B v^2/Lambda_b^2 = {B_A * v_A ** 2 / Lam_b ** 2:.2e} (record range above; not reconciled)")
tol_abs = tol_B3[0] * Lam_b ** 2
P(f" tolerance in GeV: m <= {math.sqrt(tol_abs):.2e} .. {math.sqrt(tol_B3[1] * Lam_b ** 2):.2e}")
# states of mass M that couple only through gravity: dm^2 ~ M^6/((16pi^2)^2 Mbar^4) (two loops; form from memory, UNCHECKED)
M6 = (tol_abs * L16 ** 2 * Mbar ** 4) ** (1 / 6)
P(f" gravitationally coupled states of mass M: M^6/((16pi^2)^2 Mbar^4) < tolerance for M < {M6:.2e} GeV (unchecked form)")
# states of mass M with a direct coupling kappa: kappa M^2/(16pi^2)
for kap in (1.0, 1e-2):
    P(f" directly coupled states (kappa={kap}): kappa M^2/16pi^2 < tolerance for M < {math.sqrt(tol_abs * L16 / kap):.2e} GeV")
P(f" light-doublet mass from the same loop: sqrt(eps_b) Lambda_b = {math.sqrt(eps_b) * Lam_b:.2e} GeV (inside tuning (v), already declared)")

P("\n=== 5. Planck-suppressed operators ===")
r_v = (v_K1 / Mbar) ** 2
P(f"(v/Mbar)^2 = {r_v:.3e} (v = K1's {v_K1:.4e});  with |Delta|^2 = v^2/2: {r_v / 2:.3e};  (Lambda_b/Mbar)^2 = {(Lam_b / Mbar) ** 2:.3e}")
P(f"dimension-5 scalar term if it existed: v/Mbar = {v_K1 / Mbar:.3e} (absent: see REPORT E1.3)")
P(f"dimension-6 potential terms, relative to a quartic of order one: c * {r_v:.2e}; against B1's {tol_B1}: {r_v / tol_B1:.2e} c")
P(f"  at field values up to Lambda_b: c * {(Lam_b / Mbar) ** 2:.2e}; against B1: {(Lam_b / Mbar) ** 2 / tol_B1:.2e} c")
P(f"  M_h through the portal channel: {slope_Mh * 4 * (2 * K_port / (4 * B_A)) * r_v:.2e} c GeV; direct: {slope_Mh * r_v:.2e} c GeV")
b84 = 9.23e-4
P(f"  PQ-charged couplings: b84 = {b84:.2e}, window about 5 % of it = {0.05 * b84:.2e}; PQ-violating dimension-6 term: c * {r_v:.2e}"
  f" -> ratio {r_v / (0.05 * b84):.2e} c")
P("Majorana couplings (dimension-6 F F Delta* (Delta^dag Delta)/Mbar^2): delta f = c v^2/(2 Mbar^2)")
for i, (f, M) in enumerate(zip(f_K1, M_K1), 1):
    P(f"  f_{i} = {f:.4e} (M_{i} = {M:.3e} GeV): delta f/f = {r_v / 2 / f:.3e} c;  delta M = {r_v / 2 * v_K1 / math.sqrt(2):.2e} c GeV")
P(f"  Majorana mass below which a c = 1 operator is an order-one correction: {r_v / 2 * v_K1 / math.sqrt(2):.2e} GeV")
P("Dirac Yukawas (dimension-6): delta y = c v^2/(2 Mbar^2) = %.2e c; y_u(1e14 GeV) about 2.5e-6 (ESTIMATE) -> %.1e c" % (r_v / 2, r_v / 2 / 2.5e-6))
vew = 174.0
P(f"Weinberg operator: SM form v_ew^2/Mbar = {vew ** 2 / Mbar * 1e9:.2e} eV (forbidden above m_R by gauged B-L);")
P(f"  Pati-Salam form (dimension 6, F_L F_L Phi Phi Delta_R^*/M^2): v_ew^2 v_R/Mbar^2 = {vew ** 2 * v_K1 / Mbar ** 2 * 1e9:.2e} c eV;"
  f" with Lambda_b for Mbar: {vew ** 2 * v_K1 / Lam_b ** 2 * 1e9:.2e} c' eV  (run 1-2 called this dimension 7: wrong)")
P(f"  type-I scale for comparison: 0.05 eV")
P("Gauge kinetic terms: no dimension-5 term; dimension-6 (Delta^dag Delta) F F/Mbar^2:")
P(f"  delta(1/g^2)/(1/g^2) = c v^2/(2 Mbar^2) = {r_v / 2:.2e} c; delta(1/alpha_R) with 1/alpha_R about 43: {43 * r_v / 2:.2e} c")
P("Baryon number (dimension-6 F^4/M^2):")
for Ms in Mstar:
    ratio = (g_U2 * Mbar ** 2 / Ms ** 2) ** 2
    P(f"  M* = {Ms:.2e}: tau(Planck, c=1) = {tau_SK:.1e} * (g^2 Mbar^2/M*^2)^2 = {tau_SK * ratio:.2e} yr (g^2 = {g_U2})")
    P(f"     coefficient allowed at Lambda_b: c/Lambda_b^2 with c <= g^2 Lambda_b^2/M*^2 = {g_U2 * Lam_b ** 2 / Ms ** 2:.3f};"
      f" scale for c = 1: M*/g = {Ms / math.sqrt(g_U2):.2e} GeV = {Ms / math.sqrt(g_U2) / Lam_b:.1f} Lambda_b")

P("\n=== 6. the Lambda_b sector itself (not gravity) ===")
P(f"(v/Lambda_b)^2 = {(v_K1 / Lam_b) ** 2:.3e}; (M_WR/Lambda_b)^2 = {(M_WR_K1 / Lam_b) ** 2:.3e}; (m_R/Lambda_b)^2 = {(m_R / Lam_b) ** 2:.3e}")
P(f"ratio of Lambda_b-suppressed to Planck-suppressed dimension-6 terms: (Mbar/Lambda_b)^2 = {(Mbar / Lam_b) ** 2:.3e}")
P(f"against B1's {tol_B1}: {(v_K1 / Lam_b) ** 2 / tol_B1:.2f} c';  against the portal windows 1.5-2.3 %: {(v_K1 / Lam_b) ** 2 / 0.015:.2f}..{(v_K1 / Lam_b) ** 2 / 0.023:.2f} c'")
P(f"M_h through the portal channel: {slope_Mh * 4 * (2 * K_port / (4 * B_A)) * (v_K1 / Lam_b) ** 2:.1f} c' GeV (window 6 GeV wide)")

P("\n=== 8. how exactly parity must hold for m_R (one-loop SM slopes; ESTIMATE) ===")
# m_R is where 1/alpha_Y - (2/3)/alpha_3 = 1/alpha_2 (g_L = g_R, alpha_4 = alpha_3; non-GUT normalisation of Y).
bY, b3, b2 = 41 / 6, -7.0, -19 / 6
slope = (bY - (2 / 3) * b3 - b2) / (2 * pi)      # d/dln mu of [1/alpha_2 + (2/3)/alpha_3 - 1/alpha_Y]
gR = 0.540755                                    # W1_PROTOCOL l.13
inv_aR = 4 * pi / gR ** 2
P(f"slope = {slope:.3f} per e-fold; 1/alpha_R = {inv_aR:.2f}")
for x in (1e-2, 1e-3, r_v / 4):
    P(f" g_R/g_L - 1 = {x:.2e}: delta ln m_R = 2 x (1/alpha_R)/slope = {2 * x * inv_aR / slope:.2e}")
P(f" (the last row is the dimension-6 Planck term, delta g/g = c v^2/(4 Mbar^2))")
P(f" the same with a Lambda_b-suppressed term, delta g/g = c' v^2/(4 Lambda_b^2) = {(v_K1 / Lam_b) ** 2 / 4:.2e} c':"
  f" delta ln m_R = {2 * (v_K1 / Lam_b) ** 2 / 4 * inv_aR / slope:.2e} c'")

P("\n=== 7. scalon (Gildener-Weinberg m_s^2 = 8 B v^2, formula not read from the record) ===")
P(f"m_s = {math.sqrt(8 * B_A) * v_K1:.3e} GeV = {math.sqrt(8 * B_A) * v_K1 / M_WR_K1:.2f} M_WR")
