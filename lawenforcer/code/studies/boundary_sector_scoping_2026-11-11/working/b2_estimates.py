# b2_estimates.py -- arithmetic for the boundary-sector scoping (11 Nov 2026), sections B2(a), B2(b), B3.
# Own code. Imports nothing from the record, reads no record file, does not load any engine. Pure python + math.
# Every input number is copied by hand from a record file; the source is in the comment beside it.
import math

L = 16 * math.pi ** 2
print("16 pi^2 = %.2f" % L)

# ---------------------------------------------------------------- inputs from the record
C = {"Delta": 2.04, "Sigma": 1.73, "Phi": 0.44}   # sum g^2 C2 per multiplet [R: b3 SCOPING_REPORT l.284]
n = 248                                            # real scalars [R: qg_eft REPORT l.305]
Lb = 1.5e15                                        # Lambda_b, GeV [R: GL NOTE l.552]
v = 1.33e14                                        # GW vev at A [R: qg_eft REPORT l.45]
MWR = 5.07e13                                      # at A [R: qg_eft REPORT l.43]
Bgw = 0.0085                                       # GW coefficient [R: GL NOTE l.458]
Mbar = 2.435e18
Nstates = 386
tolM = 2.9e-3      # B1T nearest face, metric M, content B2, lambda_N = 1 [R: DISPOSITIONS_B1T l.11-12]
tolEucl = 0.015    # the same face in the Euclidean / relative-potential measure [R: DISPOSITIONS_B1T l.102-103]
tolPhi4 = 0.073    # bidoublet quartic lowered [R: DISPOSITIONS_B1T l.36-38]
tolPortal = 0.04   # portal raised [R: GL NOTE l.921-922]
portalA = (0.015, 0.023)   # point A portal windows [R: GL NOTE l.583]
sAF_3GeV = 3.0 / 400.0     # dM_h/dsAF ~ -400 GeV per unit [R: GLHE_REPORT l.19]; 3 GeV half-window
m2tol = (1.9e-5, 5.2e-5)   # B3: m^2(m_R)/Lambda_b^2 over the window [R: DISPOSITIONS_B3 l.15]

print("\n=== S0  scales at point A")
print("Lambda_b/v = %.2f   (v/Lambda_b)^2 = %.2e   Lambda_b/M_WR = %.1f" % (Lb / v, (v / Lb) ** 2, Lb / MWR))
print("B v^2/Lambda_b^2 at A = %.2e ; 2 B v^2/Lambda_b^2 = %.2e" % (Bgw * v * v / Lb ** 2, 2 * Bgw * v * v / Lb ** 2))
print("species scale Mbar/sqrt(386) = %.3e ; ratio to Lambda_b = %.0f ; Mbar/Lambda_b = %.0f"
      % (Mbar / math.sqrt(Nstates), Mbar / math.sqrt(Nstates) / Lb, Mbar / Lb))

print("\n=== S1  the scalar sector at Lambda_b (O(n) point, V = (lam/4)(phi.phi)^2, 16pi^2 dlam/dt = 2(n+8) lam^2)")
for lam in (1.0, 0.62, 0.3):
    tpole = L / (2 * (n + 8) * lam)
    a0 = (n + 2) * lam / (16 * math.pi)
    print("lam = %.2f : one-loop pole %.3f e-fold above (factor %.2f) ; a0 = (n+2) lam/16pi = %.2f ; (n+8)lam/16pi^2 = %.2f"
          % (lam, tpole, math.exp(tpole), a0, (n + 8) * lam / L))
print("lam at which a0 = 1/2 : %.3f" % (8 * math.pi / (n + 2)))

print("\n=== S2  B2(a): shape fed by Pati-Salam gauge interactions")
print("one-loop: 16pi^2 dlam_XY/dt contains -6 (C_X + C_Y) lam_XY  (a rescaling of each multiplet)")
pairs = [("Delta", "Sigma"), ("Sigma", "Phi"), ("Delta", "Phi")]
for a, b in pairs:
    dself = 12 * (C[a] - C[b]) / L
    print("  self-quartic ratio %s^4/%s^4 drifts by %.3f per e-fold ; norm weights by %.3f per e-fold"
          % (a, b, dself, dself / 2))
print("  the rescaling-invariant portal ratios s_XY = lam_XY/sqrt(lam_XX lam_YY) do not move at this order")
for fac in (1.4, 1.5):
    k = math.log(fac)
    print("  over a scale ambiguity of a factor %.1f (%.2f e-fold, GL-C): Delta/Phi self ratio %.3f, Delta/Sigma %.3f"
          % (fac, k, 12 * (C["Delta"] - C["Phi"]) / L * k, 12 * (C["Delta"] - C["Sigma"]) / L * k))
print("strong regime, large n: integral of lam dt from lam_1 to lam_2 = 16pi^2/(2(n+8)) ln(lam_2/lam_1)")
for lam2 in (10.0, 30.0, 1e4):
    kap = math.log(lam2) / (2 * (n + 8)) * L   # effective e-folds weighted by lam
    print("  lam 1 -> %.0e : weight drift Delta/Phi (absolute, units of lam(Lb)=1) = %.3f ; Delta/Sigma = %.3f"
          % (lam2, 6 * (C["Delta"] - C["Phi"]) / (n + 8) * math.log(lam2),
             6 * (C["Delta"] - C["Sigma"]) / (n + 8) * math.log(lam2)))
print("non-rescaling parts (ESTIMATE, order of magnitude; coefficient of order one not computed):")
for k_, c_ in C.items():
    print("  %-6s g^2C/16pi^2 = %.4f ; 3 g^2C/16pi^2 = %.4f ; gauge box (4/3)(g^2C)^2/16pi^2 = %.4f per e-fold"
          % (k_, c_ / L, 3 * c_ / L, (4.0 / 3.0) * c_ ** 2 / L))
nr_lo, nr_hi = C["Phi"] / L, C["Delta"] / L
print("  range used: %.4f to %.4f" % (nr_lo, nr_hi))
print("ratios to the tolerances (non-rescaling part / tolerance):")
print("  ORDER, Euclidean measure 1.5 %%      : %.2f to %.2f" % (nr_lo / tolEucl, nr_hi / tolEucl))
print("  ORDER, portal +4 %%                  : %.2f to %.2f" % (nr_lo / tolPortal, nr_hi / tolPortal))
print("  ORDER, metric M 2.9e-3 (if the same variable; NOT established): %.2f to %.2f" % (nr_lo / tolM, nr_hi / tolM))
print("  point A portals 1.5-2.3 %%           : %.2f to %.2f" % (nr_lo / portalA[1], nr_hi / portalA[0]))
print("  point A sAF for +-3 GeV (%.4f)     : %.2f to %.2f" % (sAF_3GeV, nr_lo / sAF_3GeV, nr_hi / sAF_3GeV))
print("Yukawa boxes (non-rescaling): 8 y^4/16pi^2 with y = 0.5266 [R: GLHE_REPORT l.16]: %.4f per e-fold (abs.),"
      " %.4f relative to lam_Phi = 0.3" % (8 * 0.5266 ** 4 / L, 8 * 0.5266 ** 4 / L / 0.3))
print("dimension six from the sector: (v/Lb)^2 c' = %.4f c' ; NDA for a strong sector: c' >= 1" % ((v / Lb) ** 2))

print("\n=== S3  B2(b): masses")
for k_, c_ in C.items():
    nat = 3 * c_ / L
    print("  %-6s gauge-loop mass^2 with cutoff Lambda_b: 3 g^2C/16pi^2 = %.4f Lb^2 ; over tolerance: %.0f to %.0f"
          % (k_, nat, nat / m2tol[1], nat / m2tol[0]))
natN = (n + 2) / L
print("  norm mass, scalar loop: (n+2) lam/16pi^2 = %.2f lam Lb^2 ; tolerance/natural at lam=1: %.1e to %.1e"
      % (natN, m2tol[0] / natN, m2tol[1] / natN))
print("  Goldstone case: V = eps Lb^2 F^2 f(phi/F), F >= Lb/4pi  =>  lam <= 16pi^2 m^2/Lb^2")
for t in m2tol + (Bgw * v * v / Lb ** 2,):
    print("     m^2/Lb^2 = %.1e  ->  lam <= %.2e ; shortfall against lam_N = 1: %.0f ; against 0.62: %.0f"
          % (t, L * t, 1 / (L * t), 0.62 / (L * t)))
print("  conformal case: m^2(Lb)/Lb^2 ~ c (Lb/Luv)^(D2-4); need <= tolerance with c = 1")
for name, R in (("species scale", Mbar / math.sqrt(Nstates) / Lb), ("reduced Planck mass", Mbar / Lb)):
    for t in m2tol:
        need = math.log(1 / t) / math.log(R)
        print("     range %-20s R = %6.0f, tol %.1e: D2 - 4 >= %.2f (D2 >= %.2f)" % (name, R, t, need, 4 + need))
    for d in (1.3, 1.52, 2.0):
        print("        Yukawa suppression R^-(d-1) at d = %.2f: %.3g ; y_t(Luv) for 0.527 at Lb: %.3g"
              % (d, R ** (-(d - 1)), 0.5266 * R ** (d - 1)))
print("  RRTV 2008 fit f(d) = 2 + 0.7 x^0.5 + 2.1 x + 0.43 x^1.5, x = d-1 [L, FROM MEMORY, unchecked; superseded]:")
for d in (1.52, 2.0, 2.3):
    x = d - 1
    print("     d = %.2f : f = %.2f" % (d, 2 + 0.7 * x ** 0.5 + 2.1 * x + 0.43 * x ** 1.5))

print("\n=== S4  B3: Pati-Salam gauge couplings with a charged constituent sector above Lambda_b")
# one-loop b (d(1/alpha)/dln mu = -b/2pi), benchmark content: 3 x 16 Weyl, Delta_R, Delta_L, Phi, Sigma (complex)
b4 = -11.0 / 3 * 4 + 2.0 / 3 * (3 * 2 * 1.0) + 1.0 / 3 * (3 * 3 + 3 * 3 + 4 * 4)
bL = -11.0 / 3 * 2 + 2.0 / 3 * (3 * 4 * 0.5) + 1.0 / 3 * (2 * 10 + 0.5 * 2 + 0.5 * 2 * 15)
print("benchmark content: b_4 = %.2f, b_L = b_R = %.2f (own count, not the record's code)" % (b4, bL))
for g2 in (0.30, 0.326):
    ainv = 4 * math.pi / g2
    print(" g^2 = %.3f (1/alpha = %.1f):" % (g2, ainv))
    for N16 in (0, 13, 124):
        d4 = 2.0 / 3 * 2 * N16     # each 16-type Weyl set: T(SU4) = 2
        dL = 2.0 / 3 * 2 * N16     # T(SU2_L) = 2 for a 16 + 16bar pair counted as 2 N16 Weyl 16-type sets -> see note
        for nm, b in (("SU(4)", b4 + d4), ("SU(2)", bL + dL)):
            t = 2 * math.pi * ainv / b
            print("   %4d extra 16-type Weyl sets: %s b = %7.2f, one-loop pole %.2f e-folds above (factor %.3g)"
                  % (N16, nm, b, t, math.exp(min(t, 80))))
print(" largest b that keeps the pole above the species scale (ln 83 = %.2f): b <= %.0f at 1/alpha = 41.9"
      % (math.log(83), 2 * math.pi * 41.9 / math.log(83)))
print(" note: a 16-type set = (4,2,1) + (4bar,1,2): T_4 = 2, T_L = T_R = 2 per set; 124 sets = 1984 Weyl fermions"
      " [R: b1 SCOPING_REPORT l.299-301]")

print("\n=== S5  composites of one 16-type constituent")
print(" Sym^2(16) complex dimension %d = real %d ; benchmark scalars %d ; excess = two sextets, %d real"
      % (16 * 17 // 2, 16 * 17, n, 16 * 17 - n))
