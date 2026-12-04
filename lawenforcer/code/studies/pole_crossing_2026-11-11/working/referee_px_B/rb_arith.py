# Referee B, Test PX draft: arithmetic only. No engine is imported. 11 Nov 2026.
# Every input below is copied from a record file or from the draft; the source is named beside it.
import math

mR = 4.518e13                      # W1_PROTOCOL.txt l.12
MBAR, MPL = 2.435e18, 1.2209e19    # glw_lib.py l.38; RESULTS_2026-09-25_T4 l.89

print("1. e-folds and band (draft s.8)")
print("   ln(MBAR/mR) = %.3f   ln(MPL/mR) = %.3f   ln(MPL/MBAR) = %.3f" %
      (math.log(MBAR/mR), math.log(MPL/mR), math.log(MPL/MBAR)))
print("   band width ln(1.7/0.6) = %.4f ; share of 10.9 e-folds = %.3f" %
      (math.log(1.7/0.6), math.log(1.7/0.6)/math.log(MBAR/mR)))
print("   band plus the k_tr freedom: (%.3f + %.3f)/%.3f = %.3f" %
      (math.log(1.7/0.6), math.log(MPL/MBAR), math.log(MBAR/mR),
       (math.log(1.7/0.6)+math.log(MPL/MBAR))/math.log(MBAR/mR)))

print("2. Coleman-Weinberg minimum k_tr e^(-1/4) (X23; QGB NOTE l.89-90)")
for k in (MPL, MBAR):
    print("   k_tr = %.4e -> %.3e GeV" % (k, k*math.exp(-0.25)))

print("3. Shaposhnikov-Wetterich transition scale, k_tr = M_P/sqrt(2 xi_0), xi_0 = 0.024 (their Eq. 2; M_P reduced)")
print("   2.4e18/sqrt(0.048) = %.3e GeV ; 2.435e18/sqrt(0.048) = %.3e GeV" %
      (2.4e18/math.sqrt(0.048), MBAR/math.sqrt(0.048)))
print("   T4 band sqrt(g*) M_Pl, g* in [0.3, 1.5]: %.3e to %.3e GeV" %
      (math.sqrt(0.3)*MPL, math.sqrt(1.5)*MPL))

print("4. W1 Class A read-out (w1_classA_readout_run1_output.txt l.11-37): Phi_diag/D5 and its square root")
rows = [(-3.171,-0.051),(-3.149,-0.050),(-3.980,-0.059),(-5.730,-0.079),(-10.008,-0.139),
        (-12.348,-0.162),(-38.419,-0.468),(-73.024,-0.857),(-3.271,-0.043),(-10.476,-0.116)]
for d5, ph in rows:
    r = ph/d5
    print("   V(D5) %8.3f  Phi_diag %7.3f  ratio %.4f  weight u_Phi = sqrt(ratio) = %.3f" % (d5, ph, r, math.sqrt(r)))
print("   B1T family: lambda_P/lambda_N = ratio. Record points at s = 1: 0.1 D5 first; 0.03 NOT D5 (bidoublet);")
print("   GL-W candidate 1: every point with lambda_P <= 0.01 fails ORDER (bidoublet first).")

print("5. Point A's norms (boundary_sector REPORT l.204-206; GLHR_PROTOCOL l.11, l.48-50; GLSQ_PROTOCOL l.9)")
lA, lF, lS = 1.0, 0.3, 0.9
print("   coefficients of (A^2, F^2, S^2) = (%.1f, %.1f, %.1f); weights u = sqrt: Delta 1, Phi %.3f, Sigma %.3f" %
      (lA, lF, lS, math.sqrt(lF), math.sqrt(lS)))
print("   draft's content-A inference u_Phi about 0.12 -> coefficient %.4f ; point A's 0.3 is %.0f times larger" %
      (0.12**2, 0.3/0.12**2))

print("6. Pole from the W1 extrapolation against the record's windows (draft 0.2(b); GL NOTE l.308-309, l.390-391)")
for k, name in ((MBAR,'MBAR'),(MPL,'MPL')):
    pole = k*math.exp(-9.80)
    print("   start %s: pole %.3e GeV ; content-A window 7.65e15-1.53e16 is %.0f to %.0f times higher" %
          (name, pole, 7.65e15/pole, 1.53e16/pole))
print("   toy pole, content B, start MBAR: 1.844e15 GeV (px_toy_run1_output.txt l.3); GL-W window 1.52e15-2.52e15: inside = %s"
      % (1.52e15 <= 1.844e15 <= 2.52e15))
print("   with the record's ratio 28.85-33.74 (GLW_PROTOCOL R3): M_WR = %.2f to %.2f m_R" %
      (1.844e15/33.74/mR, 1.844e15/28.85/mR))
print("   point A: Lambda_b 1.5e15, pole 0.31 e-fold above = %.3e GeV (boundary_sector REPORT l.201-202)" %
      (1.5e15*math.exp(0.31)))

print("7. Gauge couplings with Sigma up to k_tr (b = -26/3 for SU(2); necessary_conditions taf_b_coefficients_output.txt l.4)")
aR = 0.540755**2/(4*math.pi)
for k in (MBAR, MPL):
    inv = 1/aR - (26/3)/(2*math.pi)*math.log(k/mR)
    print("   1/alpha_R(%.3e) = %.2f -> g_R = %.3f" % (k, inv, math.sqrt(4*math.pi/inv)))

print("8. Two-loop O(n) norm coupling (GLC_PROTOCOL l.75-78): fixed point a/b")
for n in (128, 248):
    a = 2*(n+8)/(16*math.pi**2); b = 12*(3*n+14)/(16*math.pi**2)**2
    print("   n = %d: a = %.5f, b = %.6f, lambda* = %.3f ; for lambda < 0 both terms of a l^2 - b l^3 are positive" % (n, a, b, a/b))

print("9. Draft priors add up: B %d, A %d" % (50+33+8+2+7, 55+30+6+2+7))
