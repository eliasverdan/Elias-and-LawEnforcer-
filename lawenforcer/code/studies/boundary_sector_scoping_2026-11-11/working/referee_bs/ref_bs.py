# ref_bs.py -- referee's own arithmetic for the boundary-sector scoping (11 Nov 2026).
# Pure python + math. Imports nothing from the record, reads no file. Inputs copied by hand, sources beside them.
import math
L = 16 * math.pi ** 2
ln = math.log

# ---- inputs
C = {"Delta": 2.04, "Sigma": 1.73, "Phi": 0.44}      # g^2 C2 sums, B3S l.284
nreal = {"Delta": 120, "Sigma": 120, "Phi": 8}       # Delta_R + Delta_L = 2 x 60; Sigma 15x4x2; Phi 4x2
n = sum(nreal.values())
Lb, v, MWR, B = 1.5e15, 1.33e14, 5.07e13, 0.0085      # QGE table 0.2; GL l.457
tol = (1.9e-5, 5.2e-5)                               # D_B3 l.15: m^2(m_R)/Lb^2, GL-W-type window 33.6-55.8 M_WR
print("n =", n)

print("\n== R0 couplings implied by the three C_X (C2: 10 of SU4 = 9/2, 15 = 4, triplet 2, doublet 3/4)")
gL2 = C["Phi"] / 1.5
g42 = (C["Delta"] - 2 * gL2) / 4.5
print("g_L^2 = g_R^2 = %.4f, g_4^2 = %.4f ; check C_Sigma = %.3f (record 1.73)" % (gL2, g42, 4 * g42 + 1.5 * gL2))

print("\n== R1 O(n) flow between Lambda_b and M_WR at point A (lambda_N = 1 at Lambda_b)")
t = ln(Lb / MWR)
lam_mR = 1 / (1 + 2 * (n + 8) * t / L)
tpole = L / (2 * (n + 8))
print("e-folds Lb -> M_WR: %.2f ; lambda(M_WR) = %.4f ; pole %.3f e-fold above (x%.2f)" % (t, lam_mR, tpole, math.exp(tpole)))
ex = (n + 2) / (n + 8)
f_norm = lam_mR ** ex
print("norm-mass factor Lb -> M_WR, O(n) only: %.4f (exponent %.4f)" % (f_norm, ex))
fg = {k: math.exp(6 * c * t / L) for k, c in C.items()}
print("gauge anomalous-dimension growth towards the infrared, exp(6 C t/16pi^2):", {k: round(x, 3) for k, x in fg.items()})
f_tr = lam_mR ** (2 / (n + 8))
print("traceless-mass factor, O(n) only: %.4f" % f_tr)

print("\n== R2 mass estimate, like with like")
gl = {k: 3 * c / L for k, c in C.items()}             # gauge-loop mass^2 / Lb^2 with cutoff Lb, at Lambda_b
print("at Lambda_b: ", {k: round(x, 4) for k, x in gl.items()})
print("report's ratio (value AT Lambda_b over tolerance AT m_R): %.0f to %.0f" % (gl["Phi"] / tol[1], gl["Delta"] / tol[0]))
norm = sum(nreal[k] * gl[k] for k in gl) / n
print("norm (common) part: %.4f ; traceless parts: Delta %+.4f, Sigma %+.4f, Phi %+.4f"
      % (norm, gl["Delta"] - norm, gl["Sigma"] - norm, gl["Phi"] - norm))
for k in ("Delta",):
    lo = norm * f_norm + (gl[k] - norm) * f_tr                   # no gauge anomalous dimension
    hi = (norm * f_norm + (gl[k] - norm) * f_tr) * fg[k]         # with it (ESTIMATE, frozen couplings)
    print("Delta mass^2 at M_WR / Lb^2: %.4f to %.4f" % (lo, hi))
    print("  over the tolerance 1.9e-5..5.2e-5 (D5 not global): %.0f to %.0f" % (lo / tol[1], hi / tol[0]))
    print("  over twice that (no vacuum at all):                 %.0f to %.0f" % (lo / (2 * tol[1]), hi / (2 * tol[0])))
    a1, a2 = B * v * v / Lb ** 2, 2 * B * v * v / Lb ** 2
    print("  at A's own v (B v^2 = %.2e, 2 B v^2 = %.2e Lb^2):   %.0f to %.0f ; %.0f to %.0f"
          % (a1, a2, lo / a1, hi / a1, lo / a2, hi / a2))
print("norm part alone at M_WR: %.2e to %.2e Lb^2 ; over tolerance %.0f to %.0f"
      % (norm * f_norm, norm * f_norm * fg["Delta"], norm * f_norm / tol[1], norm * f_norm * fg["Delta"] / tol[0]))
dDS = gl["Delta"] - gl["Sigma"]
print("Delta-Sigma traceless: %.4f Lb^2 against Sigma tolerance 3e-5..9e-5 (B3S l.215): %.0f to %.0f"
      % (dDS, dDS / 9e-5, dDS * 1.3 / 3e-5))
dDP = gl["Delta"] - gl["Phi"]
print("Delta-Phi traceless: %.4f Lb^2 ; B3S A2 'tuned to 2-4e-3' -> ratio %.0f to %.0f" % (dDP, 1 / 4e-3, 1 / 2e-3))
sl = (n + 2) / L
print("for scale: the scalar loop of B1 itself, (n+2) lam/16pi^2 = %.2f Lb^2 at lam = 1; gauge norm part / scalar loop = %.3f"
      % (sl, norm / sl))
print("tolerance moved to Lambda_b at lam = 1 (norm mass): %.1e to %.1e Lb^2" % (tol[0] / f_norm, tol[1] / f_norm))

print("\n== R3 Goldstone relation")
for tt in tol + (B * v * v / Lb ** 2,):
    print("one spurion, lam <= 16pi^2 m^2/Lb^2: m^2 = %.1e -> lam <= %.4f (short of 1 by %.0f, of 0.6 by %.0f)"
          % (tt, L * tt, 1 / (L * tt), 0.6 / (L * tt)))
print("collective (two-spurion) counting: m^2 ~ lam^2 Lb^2/(16pi^2)^2 = %.1e lam^2 Lb^2 per unit logarithm" % (1 / L ** 2))
print("  but an O(n)-singlet quartic lam (phi.phi)^2 is its own spurion: its loop gives (n+2) lam/16pi^2 = %.2f lam Lb^2" % sl)

print("\n== R4 shape estimate")
nr = {k: c / L for k, c in C.items()}
print("g^2 C_X/16pi^2:", {k: round(x, 4) for k, x in nr.items()})
print("rescaling drift of self-quartic ratios per e-fold, 12 (C_X - C_Y)/16pi^2: D/S %.3f, S/P %.3f, D/P %.3f"
      % (12 * (C["Delta"] - C["Sigma"]) / L, 12 * (C["Sigma"] - C["Phi"]) / L, 12 * (C["Delta"] - C["Phi"]) / L))
print("large-n enhancement available to a g^2 lam^2 two-loop term: (n+8) lam/16pi^2 = %.2f at lam = 1" % ((n + 8) / L))
print("benchmark's own flow: e-folds %.2f ; record's portal ratios at m_R (GL s.6.7): 0.994, 1.056, 0.986" % t)
for s in (0.994, 1.056, 0.986):
    print("   |s - 1| = %.3f = %.4f per e-fold = %.2f x g^2 C_Delta/16pi^2" % (abs(s - 1), abs(s - 1) / t, abs(s - 1) / t / nr["Delta"]))
print("gauge box per e-fold, lambda|H|^4 convention for an SU(2) doublet gives (9/8) g^4 = 2 (g^2 C)^2; report uses 4/3:")
for k, c in C.items():
    print("   %-5s  (4/3): %.4f   (2): %.4f   over the %.2f e-folds of the benchmark: %.3f to %.3f"
          % (k, 4 / 3 * c * c / L, 2 * c * c / L, t, 4 / 3 * c * c / L * t, 2 * c * c / L * t))
for name, T in (("nearest face, Euclidean 1.5 %", 0.015), ("portal raised 4 %", 0.04), ("Phi^4 lowered 7.3 %", 0.073),
                ("64-direction median 1.8e-2 (M)", 0.018), ("A portals 1.5 %", 0.015), ("A portals 2.3 %", 0.023),
                ("A sAF for 3 GeV, 0.75 %", 0.0075)):
    print("   threshold term c x %.4f..%.4f against %-32s: c x %.2f .. c x %.2f" % (nr["Phi"], nr["Delta"], name, nr["Phi"] / T, nr["Delta"] / T))
print("a threshold term of one-loop form with coefficient c equals a shift of the boundary scale by c e-folds in the gauge terms;")
print("   the record's window in Lambda_b is ln(2.52/1.52) = %.2f e-fold wide and GL-C's ambiguity ln(1.4..1.5) = %.2f..%.2f"
      % (ln(2.52 / 1.52), ln(1.4), ln(1.5)))

print("\n== R5 gauge running with a constituent sector")
b4 = -11 / 3 * 4 + 2 / 3 * 6 + 1 / 3 * (9 + 9 + 16)
bL = -11 / 3 * 2 + 2 / 3 * 6 + 1 / 3 * (20 + 1 + 15)
print("benchmark: b_4 = %.2f, b_L = %.2f" % (b4, bL))
T4phi, TLphi, dphi = 3 * 3 + 3 * 3 + 0 + 4 * 4, 2 * 10 + 0.5 * 2 + 0.5 * 2 * 15, 124     # index of R_phi (complex)
print("R_phi (124 complex): T_4 = %d, T_L = %d" % (T4phi, TLphi))
def pole(b, g2):
    tt = 2 * math.pi * (4 * math.pi / g2) / b
    return tt, math.exp(tt)
# (a) the report's count: 124 sets of 16, T = 2 each
# (b) B1S l.299-301 as written: psi in R_phi* x R_chi*, chi a 16: T(psi) = T(R_phi) 16 + 124 T(16)
T4b, TLb = T4phi * 16 + dphi * 2, TLphi * 16 + dphi * 2
for lab, d4, dL in (("report: 124 x 16", 2 / 3 * 2 * 124, 2 / 3 * 2 * 124),
                    ("psi in R_phi* x 16 (+ chi)", 2 / 3 * (T4b + 2), 2 / 3 * (TLb + 2))):
    for g2 in (0.30, 0.326):
        p4, pL = pole(b4 + d4, g2), pole(bL + dL, g2)
        print("%-28s g^2 = %.3f: b_4 = %.0f pole %.2f e-fold (x%.2f) ; b_L = %.0f pole %.2f e-fold (x%.2f)"
              % (lab, g2, b4 + d4, p4[0], p4[1], bL + dL, pL[0], pL[1]))
print("(c) hypercolour SU(N) with a Pati-Salam-neutral confined partner: psi = R_phi* x N, 124 N Weyl fermions")
print("    asymptotic freedom of SU(N): 11 N/3 > (1/3)(124 + n_chi)  ->  N >= %d (n_chi = 124)" % (math.floor((124 + 124) / 11) + 1))
for N in (2, 12, 16, 23):
    d4, dL = 2 / 3 * T4phi * N, 2 / 3 * TLphi * N
    p4, pL = pole(b4 + d4, 0.30), pole(bL + dL, 0.30)
    bhc = 11 / 3 * N - (1 / 3) * (124 + 124)
    print("    N = %2d: %4d Weyl psi ; hypercolour b = %+.1f (%s) ; b_4 = %.0f pole x%.3g ; b_L = %.0f pole x%.3g"
          % (N, 124 * N, bhc, "free" if bhc > 0 else "NOT asymptotically free", b4 + d4, p4[1], bL + dL, pL[1]))
print("    species-scale ratio for comparison: 83")

print("\n== R6 conformal range")
for R in (83.0, 1623.0):
    print("R = %.0f: D_S - 4 >= %.2f..%.2f ; Yukawa factor R^-(d-1) at d = 1.52: %.3f"
          % (R, ln(1 / tol[1]) / ln(R), ln(1 / tol[0]) / ln(R), R ** -0.52))
