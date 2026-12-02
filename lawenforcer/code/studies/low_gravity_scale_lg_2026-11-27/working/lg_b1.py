"""Scoping LG, T2 and T3: does gravity at M_* give B1, and what does it cost.

Section 1 [C, sympy]: tree level. Jordan frame
    L = (1/2)(M^2 + sum_i xi_i phi_i^2) R + alpha R^2 - (1/2)(d phi)^2 - V(phi)  (+ a Jordan-frame constant C)
  Einstein frame with auxiliary chi (alpha R^2 -> alpha(2 chi R - chi^2)), s = Omega^2:
    U_E(s, phi) = [V + C + M^4 (s - 1 - X)^2 / (16 alpha)] / s^2,   X = sum xi_i phi_i^2 / M^2.
  Checks: (a) V = C = 0 -> min_s U_E = 0 for every phi (no quartic, any xi, any alpha);
          (b) V = lam phi^4/4, C = 0 -> quartic coefficient of U_eff unchanged (corrections start at phi^6/M^2);
          (c) C != 0 -> C/Omega^4 expansion: -2 C X + 3 C X^2: a rank-one quartic in X TIED to a mass term;
          (d) Einstein-frame kinetic matrix: delta_ij/Omega^2 + (3/2) d_i Omega^2 d_j Omega^2 / Omega^4 (M=1 units),
              the rank-one derivative operator (3/(2M^2)) (d sum xi_i phi_i^2)^2 at leading order.
Section 2 [C on record numbers]: weights -> xi; inflation (Scoping XI slopes); required loop coefficient c.
Section 3 [E]: sizes at M_*: B3 masses, shape tolerance, Majorana, PQ, neutrino, proton.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import math
import sympy as sp

out = []
def p(s=""):
    print(s); out.append(str(s))

# ---------------------------------------------------------------- Section 1
p("SECTION 1: tree-level gravity on a scale-free scalar sector [C, sympy]")
s, M, al, C, lam = sp.symbols("s M alpha C lambda", positive=True)
X, ph = sp.symbols("X phi", real=True)
U = lambda V, Cc: (V + Cc + M**4 * (s - 1 - X)**2 / (16 * al)) / s**2
# (a)
Ua = U(0, 0)
crit = sp.solve(sp.diff(Ua, s), s)
vals = [sp.simplify(Ua.subs(s, c)) for c in crit]
p("(a) V = C = 0: stationary points in s: %s ; U_E there: %s  -> no potential for any phi, xi, alpha" % (crit, vals))
# (b) V = lam phi^4/4 with X = xi phi^2/M^2; expand the s-minimised potential in phi
xi = sp.symbols("xi", real=True)
Vb = lam * ph**4 / 4
Ub = U(Vb, 0).subs(X, xi * ph**2 / M**2)
# perturbative solution s = 1 + X + delta, delta = O(V)
d = sp.symbols("delta")
Ub_d = Ub.subs(s, 1 + xi * ph**2 / M**2 + d)
# minimise in delta to first order: dU/ddelta = 0 -> solve series
eq = sp.diff(Ub_d, d)
sol = sp.solve(sp.series(eq, d, 0, 2).removeO(), d)[0]
Ueff = sp.series(sp.simplify(Ub_d.subs(d, sol)), ph, 0, 8).removeO()
p("(b) V = lam phi^4/4: U_eff = %s" % sp.simplify(sp.expand(Ueff)))
p("    -> quartic coefficient lam/4 unchanged; first correction ~ phi^6 xi/M^2 (dimension six).")
# (c) C != 0, GR only (alpha -> infinity irrelevant): C / Omega^4
Om2 = 1 + X
ser = sp.series(C / Om2**2, X, 0, 4).removeO()
p("(c) Jordan-frame constant C: C/Omega^4 = %s  (X = sum xi_i N_i / M^2)" % sp.expand(ser))
p("    -> rank-one quartic 3 C X^2 = 3C (sum xi_i N_i)^2/M^4 always comes with the mass term -2 C X; ratio fixed:")
p("       lambda_ind / m^2_ind(per unit xi) = -(3/2) xi / M^2 ... i.e. |m^2| = (2/3) lambda M^2 / xi.")
# (d) kinetic matrix
n = 3
phis = sp.symbols("p1:%d" % (n + 1), real=True)
xis = sp.symbols("x1:%d" % (n + 1), real=True)
Om2f = 1 + sum(xis[i] * phis[i]**2 for i in range(n))
K = sp.Matrix(n, n, lambda i, j: (sp.KroneckerDelta(i, j) / Om2f
                                  + sp.Rational(3, 2) * sp.diff(Om2f, phis[i]) * sp.diff(Om2f, phis[j]) / Om2f**2))
K2 = sp.simplify(K - sp.eye(n) / Om2f)
rank = K2.rank()
p("(d) Einstein-frame kinetic matrix minus delta/Omega^2 = 6 xi_i xi_j phi_i phi_j / Omega^4 ; rank = %d (rank one)" % rank)
p("    -> the one scalar mode that couples (trace/conformal) gives (3/(2M^2)) (d sum_i xi_i N_i)^2: rank one, w_i = xi_i,")
p("       but a DERIVATIVE (dimension-six) operator, not a quartic potential.")
p()

# ---------------------------------------------------------------- Section 2
p("SECTION 2: the benchmark's weights as xi's; inflation survival with the same xi's [C on record numbers]")
w = {"A": 1.0, "F": math.sqrt(0.3), "S": math.sqrt(0.9)}   # H_b = K1 weights (PROTOCOL_BS l.8-11)
p("weights (sqrt lN, sqrt pF, sqrt pS) = (%.4f, %.4f, %.4f)  -> xi ratios xi_F/xi_A = %.4f, xi_S/xi_A = %.4f"
  % (w["A"], w["F"], w["S"], w["F"], w["S"]))
# XI slopes at Lambda_b (NOTE l.176-177): d xi_eff / d xi_i ; base at all xi = 0: -0.0897 ; at all 1/6: -0.0398
sl = {"DR": -1.39, "DL": 0.21, "P": 0.73, "S": 0.72, "X": 0.03}
base0 = -0.0897
slope_dir = (sl["DR"] + sl["DL"] + sl["X"]) * w["A"] + sl["P"] * w["F"] + sl["S"] * w["S"]
common = sum(sl.values())
base16 = base0 + common / 6.0
p("XI slopes at Lambda_b: %s ; common-xi slope %.3f ; xi_eff(all 0) = %.4f, xi_eff(all 1/6) = %.4f (record -0.0398)"
  % (sl, common, base0, base16))
p("slope along the weight direction (1, %.3f, %.3f): %.4f  [= -1.15 (A) + %.3f (F) + %.3f (S): near-cancellation]"
  % (w["F"], w["S"], slope_dir, sl["P"] * w["F"], sl["S"] * w["S"]))
# cross-check with the XI propagator P (NOTE l.106-112) and the m_R linear formula (NOTE l.136-139)
P = [[1.020, -0.324, -0.018, -0.562, -0.053],
     [-0.324, 1.020, -0.018, -0.562, -0.053],
     [-0.132, -0.132, 1.002, -0.239, -0.022],
     [-0.279, -0.279, -0.017, 0.743, -0.048],
     [-0.260, -0.260, -0.015, -0.470, 1.050]]
dv = [w["A"], w["A"], w["F"], w["S"], w["A"]]
dm = [sum(P[i][j] * dv[j] for j in range(5)) for i in range(5)]
KB = 1.18672
slope_P = 0.7107 * dm[2] + 0.2893 * dm[3] - KB * dm[0]
p("cross-check via the propagator: delta(m_R) per unit = %s ; slope = %.4f" % ([round(x, 4) for x in dm], slope_P))
req = -0.0132
lamN = 1.0
loop = 16 * math.pi**2
for label, b in (("w ~ xi (xi = s w)", base0), ("w ~ xi - 1/6 (xi = 1/6 + s w)", base16)):
    s_max = (req - b) / slope_dir
    c_need = loop * lamN / s_max**2
    p("  %-30s: survival needs s <= %.3f ; xi_A, xi_F, xi_S = %s ; lambda_N = c s^2/(16 pi^2) = 1 -> c = %.0f = %.2f x 16 pi^2"
      % (label, s_max, [round(s_max * w[k] + (0 if b == base0 else 1/6), 3) for k in ("A", "F", "S")], c_need, c_need / loop))
# perturbative c = 1: s = 4 pi
s_pert = math.sqrt(loop * lamN)
for label, b in (("w ~ xi", base0), ("w ~ xi - 1/6", base16)):
    for sign in (+1, -1):
        xe = b + slope_dir * sign * s_pert
        p("  c = 1 (perturbative loop), %-13s sign %+d: s = %+.2f -> xi_eff = %+.3f (needs >= -0.0132): %s"
          % (label, sign, sign * s_pert, xe, "PASS" if xe >= req else "FAIL"))
p("  NOTE: with c = 1 the negative sign passes only because the slope is -0.067 (near-cancellation); xi ~ -12.6 then needs")
p("  checking against the large-xi unitarity scale M_*/|xi|^(2/(n+2)) (below M_* for any n) and Scoping XI's xi range")
p("  (its linear response was computed for |xi - 1/6| <~ 0.3). Not trusted; recorded as [E].")
p()

# ---------------------------------------------------------------- Section 3
p("SECTION 3: sizes at M_* [E]")
vR = 1.33e14      # Delta_R vev (QG EFT REPORT l.216-217: v^2/(2 Mbar^2) = 1.5e-9)
vew = 174.0
f = (2.952e-10, 7.056e-5, 0.40318)   # Majorana couplings at m_R (PROTOCOL_BS l.11)
m1 = 0.011        # eV, K1 lightest light neutrino (QG EFT REPORT l.286)
b84win = 4.6e-5   # 5 % of b84 (QG EFT REPORT l.244-245)
B3tol = (1.9e-5, 5.2e-5)   # m^2 / Lambda_b^2 (QG EFT REPORT l.177)
Lb = 1.375e15
for Ms in (1.375e15, 1.5e15, 1.85e15, 2.5e15, 1.0e16):
    eps = vR**2 / (2 * Ms**2)
    p("M_* = %.3g GeV:" % Ms)
    p("  Majorana: delta f = c v_R^2/(2 M_*^2) = %.2e c ; delta f/f = %.1e, %.1e, %.1e (c = 1) ; c needed for f1 <~ 10%%: %.1e"
      % (eps, eps / f[0], eps / f[1], eps / f[2], 0.1 * f[0] / eps))
    p("           lightest heavy-neutrino mass shift ~ delta f v_R = %.2e c GeV (record's lightest 2.8e4; 1e4-3e6)" % (eps * vR))
    p("  PQ (dimension six, c (v_R/M_*)^2 in a quartic) = %.2e c ; against b84's 5%% window %.1e: c <~ %.1e"
      % (vR**2 / Ms**2, b84win, b84win / (vR**2 / Ms**2)))
    mnu = vew**2 * vR / Ms**2 * 1e9
    p("  Weinberg, PS form F_L F_L Phi Phi Delta_R^*/M_*^2: c v_ew^2 v_R / M_*^2 = %.2e c eV (m1 = %.3f eV: %.0f %%)"
      % (mnu, m1, 100 * mnu / m1))
    # B3: gravity tadpole mass delta m^2 ~ c_m xi M_*^2/(16 pi^2)
    p("  B3: delta m^2 ~ c_m xi M_*^2/(16 pi^2) = %.2e c_m xi Lambda_b^2 ; tolerance %.1e-%.1e -> c_m xi <~ %.1e-%.1e"
      % ((Ms / Lb)**2 / loop, B3tol[0], B3tol[1], B3tol[0] / ((Ms / Lb)**2 / loop), B3tol[1] / ((Ms / Lb)**2 / loop)))
p()
p("Shape tolerance (B1T, DISPOSITIONS_B1T l.9-12, l.89-90): M-distance 2.9e-3 = 1.5 % (Euclidean, coefficients) = 5-8 %")
p("(relative change of V) at lambda_N = 1. Generic gravitational contact terms at M_* (all PS-invariant quartics, 191-214):")
for lab, size in (("loop-suppressed, c_s/(16 pi^2), c_s = 1", 1 / loop), ("NDA strong coupling (needed for lambda_N >= 1)", 1.0)):
    p("  %-50s: shape/blind ~ %.2e -> suppression needed %.1e (1.5 %%) to %.1e (8 %%)" % (lab, size, 0.015 / size, 0.08 / size))
p("  But lambda_N >= 1 at M_* >= Lambda_b (pole 0.3 e-fold above Lambda_b, RF_TD l.36) needs the gravitational quartic at")
p("  c ~ 16 pi^2 / xi^2: with xi ~ 1 that IS the strong (NDA) regime, where shape/blind ~ O(1) generically.")
p()

# proton decay (no Z_3) [L-mem inputs]
p("Proton decay without the Z_3 [E; L-mem: lattice W0 ~ 0.10-0.15 GeV^2 (Aoki et al. 2017), A_L = 1.25;")
p("Super-K p -> e+ pi0 > 2.4e34 yr (arXiv:2010.16098)]:")
mp, mpi = 0.938272, 0.134977
hbar = 6.582e-25
yr = 3.156e7
for W0 in (0.10, 0.15):
    for Ms in (1.375e15, 1.85e15, 1.0e16):
        G = mp / (32 * math.pi) * (1 - mpi**2 / mp**2)**2 * W0**2 * 1.25**2 * (1.0 / Ms**2)**2
        tau = hbar / G / yr
        p("  W0 = %.2f, M_* = %.3g: tau_p(c = 1) = %.2e yr ; c <= %.3f for 2.4e34 yr" % (W0, Ms, tau, math.sqrt(tau / 2.4e34)))
p("  The record (QG EFT REPORT l.229-233, refereed proton audit scaling): c' <= 0.016-0.026 at 1.5e15. With the gauged Z_3")
p("  (adoption_z3 l.8-11) Delta B = 1 is forbidden exactly: no bound on M_* from the proton.")

with open(os.path.join(os.path.dirname(__file__), "lg_b1_output.txt"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(out) + "\n")
