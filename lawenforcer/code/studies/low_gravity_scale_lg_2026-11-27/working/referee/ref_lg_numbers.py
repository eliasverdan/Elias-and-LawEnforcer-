"""Referee check of Scoping LG numbers (independent code). py -3.11, one thread."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import math
import sympy as sp

out = []
def p(s=""):
    print(s); out.append(str(s))

MBAR = 2.435e18
LB = 1.375e15

p("== T1 flat geometry ==")
N_req = (MBAR / LB) ** 2
p("N_req (Mbar/Lb)^2 = %.4e" % N_req)
for n in (1, 2, 6, 9, 10):
    MR_B = N_req ** (1 / n)                      # Mbar^2 = M^(n+2) R^n
    MR_A = (N_req / (2 * math.pi) ** n) ** (1 / n)  # Mbar^2 = M^(n+2) (2 pi R)^n
    # convention factor on M_* at FIXED R (same physical radius): M_A/M_B = (2 pi)^(-n/(n+2))
    fac = (2 * math.pi) ** (n / (n + 2))
    p(" n=%2d: M*R (B) = %.4g ; (A) = %.4g ; m_KK1/M* (A) = %.3g, (B) = %.3g ; convention factor on M* at fixed R (2pi)^(n/(n+2)) = %.3f"
      % (n, MR_B, MR_A, 1 / MR_A, 1 / MR_B, fac))
# Species identity: N(E) = Omega_n (E R)^n ; strong scale E_s: N(E_s) E_s^2/Mbar^2 = 16 pi^2  => N(E_s) = 16 pi^2 (Mbar/E_s)^2 identically
p("Species identity: by definition of E_s, N(E_s) = 16 pi^2 (Mbar/E_s)^2 -- a tautology of the strong-coupling criterion (Dvali species bound).")
p("  => relative to the record's N_req = (Mbar/E)^2 the tower exceeds it by 16 pi^2 = %.0f at E_s; at E = Mbar/sqrt(N(E)) (record's species definition) it equals it exactly." % (16 * math.pi ** 2))

p()
p("== T1 warped ==")
for M in (1.375e15, 1.5e15, 2.5e15, 1e16):
    kpr_pi = math.log(MBAR / M)      # Lambda_pi = Mbar e^{-k pi rc} = M
    out_k = []
    for kM in (0.01, 0.1, 1.0):
        k = kM * MBAR
        M5 = (MBAR ** 2 * k) ** (1 / 3)
        kpr_IR = math.log(k / M)                 # brief's IR scale k e^{-k pi rc} = M
        kpr_loc = math.log(M5 / M)               # local 5D Planck on IR brane M5 e^{-k pi rc} = M
        out_k.append("k/Mbar=%.2f: kpr(IR=k e^-)=%.2f, kpr(M5 e^-)=%.2f" % (kM, kpr_IR, kpr_loc))
    mk = math.sqrt(4 / kpr_pi)
    p(" M*=%.3g: kpr(Lambda_pi)=%.3f ; GW m/k (ln=1) = %.3f (eps=m^2/4k^2=%.3f) ; %s" % (M, kpr_pi, mk, mk**2/4, " | ".join(out_k)))

p()
p("== T2 tree level: dynamical vs frozen scalaron ==")
s, M, al, C = sp.symbols("s M alpha C", positive=True)
X = sp.symbols("X", real=True)
U = M**4 * (s - 1 - X)**2 / (16 * al * s**2)
p(" U_E(s,X) = %s" % U)
p(" dynamical s (zero momentum): min_s U = %s at s = 1+X" % sp.simplify(U.subs(s, 1 + X)))
Ufroz = sp.expand(sp.series(U, X, 0, 3).removeO().subs(s, 1))
p(" frozen s = 1 (above the scalaron mass / fixed conformal factor): U = %s  -> rank-one square X^2 M^4/(16 alpha), no tied mass" % Ufroz)
# alpha in Starobinsky normalisation alpha = M^2/(12 m_s^2): quartic = (3/4)(m_s^2/M^2)(sum xi phi^2)^2
ms = sp.symbols("m_s", positive=True)
lam_eff = sp.simplify((M**4 / (16 * al)).subs(al, M**2 / (12 * ms**2)) / M**4)
p(" coefficient of (sum xi_i phi_i^2)^2 with alpha = M^2/(12 m_s^2): %s  (i.e. (3/4) m_s^2/M^2)" % lam_eff)
for Mg, lab in ((MBAR, "Mbar"), (LB, "M=Lambda_b")):
    for msv in (LB,):
        lam1 = 0.75 * (msv / Mg) ** 2
        p("  M=%s, m_s=Lambda_b: lambda per xi^2 = %.3e -> xi for lambda_N=1: %.3g" % (lab, lam1, 1 / math.sqrt(lam1)))
# C route: C/Omega^4 = C - 2CX + 3CX^2. With quartic 3C xi^2/M^4 = lam: m^2 = 2 C xi / M^2 = (2/3) lam M^2/xi
for Mg, lab in ((MBAR, "Mbar"), (LB, "Lambda_b"), (1.85e15, "1.85e15")):
    for xi in (1.0, 12.6):
        m2 = (2 / 3) * 1.0 * Mg**2 / xi
        p("  C route, M=%s, xi=%.1f, lambda_N=1: tied |m^2| = %.3e Lambda_b^2 vs B3 tolerance 1.9-5.2e-5" % (lab, xi, m2 / LB**2))

p()
p("== T2 inflation slope along the weight direction ==")
w = {"A": 1.0, "F": math.sqrt(0.3), "S": math.sqrt(0.9)}
sl = {"DR": -1.39, "DL": 0.21, "P": 0.73, "S": 0.72, "X": 0.03}
base0 = -0.0897
req = -0.0132
lin = (sl["DR"] + sl["DL"] + sl["X"]) * w["A"] + sl["P"] * w["F"] + sl["S"] * w["S"]
p(" w = xi: slope = %.4f ; survival s <= %.3f" % (lin, (req - base0) / lin))
lin2 = (sl["DR"] + sl["DL"] + sl["X"]) * 1 + sl["P"] * math.sqrt(w["F"]) + sl["S"] * math.sqrt(w["S"])
p(" w = xi^2 (xi = t sqrt(w), common sign): slope = %.4f ; survival t >= %.3f (t>0) ; negative t fails" % (lin2, (req - base0) / lin2))
lin3 = -(sl["DR"] + sl["DL"] + sl["X"]) * 1 + sl["P"] * math.sqrt(w["F"]) + sl["S"] * math.sqrt(w["S"])
p(" w = xi^2 with xi_Delta < 0, xi_Phi, xi_Sigma > 0 (signs free in Y-dominance): slope = %.4f ; survival t >= %.3f" % (lin3, (req - base0) / lin3))

p()
p("== T3 ==")
vR, vew = 1.33e14, 174.0
f = (2.952e-10, 7.056e-5, 0.40318)
for Ms in (1.375e15, 1.85e15):
    d1 = vR**2 / (2 * Ms**2); d2 = vR**2 / Ms**2
    p(" M*=%.3g: delta f = %.2e c (<D>=v/sqrt2-type) or %.2e c (<D>=v): delta f1/f1 = %.2e / %.2e c ; c for alignment %.1e / %.1e"
      % (Ms, d1, d2, d1 / f[0], d2 / f[0], 0.1 * f[0] / d1, 0.1 * f[0] / d2))
    p("   Weinberg (dim-6 PS form): c v^2 v_R/M*^2 = %.3e c eV" % (vew**2 * vR / Ms**2 * 1e9))
mp, mpi, hbar, yr = 0.938272, 0.134977, 6.582e-25, 3.156e7
for Ms in (1.375e15, 1.85e15):
    for W0 in (0.10, 0.15):
        G = mp / (32 * math.pi) * (1 - mpi**2 / mp**2)**2 * W0**2 * 1.25**2 / Ms**4
        tau = hbar / G / yr
        p(" tau_p(c=1) M*=%.3g W0=%.2f: %.2e yr ; c_max(2.4e34) = %.3f" % (Ms, W0, tau, math.sqrt(tau / 2.4e34)))

p()
p("== Z_3 residual (charge bookkeeping) ==")
# X = 3B + L on fields; Delta_R couples to nu^c nu^c (X=-2, B-L=+2) => Delta_R: X=+2, B-L=-2.
# PS+Z3-invariant operator: X_tot = 0 mod 3, (B-L)_tot = 0. Scalars: X_s = 2m, (B-L)_s = -2m.
# => X_f + (B-L)_f = 0 mod 3 => (3B+L)+(B-L) = 4B = 0 mod 3 => B = 0 mod 3 (baryon triality), any dimension.
for (B, L) in ((1, 1), (1, -1), (1, 3), (2, 0), (2, 2), (3, 1)):
    Xf = 3 * B + L; BLf = B - L
    p(" fermion part B=%d L=%+d: X_f=%d, (B-L)_f=%d, X_f+(B-L)_f=%d -> %s" % (B, L, Xf, BLf, Xf + BLf,
      "allowed" if (Xf + BLf) % 3 == 0 else "forbidden"))

with open(os.path.join(os.path.dirname(__file__), "ref_lg_numbers_output.txt"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(out) + "\n")
