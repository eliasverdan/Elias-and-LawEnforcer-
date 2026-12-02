"""Ub3_moments.py -- auditor Ub, 30 Oct 2026.

Independent checks of the moment conventions in the frozen phase-II papers
  paper D  = ROOT/spectral_algebra_paper/y14_dynamical_spectral_action.tex  (eq. V, l.337-341; App. A l.605-623)
  paper A2 = ROOT/spectral_algebra_paper/y14_activation_f2_note.tex        (eq. tie, l.165-178)

(A) For Tr f(D^2/Lambda^2) on flat R^4 with a constant finite Dirac operator, the density is
    4 * int d^4p/(2pi)^4 f((p^2+mu)/Lambda^2) per eigenvalue mu of D_F^2 (the 4 is the spinor trace).
    Its Taylor coefficients in mu give the a2 and a4 terms. Paper D writes V = -(F2 Lambda^2/4pi^2) tr Phi^2
    + (F0/8pi^2) tr Phi^4 with F2 = 2 int u f(u) du and F0 = f(0), while its appendix says the argument of f
    is D^2. We compute the mu-coefficient by direct 4D radial quadrature (no use of the record's F formula)
    and compare with X = int f (the D^2-argument moment) and X = 2 int u f (paper D's F2).
    CONTROL: paper D's definition must fail for at least one cutoff; the mu^2 coefficient must equal
    f(0)/(8 pi^2) (a positive check that the quadrature is right).

(B) Einstein-Hilbert normalisation. The exact Dirac spectrum on the round S^4 of radius a is +-(n+2)/a,
    n >= 0, with multiplicity (2/3)(n+1)(n+2)(n+3) for each sign. Its heat trace has the 1/t coefficient
    -(1/48 pi^2) * 4 * int R ... per spinor; we extract it numerically and compare with
    (i) the Gilkey/Lichnerowicz value tr(E + R/6) = 4(-R/4 + R/6) = -R/3 per point, and
    (ii) the two candidate EH ties:  1/(16 pi G) = N_F f2 Lambda^2/(24 pi^2) (CCM (3.41), (4.12), (5.35))
         and 1/(16 pi G) = N_F f2 Lambda^2/(12 pi^2) (A2 eq. tie), with f2 = CCM's moment = (1/2) int f(u) du
         in the D^2 argument.
    CONTROL: the A2 coefficient must disagree with the exact S^4 sum by a factor 2.

(C) A2's printed numbers (F2 = 1.32e7, F2/F0 = 1.18e6, (F2/F0)Lambda^2 = 6.5e35 GeV^2, m_A = 8.09e17 GeV)
    reproduced from its own tie (CONTROL: reproduction to the printed digits), then recomputed with CCM's tie.
"""
import math
from scipy.integrate import quad

PI = math.pi
print("=" * 78)
print("Ub3_moments.py: moment conventions of papers D and A2")
print("=" * 78)

# ---------------------------------------------------------------------- (A)
cutoffs = {
    "exp(-u)":      (lambda u: math.exp(-u)),
    "(1+u)^-3":     (lambda u: (1.0 + u) ** -3),
    "exp(-u^2)":    (lambda u: math.exp(-u * u)),
}


def density(f, mu):
    """4 * int d^4p/(2pi)^4 f(p^2 + mu), Lambda = 1, by radial quadrature in |p|.
    d^4p = 2 pi^2 p^3 dp."""
    val, err = quad(lambda p: 2 * PI * PI * p ** 3 * f(p * p + mu), 0.0, math.inf, limit=400)
    return 4.0 * val / (2 * PI) ** 4


print("\n(A) a2 and a4 coefficients of the exact flat density, per eigenvalue mu of D_F^2")
allA = True
ctrlA = False
for name, f in cutoffs.items():
    h = 1e-3
    d0 = density(f, 0.0)
    dp = density(f, h)
    dm = density(f, -h) if name != "(1+u)^-3" else None
    # one-sided second-order differences avoid evaluating (1+u)^-3 at negative arguments near u=-1
    d2h = density(f, 2 * h)
    d3h = density(f, 3 * h)
    c1 = (-3 * d0 + 4 * dp - d2h) / (2 * h)              # d/dmu at 0, O(h^2)
    c2 = (2 * d0 - 5 * dp + 4 * d2h - d3h) / (h * h) / 2.0   # (1/2) d2/dmu2 at 0, O(h^2)
    int_f = quad(f, 0.0, math.inf)[0]
    two_int_uf = 2.0 * quad(lambda u: u * f(u), 0.0, math.inf)[0]
    X_meas = -c1 * 4 * PI * PI          # V = -(X/4pi^2) mu  =>  X = -4 pi^2 c1
    F0_meas = c2 * 8 * PI * PI          # V = +(F0/8pi^2) mu^2
    okA = abs(X_meas / int_f - 1) < 1e-4 and abs(F0_meas / f(0.0) - 1) < 1e-3
    failD = abs(X_meas / two_int_uf - 1) > 1e-2
    allA &= okA
    ctrlA |= failD
    print("  %-10s  measured X = %.6f ; int f = %.6f (ratio %.6f) ; paper D's 2 int u f = %.6f (ratio %.4f)"
          % (name, X_meas, int_f, X_meas / int_f, two_int_uf, X_meas / two_int_uf))
    print("              measured F0 = %.6f ; f(0) = %.6f (ratio %.6f)" % (F0_meas, f(0.0), F0_meas / f(0.0)))
print("  RESULT (A): the Lambda^2 moment in the D^2 argument is int f: %s" % ("PASS" if allA else "FAIL"))
print("  CONTROL (A): paper D's F2 = 2 int u f(u) du disagrees for at least one cutoff: %s"
      % ("FAILS AS IT MUST" if ctrlA else "DID NOT FAIL (control broken)"))

# ---------------------------------------------------------------------- (B)
print("\n(B) Einstein-Hilbert coefficient from the exact Dirac spectrum on the round S^4 (radius a = 1)")


def heat_trace_S4(s, nmax=20000):
    """Tr exp(-s D^2) on S^4 of radius 1: sum over n>=0 of 2*(2/3)(n+1)(n+2)(n+3) exp(-s (n+2)^2)."""
    tot = 0.0
    for n in range(nmax):
        k = n + 2
        term = (4.0 / 3.0) * (n + 1) * (n + 2) * (n + 3) * math.exp(-s * k * k)
        tot += term
        if term < 1e-30 * max(tot, 1.0) and n > 50:
            break
    return tot


# Asymptotics: Tr e^{-sD^2} = A/s^2 + B/s + C + O(s). Fit A, B, C at small s.
ss = [0.002, 0.003, 0.004]
vals = [heat_trace_S4(s) for s in ss]
# solve the 3x3 system for A, B, C
import numpy as np
M = np.array([[1 / s ** 2, 1 / s, 1.0] for s in ss])
A, B, C = np.linalg.solve(M, np.array(vals))
vol = 8 * PI * PI / 3.0          # Vol(S^4), radius 1
R = 12.0                          # scalar curvature, radius 1
A_pred = 4 * vol / (16 * PI * PI)                       # (4 pi)^-2 * tr(1) * Vol
B_pred = (1 / (16 * PI * PI)) * 4 * (-R / 4 + R / 6) * vol   # (4 pi)^-2 * tr(E + R/6) * Vol, E = -R/4
print("  fitted A = %.6f (predicted %.6f) ; fitted B = %.6f (predicted %.6f)" % (A, A_pred, B, B_pred))
okB = abs(A / A_pred - 1) < 1e-4 and abs(B / B_pred - 1) < 1e-3
print("  RESULT (B1): a2 per spinor = (16 pi^2)^-1 tr(E+R/6) with E = -R/4: %s" % ("PASS" if okB else "FAIL"))
# For Tr f(D^2/Lambda^2) = int phi(t) Tr e^{-t D^2/Lambda^2} dt, the 1/s term gives Lambda^2 * (int f) * B.
# Per unit of int R sqrt g: B / (R * vol) per spinor (4 components) -> for N_F internal states:
NF = 96
coef_per_intR_per_intf = NF * B / (R * vol)    # coefficient of Lambda^2 (int f) int R
# EH: S_EH magnitude (1/16 pi G) int R  ->  1/(16 pi G) = |coef| Lambda^2 int f = |coef| Lambda^2 * 2 f2(CCM)
tie_exact = abs(coef_per_intR_per_intf) * 2.0          # coefficient of N_F-independent? no: includes NF
tie_ccm = NF / (24 * PI * PI)                            # 1/(16 pi G) per (f2 Lambda^2), CCM
tie_A2 = NF / (12 * PI * PI)                             # A2 eq. tie
print("  1/(16 pi G) per f2 Lambda^2 (f2 = CCM moment): exact S^4 = %.6f ; CCM 96/(24 pi^2) = %.6f ;"
      " A2 96/(12 pi^2) = %.6f" % (tie_exact, tie_ccm, tie_A2))
okB2 = abs(tie_exact / tie_ccm - 1) < 1e-3
ctrlB = abs(tie_exact / tie_A2 - 1) > 1e-2
print("  RESULT (B2): CCM's tie agrees with the exact spectrum: %s (ratio %.6f)" % ("PASS" if okB2 else "FAIL",
                                                                              tie_exact / tie_ccm))
print("  CONTROL (B2): A2's tie disagrees (ratio exact/A2 = %.4f): %s"
      % (tie_exact / tie_A2, "FAILS AS IT MUST" if ctrlB else "DID NOT FAIL (control broken)"))

# ---------------------------------------------------------------------- (C)
print("\n(C) A2's numbers under its own tie (reproduction control) and under CCM's tie")
MPl = 1.221e19           # A2 l.172 (non-reduced; A2's labelled anchor)
Lam = 7.445e14           # Lambda_det, A2 l.193
g = 0.664                # g4(M_KK) anchor of paper D l.585 (F0 = pi^2/(2 g^2))
F0 = PI * PI / (2 * g * g)
inv16piG = MPl ** 2 / (16 * PI)
for label, denom in (("A2 tie N_F f2 L^2/(12 pi^2)", 12 * PI * PI), ("CCM tie N_F f2 L^2/(24 pi^2)", 24 * PI * PI)):
    f2 = inv16piG * denom / (NF * Lam ** 2)
    F2 = 2 * f2
    r = F2 / F0
    mA = math.sqrt(r) * Lam
    print("  %-30s F2 = %.3e ; F2/F0 = %.3e ; (F2/F0) L^2 = %.2e GeV^2 ; m_A = %.3e GeV ; log10(m_A/5.61e9) = %.2f ;"
          " log10(m_A/L) = %.2f" % (label, F2, r, r * Lam ** 2, mA, math.log10(mA / 5.61e9), math.log10(mA / Lam)))
f2_A2 = inv16piG * 12 * PI * PI / (NF * Lam ** 2)
ctrlC = abs(2 * f2_A2 / 1.32e7 - 1) < 0.01 and abs((2 * f2_A2 / F0) / 1.18e6 - 1) < 0.01
print("  CONTROL (C): A2's own tie reproduces its printed F2 = 1.32e7 and F2/F0 = 1.18e6: %s"
      % ("PASS" if ctrlC else "FAIL"))
print("\nSUMMARY: A %s ; B1 %s ; B2 %s ; controls: A %s, B2 %s, C %s"
      % ("PASS" if allA else "FAIL", "PASS" if okB else "FAIL", "PASS" if okB2 else "FAIL",
         "failed as required" if ctrlA else "BROKEN", "failed as required" if ctrlB else "BROKEN",
         "reproduced" if ctrlC else "NOT reproduced"))
