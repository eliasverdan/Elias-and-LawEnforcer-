"""V2 item 1 (U3-a): the Einstein-Hilbert coefficient of Tr g(D^2/Lambda^2) for M x F.

Independent of Ub's S^4 check: uses the exact Dirac spectrum of S^3 x R (per unit length of R),
a finite part with D_F^2 = m^2 on an N_F-dimensional H_F, and three cutoffs written as Laplace
transforms g(u) = int phi(s) exp(-s u) ds, so Tr g = int phi(s) HeatTrace(s/Lambda^2) ds exactly.

Convention-free test: R_coef / Q_coef, where
   R_coef = 1/(16 pi G)   (the action contains -(1/16 pi G) int R sqrt g),
   Q_coef = coefficient of -tr D_F^2 in the potential (per unit 4-volume),
both read off the SAME computed Lambda^2 term. Gilkey/CCM predict R_coef/Q_coef = N_F/12.
A2's eq. (V) (Q = F2 L^2/4pi^2) with eq. (tie) (1/16piG = N_F (F2/2) L^2/12pi^2) implies N_F/6.

Controls (must FAIL): (i) A2's ratio N_F/6; (ii) a scalar Laplacian spectrum (E = 0) in place of the
Dirac one; (iii) A2's printed numbers must be reproduced from A2's own tie (positive control).
"""
import math
import numpy as np
from scipy import integrate

PI = math.pi
out = []


def p(s=""):
    print(s)
    out.append(s)


r = 1.0          # S^3 radius
NF = 2           # finite Hilbert space dimension used numerically (result is per N_F)
VOL3 = 2 * PI**2 * r**3
RSC = 6.0 / r**2


def heat_S3_dirac(t, nmax=4000):
    # D_3^2 eigenvalues (n+3/2)^2/r^2, multiplicity 2(n+1)(n+2) per 2-spinor; x2 for 4-spinors
    n = np.arange(nmax)
    lam2 = (n + 1.5) ** 2 / r**2
    mult = 4.0 * (n + 1) * (n + 2)
    return np.sum(mult * np.exp(-t * lam2))


def heat_S3_scalar_control(t, nmax=4000):
    # CONTROL: scalar Laplacian on S^3: eigenvalues l(l+2)/r^2, multiplicity (l+1)^2; x4 to match tr 1 = 4
    l = np.arange(nmax)
    lam2 = l * (l + 2) / r**2
    mult = 4.0 * (l + 1) ** 2
    return np.sum(mult * np.exp(-t * lam2))


def heat_total(t, m, heat3):
    # 4d heat trace per unit length of R: (S^3 part) x (R part = 1/sqrt(4 pi t)) x N_F x exp(-t m^2)
    return NF * math.exp(-t * m * m) * heat3(t) / math.sqrt(4 * PI * t)


# cutoffs as Laplace transforms: (name, phi(s), F2 = int g du = int phi/s, F4 = int u g du = int phi/s^2)
cutoffs = [
    ("exp(-u)", None, 1.0, 1.0),
    ("(1+u)^-4", lambda s: s**3 * math.exp(-s) / 6.0, 1.0 / 3.0, 1.0 / 6.0),
    ("0.3exp(-u/2)+0.7exp(-2u)", None, 0.3 * 2 + 0.7 * 0.5, 0.3 * 4 + 0.7 * 0.25),
]


def spectral_action(Lam, m, cut, heat3):
    name, phi, F2, F4 = cut
    if name == "exp(-u)":
        return heat_total(1.0 / Lam**2, m, heat3)
    if name.startswith("0.3"):
        return 0.3 * heat_total(0.5 / Lam**2, m, heat3) + 0.7 * heat_total(2.0 / Lam**2, m, heat3)
    f = lambda s: phi(s) * heat_total(s / Lam**2, m, heat3)
    val, err = integrate.quad(f, 0, 80, limit=400, epsabs=0, epsrel=1e-12)
    return val


def lam2_coefficient(m, cut, heat3):
    # fit S(L)/L^4 = A + B x + C x^2 + D x^3 + E x^4, x = 1/L^2; return B (the Lambda^2 coefficient)
    Ls = np.array([12.0, 15.0, 18.0, 22.0, 27.0, 33.0, 40.0, 50.0])
    ys = np.array([spectral_action(L, m, cut, heat3) / L**4 for L in Ls])
    xs = 1.0 / Ls**2
    V = np.vander(xs, 6, increasing=True)
    coef, *_ = np.linalg.lstsq(V, ys, rcond=None)
    return coef[0], coef[1]


p("V2 item 1: EH coefficient of Tr g(D^2/Lambda^2) on S^3(r=1) x R, N_F = %d, per unit length" % NF)
p("Prediction (Gilkey a2, E = -R/4 - D_F^2):  Lambda^2-term = -F2 * Vol3 * N_F/(16 pi^2) * (R/3 + 4 m^2)")
p("  => 1/(16 pi G) = N_F F2 L^2/(48 pi^2);  Q (coef of -tr D_F^2) = F2 L^2/(4 pi^2);  ratio = N_F/12")
p("")
results = {}
for heat3, label in [(heat_S3_dirac, "Dirac"), (heat_S3_scalar_control, "scalar-CONTROL")]:
    for cut in cutoffs:
        name, phi, F2, F4 = cut
        A0, B0 = lam2_coefficient(0.0, cut, heat3)
        A1, B1 = lam2_coefficient(0.7, cut, heat3)
        A2_, B2 = lam2_coefficient(1.1, cut, heat3)
        # B(m) = b0 + b1 m^2 ; b1 from two m values, check linearity with the third
        b1 = (B1 - B0) / 0.49
        lin_res = (B2 - B0) / 1.21 - b1
        b0 = B0
        # per unit 4-volume: divide by Vol3 (per unit length already)
        R_coef = -b0 / (VOL3 * RSC)          # 1/(16 pi G) = -(coef of R)/(R vol)
        Q_coef = -b1 / (VOL3 * NF)           # coefficient of -tr D_F^2, tr D_F^2 = N_F m^2
        ratio = R_coef / Q_coef
        A_pred = F4 * NF * 4 * VOL3 / (16 * PI**2)
        results[(label, name)] = ratio
        p("[%s] cutoff %-26s A/A_pred = %.6f   R_coef/(N_F F2/48pi^2) = %.6f   Q_coef/(F2/4pi^2) = %.6f"
          % (label, name, A0 / A_pred, R_coef / (NF * F2 / (48 * PI**2)), Q_coef / (F2 / (4 * PI**2))))
        p("      ratio R_coef/Q_coef = %.6f ; N_F/12 = %.6f (correct) ; N_F/6 = %.6f (A2) ; linearity resid %.1e"
          % (ratio, NF / 12, NF / 6, lin_res))
p("")
ok_dirac = all(abs(results[("Dirac", c[0])] / (NF / 12) - 1) < 1e-4 for c in cutoffs)
ctrl_A2 = all(abs(results[("Dirac", c[0])] / (NF / 6) - 1) < 1e-4 for c in cutoffs)
ctrl_scalar = all(abs(results[("scalar-CONTROL", c[0])] / (NF / 12) - 1) < 1e-4 for c in cutoffs)
p("CHECK  Dirac ratio = N_F/12 for all three cutoffs ........ %s" % ("PASS" if ok_dirac else "FAIL"))
p("CONTROL A2's N_F/6 accepted? (must be NO) ................. %s" % ("YES -> BAD" if ctrl_A2 else "NO (control fails as required)"))
p("CONTROL scalar spectrum gives N_F/12? (must be NO) ........ %s" % ("YES -> BAD" if ctrl_scalar else "NO (control fails as required)"))
p("")

# ------------------------------------------------------------------ CCM cross-check (text of hep-th/0610241)
# (1.3) Tr f(D/Lambda), f_k = int f(v) v^{k-1} dv; (3.41) coef of int R sqrt g: (96 f2 L^2 - f0 c)/(24 pi^2);
# (4.12) 1/kappa0^2 = (96 f2 L^2 - f0 c)/(12 pi^2); (4.11) action contains (1/(2 kappa0^2)) R; (5.35) 1/(16 pi G).
# D-argument f2 -> D^2-argument moment F2 = int g(u) du = 2 f2 (g(v^2) = f(v)).
f2_ccm = 1.0
F2_from_ccm = 2 * f2_ccm
coef_341 = 96 * f2_ccm / (24 * PI**2)
mine = 96 * F2_from_ccm / (48 * PI**2)
p("CCM (3.41) coefficient 96 f2/(24pi^2) = %.6f ; this script's N_F F2/(48 pi^2) with F2 = 2 f2: %.6f -> %s"
  % (coef_341, mine, "AGREE" if abs(coef_341 / mine - 1) < 1e-12 else "DISAGREE"))
p("CCM 1/kappa0^2 = 96 f2/(12pi^2) = %.6f = 2 x (3.41) coefficient; A2's tie N_F f2/(12 pi^2) = %.6f = 1/kappa0^2"
  % (96 * f2_ccm / (12 * PI**2), 96 * f2_ccm / (12 * PI**2)))
p("")

# ------------------------------------------------------------------ A2 numbers (script 425 anchors)
G4L, LAM, MKK, MPL, N = 0.664, 7.445e14, 5.61e9, 1.221e19, 96
F0 = PI**2 / (2 * G4L**2)
inv16piG = MPL**2 / (16 * PI)
weld_hi = 3.95 * MKK
for label, denom in [("A2 tie (12 pi^2) [positive control: must reproduce A2]", 12 * PI**2),
                     ("corrected tie (24 pi^2)", 24 * PI**2)]:
    f2L2 = inv16piG * denom / N
    F2 = 2 * f2L2 / LAM**2
    mu = F2 / F0 * LAM**2
    mA = math.sqrt(F2 / F0) * LAM
    p(label)
    p("   F2 = %.4e  F2/F0 = %.4e  (F2/F0)L^2 = %.4e GeV^2  m_A = %.4e GeV" % (F2, F2 / F0, mu, mA))
    p("   orders: m_A/M_KK %.2f ; m_A/weld_top %.2f ; m_A/Lambda %.2f ; m^2 gap vs M_KK^2 %.2f ;"
      " 10^3-slop margin vs weld top %.2f"
      % (math.log10(mA / MKK), math.log10(mA / weld_hi), math.log10(mA / LAM),
         math.log10(mu / MKK**2), math.log10(mA / math.sqrt(1e3) / weld_hi)))
p("A2 printed: F2 = 1.32e7, F2/F0 = 1.18e6, (F2/F0)L^2 = 6.5e35, m_A = 8.09e17, 8.2 / 7.6 / 3.0 orders,"
  " 16.3 orders in m^2, '>= 5.6 orders' under 10^3 slop")

with open(__file__.replace(".py", "_output.txt"), "w") as fh:
    fh.write("\n".join(out) + "\n")
