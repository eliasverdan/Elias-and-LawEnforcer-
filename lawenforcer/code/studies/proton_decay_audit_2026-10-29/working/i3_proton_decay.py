"""i3_proton_decay.py -- proton-decay audit (29 Oct 2026), link 4: the p -> e+ pi0 rate and the bound M_*.

Independent rate (derivation in NOTE.md, section 4):
  Gamma = m_p/(32 pi) (1 - m_pi^2/m_p^2)^2 A_L^2 |W0|^2 (g_U^2/M_X^2)^2 sum_ch A_SD,ch^2 A_PS^2 |c_ch|^2
  - lattice convention of Aoki et al. (2017) and Yoo et al. (2022): Gamma = m_N/(32 pi)[1-(m_pi/m_N)^2]^2|sum C W0|^2,
    W0 = <pi0|(ud)_R u_L|p> at mu = 2 GeV (MS-bar);
  - X, Y exchange: k1^2 = g^2/(2 M_X^2) multiplies (u^c+ sigma Q)(e^c+ sigma Q) and (u^c+ sigma Q)(d^c+ sigma L);
    the Fierz identity (chi+ sigmabar psi)(eta+ sigmabar xi) = 2 (chi+ eta+)(psi xi) and the SU(2) contraction give
    lattice-basis coefficients C(e^c) = (g^2/M_X^2)(1 + |V_ud|^2) and C(e) = (g^2/M_X^2)(1 + [M_X^2/M_X'^2]|V_ud|^2);
    SO(10)'s X', Y' (the (3,2)_1/6 half of the (6,2,2)) have M_X' = M_X when the 54 breaks SO(10) -> PS;
  - running: A_L (QCD, M_Z -> 2 GeV), A_SD (SM, M_Z -> m_R; gamma = (gamma_1, 9/2, 4) with gamma_1 = 23/10 for the
    e^c operator (QQ)(u^c e^c)+ and 11/10 for the e operator (QL)(u^c d^c)+, GUT-normalised alpha_1), A_PS (m_R -> M_X;
    one PS operator eps(F_L F_L)(F^c+ F^c+), gamma = (15/2, 9/2, 9/2) for (SU(4), SU(2)_L, SU(2)_R)), all integrated
    along the two-loop gauge trajectories (one-loop anomalous dimensions; two-loop QCD below M_Z as a variant).
Compared with the record's "7 Oct formula" (minimal_rep_2026-10/screen_quick_checks.py, used in so10_unification_check):
  Gamma_rec = m_p/(32 pi f_pi^2) alpha_H^2 A_R^2 (1+D+F)^2 k1^4 [1 + (1 + V_ud^2)^2],  A_R = 2.5.
"""
import math
import pathlib
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "record_copies"))
import audit_common as A  # noqa: E402
import pt_engine as E  # noqa: E402

sys.stdout.reconfigure(newline="\n")
PI = math.pi
HBAR, YR = 6.582119569e-25, 3.15576e7
MP, MPI0, VUD, MZ, MB = 0.938272, 0.134977, 0.97367, 91.1876, 4.18
BOUND_SK, HK90, HK3S = 2.4e34, 7.8e34, 6.3e34
W0 = {"2022 (Yoo et al., physical point)": (0.159 / math.sqrt(2), math.sqrt(0.015 ** 2 + 0.020 ** 2 + 0.025 ** 2) / math.sqrt(2)),
      "2017 (Aoki et al.)": (0.131, math.sqrt(0.004 ** 2 + 0.013 ** 2))}

# ---------------------------------------------------------------------------------------------- QCD below M_Z: A_L


def alpha_s_run(mu_hi, a_hi, mu_lo, nf):
    b0, b1 = 11 - 2 * nf / 3, 102 - 38 * nf / 3
    s = solve_ivp(lambda t, a: [-b0 / (2 * PI) * a[0] ** 2 - b1 / (8 * PI * PI) * a[0] ** 3],
                  (math.log(mu_hi), math.log(mu_lo)), [a_hi], rtol=1e-12, atol=1e-14, dense_output=True)
    return s


def A_long(two_loop_gamma=False, delta=0.0, alphas=0.1180, mu=2.0):
    lnA = 0.0
    s5 = alpha_s_run(MZ, alphas, MB, 5)
    a_mb = s5.y[0, -1]
    s4 = alpha_s_run(MB, a_mb, mu, 4)
    for s, nf, lo, hi in ((s5, 5, MB, MZ), (s4, 4, mu, MB)):
        g2 = 14 / 3 + 4 * nf / 9 + delta

        def integrand(t):
            a = s.sol(t)[0] / (4 * PI)
            return 4 * a + (g2 * a * a if two_loop_gamma else 0.0)
        lnA += quad(integrand, math.log(lo), math.log(hi), epsabs=1e-12)[0]
    return math.exp(lnA), s4.y[0, -1]


AL1, as2 = A_long()
AL2a, _ = A_long(True, 0.0)
AL2b, _ = A_long(True, -10 / 3)
print("=" * 110)
print(f"A_L (M_Z -> 2 GeV): one-loop gamma {AL1:.4f}; two-loop gamma {AL2a:.4f} (Delta = 0), {AL2b:.4f} "
      f"(Delta = -10/3); alpha_s(2 GeV) = {as2:.4f}")
A_L = AL1

# ---------------------------------------------------------------------------------------------- SM and PS trajectories
I = E.INPUTS
cp = E.buttazzo_couplings(I["Mt"], I["Mh"], I["alphas"], I["MW"])
y0 = [cp["g1"], cp["g2"], cp["g3"], cp["yt"], cp["lam"]]
t0 = math.log(I["Mt"])
up = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (t0, math.log(1e17)), y0, method="DOP853", rtol=1e-11,
               atol=1e-13, dense_output=True)
dn = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (t0, math.log(MZ)), y0, method="DOP853", rtol=1e-11,
               atol=1e-13, dense_output=True)


def sm_g(t):
    return up.sol(t) if t >= t0 else dn.sol(t)


tR = brentq(lambda t: 1 / sm_g(t)[0] ** 2 - 0.6 / sm_g(t)[1] ** 2 - 0.4 / sm_g(t)[2] ** 2, math.log(1e11),
            math.log(1e16), xtol=1e-12)
mR = math.exp(tR)
yR = sm_g(tR)


def sm_int(i, lo, hi):
    return quad(lambda t: sm_g(t)[i] ** 2 / (4 * PI), lo, hi, epsabs=1e-12, limit=200)[0]


I1, I2, I3 = (sm_int(i, math.log(MZ), tR) for i in range(3))
ASD = {"e^c": math.exp((23 / 10 * I1 + 9 / 2 * I2 + 4 * I3) / (4 * PI)),
       "e": math.exp((11 / 10 * I1 + 9 / 2 * I2 + 4 * I3) / (4 * PI))}
print(f"m_R = {mR:.6e} GeV; A_SD(SM, M_Z -> m_R): e^c {ASD['e^c']:.4f}, e {ASD['e']:.4f}  "
      f"(SU(3), SU(2), U(1) factors for e^c: {math.exp(4 * I3 / (4 * PI)):.4f}, {math.exp(4.5 * I2 / (4 * PI)):.4f}, "
      f"{math.exp(2.3 * I1 / (4 * PI)):.4f})")


def ps_traj(scalars):
    b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, scalars))

    def ev(t, y, *a):
        return y[0] - y[1]
    ev.terminal = True
    s = solve_ivp(A.ps_rhs_indep, (tR, math.log(2.435e18)), [yR[2], yR[1], yR[1], yR[3]], args=(b, B, 2, True),
                  method="DOP853", rtol=1e-11, atol=1e-13, events=[ev], dense_output=True)
    tU = s.t_events[0][0]
    gU = s.y_events[0][0][0]
    i4 = quad(lambda t: s.sol(t)[0] ** 2 / (4 * PI), tR, tU, limit=200)[0]
    iL = quad(lambda t: s.sol(t)[1] ** 2 / (4 * PI), tR, tU, limit=200)[0]
    aps = math.exp((15 / 2 * i4 + 9 / 2 * iL + 9 / 2 * iL) / (4 * PI))
    return dict(MU=math.exp(tU), aU=gU * gU / (4 * PI), APS=aps)


# ---------------------------------------------------------------------------------------------- rates


def gamma_audit(MX, aU, APS, w0, so10=True, AL=None):
    AL = A_L if AL is None else AL
    g2M2 = 4 * PI * aU / MX ** 2
    c_ec = 1 + VUD ** 2
    c_e = (1 + VUD ** 2) if so10 else 1.0
    br = (ASD["e^c"] * c_ec) ** 2 + (ASD["e"] * c_e) ** 2
    return MP / (32 * PI) * (1 - (MPI0 / MP) ** 2) ** 2 * AL ** 2 * w0 ** 2 * g2M2 ** 2 * APS ** 2 * br


def tau_yr(G):
    return HBAR / G / YR


def gamma_record(MX, aU):
    mp, fpi, alphaH, AR, DF, Vud = 0.938, 0.130, 0.0144, 2.5, 1.267, 0.974
    k = 4 * PI * aU / (2 * MX ** 2)
    return mp / (32 * PI * fpi ** 2) * alphaH ** 2 * AR ** 2 * (1 + DF) ** 2 * k ** 2 * (1 + (1 + Vud ** 2) ** 2)


def mstar(gfun, bound=BOUND_SK):
    return 1e16 * (bound / tau_yr(gfun(1e16))) ** 0.25


print("=" * 110)
print("Decomposition of audit / record rate at equal (M_X, alpha_U), K2 + X6 running factors:")
r = ps_traj(A.contents()["K2+X6"])
w22 = W0["2022 (Yoo et al., physical point)"][0]
w17 = W0["2017 (Aoki et al.)"][0]
Weff = 0.0144 * 2.267 / 0.130
fac = {
    "phase space (1 - m_pi^2/m_p^2)^2": (1 - (MPI0 / MP) ** 2) ** 2,
    "W0^2: direct lattice 2022 / record's effective alpha_H(1+D+F)/f_pi = 0.2511": (w22 / Weff) ** 2,
    "Fierz + SU(2) contraction (lattice-basis C = 2 k1^2 (...)): x4": 4.0,
    "SO(10) X',Y' at M_X' = M_X: [2(1+V^2)^2]/[1+(1+V^2)^2]": 2 * (1 + VUD ** 2) ** 2 / (1 + (1 + VUD ** 2) ** 2),
    "running: <A^2>_channels / 2.5^2": (A_L ** 2 * r["APS"] ** 2 * ((ASD["e^c"] * (1 + VUD ** 2)) ** 2 + (ASD["e"] * (1 + VUD ** 2)) ** 2)
                                       / (2 * (1 + VUD ** 2) ** 2)) / 2.5 ** 2,
    "V_ud 0.97367 vs 0.974, m_p digits": 1.0,
}
prod = 1.0
for k, v in fac.items():
    prod *= v
    print(f"  {k:78s} {v:8.4f}")
direct = gamma_audit(r["MU"], r["aU"], r["APS"], w22) / gamma_record(r["MU"], r["aU"])
print(f"  product {prod:.4f}; direct ratio {direct:.4f}; => M_* scales by {direct ** 0.25:.4f} (2022 W0), "
      f"{(direct * (w17 / w22) ** 2) ** 0.25:.4f} (2017 W0)")
print(f"  running factors for K2+X6: A_L = {A_L:.4f}, A_SD = {ASD['e^c']:.4f} / {ASD['e']:.4f}, A_PS = {r['APS']:.4f}; "
      f"total A = {A_L * ASD['e^c'] * r['APS']:.3f} (e^c), {A_L * ASD['e'] * r['APS']:.3f} (e); record A_R = 2.5")

print("=" * 110)
print(f"M_* (tau = {BOUND_SK:.1e} yr, Super-K 2020) per content: record formula vs audit (2022 and 2017 W0)")
print(f"  {'content':8s} {'M_U':>10s} {'1/a_U':>6s} {'A_PS':>6s} {'M*_rec':>10s} {'M_U/M*':>7s} {'M*_22':>10s} "
      f"{'M_U/M*':>7s} {'+-':>5s} {'M*_17':>10s} {'M_U/M*':>7s} {'tau_22(M_U)':>11s}  label(2022)  label(2017)")
rows = {}
for name, sc in A.contents().items():
    r = ps_traj(sc)
    ms_rec = mstar(lambda M: gamma_record(M, r["aU"]))
    ms22 = mstar(lambda M: gamma_audit(M, r["aU"], r["APS"], w22))
    ms17 = mstar(lambda M: gamma_audit(M, r["aU"], r["APS"], w17))
    relerr = 0.25 * math.sqrt((2 * W0["2022 (Yoo et al., physical point)"][1] / w22) ** 2 + (2 * 0.03) ** 2 + (2 * 0.05) ** 2)
    tau22 = tau_yr(gamma_audit(r["MU"], r["aU"], r["APS"], w22))

    def lab(x):
        return "CLEARS" if x >= 2 else ("MARGINAL" if x >= 1 else "EXCLUDED")
    rows[name] = (r, ms22, ms17)
    print(f"  {name:8s} {r['MU']:10.3e} {1 / r['aU']:6.2f} {r['APS']:6.3f} {ms_rec:10.3e} {r['MU'] / ms_rec:7.3f} "
          f"{ms22:10.3e} {r['MU'] / ms22:7.3f} {relerr * 100:4.0f}% {ms17:10.3e} {r['MU'] / ms17:7.3f} {tau22:11.2e}  "
          f"{lab(r['MU'] / ms22):11s}  {lab(r['MU'] / ms17)}")
print("  (+- = 1-sigma relative uncertainty of M_*: W0 2022 total error, A_L 3 %, A_SD/A_PS 5 %, in quadrature, /4)")

print("=" * 110)
print("Variants for K2 + X6 (the record's only MARGINAL content)")
r, ms22, ms17 = rows["K2+X6"]
for lab_, kw in [("SU(5)-only bracket (no X')", dict(so10=False)), ("A_L two-loop gamma, Delta = 0", dict(AL=AL2a)),
                 ("A_L two-loop gamma, Delta = -10/3", dict(AL=AL2b))]:
    ms = mstar(lambda M: gamma_audit(M, r["aU"], r["APS"], w22, **kw))
    print(f"  {lab_:36s}: M_* = {ms:.3e}, M_U/M_* = {r['MU'] / ms:.3f}")
ms_hk90 = mstar(lambda M: gamma_audit(M, r["aU"], r["APS"], w22), bound=HK90)
ms_hk3 = mstar(lambda M: gamma_audit(M, r["aU"], r["APS"], w22), bound=HK3S)
print(f"  Hyper-K (1 tank, 10 yr, 1.9 Mt yr): 90% CL sensitivity {HK90:.1e} yr <-> M_X = {ms_hk90:.3e}; "
      f"3 sigma discovery {HK3S:.1e} yr <-> M_X = {ms_hk3:.3e}")
print(f"  predicted tau(p -> e+ pi0) at K2+X6's M_U: {tau_yr(gamma_audit(r['MU'], r['aU'], r['APS'], w22)):.2e} yr (2022 W0), "
      f"{tau_yr(gamma_audit(r['MU'], r['aU'], r['APS'], w17)):.2e} yr (2017 W0); record 5.3e34")
print(f"  the record's clears-by-2 rule would need M_U >= {2 * ms22:.2e} (2022) for CLEARS")
