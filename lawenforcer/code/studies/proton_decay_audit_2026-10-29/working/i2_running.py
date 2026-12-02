"""i2_running.py -- proton-decay audit (29 Oct 2026), links 1 and 2: m_R and the Pati-Salam running.

R1  m_R from an independent two-loop SM gauge RGE (audit_common.sm_rhs_indep), same Buttazzo MS-bar inputs at M_t
    (data); compared with the record's 4.517990e13 GeV.
R2  loop order: one-loop (independent RGE), two-loop (independent), three-loop (engine copy, loops=3).
R3  input variations (engine copy, two loops): alpha_s +- 0.0009, M_t +- 0.29, M_W +- 0.0133 -> m_R and M_U(K1, K2).
R4  independent PS two-loop running with the audit's coefficients: M_U and 1/alpha_U for every content, against the
    record's table (B2 of the 14-direction note).
R5  y_t switched off in the PS two-loop terms: effect on M_U.
R6  d ln M_U / d ln m_R (shift the matching scale by hand, re-run): how much an m_R error moves M_U.
"""
import math
import pathlib
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "record_copies"))
import audit_common as A  # noqa: E402
import pt_engine as E  # noqa: E402   (import-path-adapted copy; _deps not used)

sys.stdout.reconfigure(newline="\n")
PI = math.pi
MR_REC = 4.5179895474961922e13
REC_MU = {"K0": 1.319e15, "K1": 8.633e14, "K2": 1.353e15, "K3": 1.004e15, "K1+X1": 1.140e15, "K1+X2": 1.596e15,
          "K1+X3": 1.649e15, "K1+X4": 6.178e14, "K1+X5": 1.015e15, "K1+X6": 2.517e15, "K2+X1": 1.971e15,
          "K2+X2": 3.159e15, "K2+X3": 3.318e15, "K2+X4": 8.732e14, "K2+X5": 1.685e15, "K2+X6": 6.195e15}
REC_AINV = {"K0": 44.74, "K1": 40.72, "K2": 37.25, "K3": 37.76, "K1+X1": 40.50, "K1+X2": 40.24, "K1+X3": 40.22,
            "K1+X4": 40.51, "K1+X5": 40.04, "K1+X6": 39.89, "K2+X1": 36.61, "K2+X2": 35.80, "K2+X3": 35.71,
            "K2+X4": 37.47, "K2+X5": 36.23, "K2+X6": 34.64}


def sm_solution(rhs, y0, t0, loops):
    return solve_ivp(lambda t, y: rhs(t, y, loops=loops), (t0, math.log(1e17)), y0, method="DOP853", rtol=1e-11,
                     atol=1e-13, dense_output=True)


def m_R_of(sol):
    def f(t):
        g1, g2, g3 = sol.sol(t)[:3]
        return 1 / g1 ** 2 - (0.6 / g2 ** 2 + 0.4 / g3 ** 2)
    tR = brentq(f, math.log(1e11), math.log(1e16), xtol=1e-12)
    return tR, sol.sol(tR)


def crossing(tR, gR3, gR2, ytR, scalars, loops=2, yuk=True):
    b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, scalars))

    def ev(t, y, *a):
        return y[0] - y[1]
    ev.terminal = True
    sol = solve_ivp(A.ps_rhs_indep, (tR, math.log(2.435e18)), [gR3, gR2, gR2, ytR], args=(b, B, loops, yuk),
                    method="DOP853", rtol=1e-11, atol=1e-13, events=[ev], dense_output=True)
    tU = sol.t_events[0][0]
    gU = sol.y_events[0][0][0]
    return dict(MU=math.exp(tU), aU=gU * gU / (4 * PI), tU=tU, sol=sol, b=b)


I = E.INPUTS
cp = E.buttazzo_couplings(I["Mt"], I["Mh"], I["alphas"], I["MW"])
t0 = math.log(I["Mt"])

print("=" * 110)
print("R1/R2  m_R from the parity matching, independent SM RGE (gauge two-loop + y_t), and loop order")
y0i = [cp["g1"], cp["g2"], cp["g3"], cp["yt"]]
res = {}
for loops in (1, 2):
    s = sm_solution(A.sm_rhs_indep, y0i, t0, loops)
    tR, yR = m_R_of(s)
    res[loops] = (tR, yR)
    print(f"  independent, {loops}-loop: m_R = {math.exp(tR):.6e} GeV (ratio to record {math.exp(tR) / MR_REC:.4f});"
          f" 1/alpha_1,2,3 = {4 * PI / yR[0] ** 2:.4f}, {4 * PI / yR[1] ** 2:.4f}, {4 * PI / yR[2] ** 2:.4f}")
for loops in (2, 3):
    s = sm_solution(E.sm_rhs, [cp["g1"], cp["g2"], cp["g3"], cp["yt"], cp["lam"]], t0, loops)
    tR, yR = m_R_of(s)
    print(f"  engine copy, {loops}-loop: m_R = {math.exp(tR):.6e} GeV (ratio to record {math.exp(tR) / MR_REC:.4f})")
eng2 = sm_solution(E.sm_rhs, [cp["g1"], cp["g2"], cp["g3"], cp["yt"], cp["lam"]], t0, 2)
tR0, yR0 = m_R_of(eng2)
f_slope = None
h = 1e-3
fp = (lambda t: 1 / eng2.sol(t)[0] ** 2 - 0.6 / eng2.sol(t)[1] ** 2 - 0.4 / eng2.sol(t)[2] ** 2)
f_slope = (fp(tR0 + h) - fp(tR0 - h)) / (2 * h) * 4 * PI
print(f"  slope of f = 1/alpha_1 - 0.6/alpha_2 - 0.4/alpha_3 at m_R: {f_slope:.4f} per e-fold "
      f"(one loop: -(41/10 + 0.6*19/6 + 0.4*7)/(2 pi) = {-(4.1 + 1.9 + 2.8) / (2 * PI):.4f})")
print(f"  => an error delta f in the matching moves ln m_R by delta f / {abs(f_slope):.2f}")

print("=" * 110)
print("R3  input variations (engine copy, two loops): m_R and M_U for K1, K2")


def full_chain(Mt=I["Mt"], al=I["alphas"], MW=I["MW"], Mh=I["Mh"], contents=("K1", "K2"), shift_lnmR=0.0):
    c = E.buttazzo_couplings(Mt, Mh, al, MW)
    s = sm_solution(E.sm_rhs, [c["g1"], c["g2"], c["g3"], c["yt"], c["lam"]], math.log(Mt), 2)
    tR, yR = m_R_of(s)
    tR = tR + shift_lnmR
    yR = s.sol(tR)
    out = {"mR": math.exp(tR)}
    for k in contents:
        out[k] = crossing(tR, yR[2], yR[1], yR[3], A.BASE[k])["MU"]
    return out


base = full_chain()
print(f"  central: m_R = {base['mR']:.4e}, M_U(K1) = {base['K1']:.4e}, M_U(K2) = {base['K2']:.4e}")
for lab, kw in [("alpha_s + 0.0009", dict(al=I["alphas"] + 0.0009)), ("alpha_s - 0.0009", dict(al=I["alphas"] - 0.0009)),
                ("M_t + 0.29", dict(Mt=I["Mt"] + 0.29)), ("M_t - 0.29", dict(Mt=I["Mt"] - 0.29)),
                ("M_W + 0.0133", dict(MW=I["MW"] + 0.0133)), ("M_W - 0.0133", dict(MW=I["MW"] - 0.0133))]:
    r = full_chain(**kw)
    print(f"  {lab:17s}: m_R x {r['mR'] / base['mR']:.4f}, M_U(K1) x {r['K1'] / base['K1']:.4f}, "
          f"M_U(K2) x {r['K2'] / base['K2']:.4f}")

print("=" * 110)
print("R4  independent PS two-loop running (audit coefficients, audit RGE) from the engine's SM couplings at m_R")
print(f"  {'content':8s} {'b_L-b_4':>8s} {'M_U audit':>11s} {'M_U record':>11s} {'ratio':>7s} {'1/a_U audit':>11s} "
      f"{'record':>7s} {'M_U no y_t':>11s}")
gR3, gR2, ytR = yR0[2], yR0[1], yR0[3]
worst = 0.0
for name, sc in A.contents().items():
    r = crossing(tR0, gR3, gR2, ytR, sc)
    r0 = crossing(tR0, gR3, gR2, ytR, sc, yuk=False)
    worst = max(worst, abs(r["MU"] / REC_MU[name] - 1))
    print(f"  {name:8s} {r['b'][1] - r['b'][0]:8.4f} {r['MU']:11.4e} {REC_MU[name]:11.4e} {r['MU'] / REC_MU[name]:7.4f} "
          f"{1 / r['aU']:11.3f} {REC_AINV[name]:7.2f} {r0['MU']:11.4e}")
print(f"  largest |M_U audit / record - 1| = {worst:.1e} (record table is rounded to 4 figures)")

print("=" * 110)
print("R6  d ln M_U / d ln m_R at fixed SM couplings (matching scale moved by hand by +-ln 2)")
for k in ("K1", "K2", "K2+X6"):
    vals = {}
    for sh in (-math.log(2), 0.0, math.log(2)):
        tR = tR0 + sh
        y = eng2.sol(tR)
        vals[sh] = crossing(tR, y[2], y[1], y[3], A.contents()[k])["MU"]
    d = (math.log(vals[math.log(2)]) - math.log(vals[-math.log(2)])) / (2 * math.log(2))
    print(f"  {k:6s}: M_U(m_R/2) = {vals[-math.log(2)]:.3e}, M_U(m_R) = {vals[0.0]:.3e}, M_U(2 m_R) = "
          f"{vals[math.log(2)]:.3e};  d ln M_U / d ln m_R = {d:.3f}")
