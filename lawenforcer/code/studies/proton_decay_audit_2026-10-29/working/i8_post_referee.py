"""i8_post_referee.py -- proton-decay audit (29 Oct 2026, post-referee): the author's own checks of the referee's new
numbers (referee.txt M1, S3, S4, S5, m6, m7).  Written afresh; nothing imported from referee_checks/.

P1  (M1) D-even, PS-invariant quadratic forms on so(10) at Phi0 = diag(a 1_6, -b 1_4): block coefficients
    (so(6), so(4), X) of tr(F^T F), tr(F^T S F), tr(F^T S F S), tr(F^T Phi^-1 F Phi), S = sign Phi.  The X coefficient
    f_X is a third independent number; and alpha tr(F^T F) + beta tr(F^T S F S) gives f_X/fbar = (1 - r)/(1 + r),
    r = beta/alpha (r = -0.89 -> 17.2).
P2  (M1) f_X/fbar needed at c' = 0: tau ~ (f_X/fbar)^2 at fixed M_X and alpha, so f_X/fbar = (M_*/M_U)^2.
P3  (S3) the dimension-5 scale equivalent at the vacuum to the c' split: c'(f6 - f4 part) = c (a+b)/(2M) with
    M_X = g (a+b)  ->  M = M_X / (2 g c') for c = 1.
P4  (S4) the 54 remnants with L3's cubic P = 4 c4 (phi - a)(phi - r2)(phi + b): m^2(20') = 4 c4 x M_X^2/g^2,
    m^2(1,3,3) = 4 c4 (1 - x) M_X^2/g^2, x = (a - r2)/(a + b); plus L3's one-loop floors 12 and 18 g^2 M_X^2/16pi^2.
    The record-style crossing with the threshold Delta_4L (two-loop PS running, as in i4 T3) for K1 and K2; the corner
    (20' at M_X/5, (1,3,3) at 5 M_X) expressed in (c4, x).
P5  (S5) L3 measured by the running: m^2_20'(mu) = F (1 + 3 ln(M_X^2/mu^2)), F = 12 g^2 M_X^2/16pi^2, so
    dm^2/dln mu = -6 F per e-fold; the tuning ratios 6 x (record's 90) and 6 x (audit's 402); the sign at Mbar_Pl.
P6  (m6) colour-triplet scalar exchange at M_T = m_R against the gauge amplitude at K2 + X6.
P7  (m7) K2's needed factor when A_PS is evaluated self-consistently at the raised M_X.
"""
import itertools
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
rng = np.random.default_rng(2910202608)

# ---------------------------------------------------------------------------------------------- P1
print("=" * 110)
print("P1  quadratic forms on so(10) at Phi0 = diag(a 1_6, -b 1_4), a = 1.1, b = 0.6: block coefficients")
a_, b_ = 1.1, 0.6
Phi0 = np.diag([a_] * 6 + [-b_] * 4)
S = np.diag([1.0] * 6 + [-1.0] * 4)
Pinv = np.linalg.inv(Phi0)
gens = {"so(6)": [], "so(4)": [], "X": []}
for i, j in itertools.combinations(range(10), 2):
    T = np.zeros((10, 10)); T[i, j], T[j, i] = 1 / math.sqrt(2), -1 / math.sqrt(2)
    key = "so(6)" if j < 6 else ("so(4)" if i >= 6 else "X")
    gens[key].append(T)
forms = {"tr(F^T F)": lambda F: np.trace(F.T @ F),
         "tr(F^T S F)   [c' term]": lambda F: np.trace(F.T @ S @ F),
         "tr(F^T S F S) [beta term]": lambda F: np.trace(F.T @ S @ F @ S),
         "tr(F^T Phi^-1 F Phi) [DeWitt]": lambda F: np.trace(F.T @ Pinv @ F @ Phi0)}
for name, fn in forms.items():
    vals = []
    for key in ("so(6)", "so(4)", "X"):
        v = [fn(T) / np.trace(T.T @ T) for T in gens[key]]
        assert np.ptp(v) < 1e-12, (name, key)
        vals.append(v[0])
    print(f"  {name:32s} so(6) {vals[0]:+.4f}  so(4) {vals[1]:+.4f}  X {vals[2]:+.4f}")
print(f"  analytic DeWitt X entry -(a/b + b/a)/2 = {-(a_ / b_ + b_ / a_) / 2:+.4f}")
r = -0.89
print(f"  alpha tr(F^T F) + beta tr(F^T S F S), beta/alpha = {r}: f6 = f4 = 1 + r, f_X = 1 - r -> f_X/fbar = "
      f"{(1 - r) / (1 + r):.1f}  (healthy: f6, f4, f_X > 0 for |r| < 1)")

# ---------------------------------------------------------------------------------------------- P2, P3
print("=" * 110)
print("P2/P3  f_X/fbar needed at c' = 0, and the dimension-5 scale equivalent to c' (M = M_X/(2 g c'), c = 1)")
I3 = {"K0": (1.319e15, 5.123e15, 5.530e15, 0.0175), "K1": (8.633e14, 5.347e15, 5.772e15, 0.0307),
      "K2": (1.353e15, 5.645e15, 6.093e15, 0.0238), "K3": (1.004e15, 5.577e15, 6.020e15, 0.0311),
      "K2+X3": (3.318e15, 5.861e15, 6.327e15, 0.0076)}          # (M_U, M_*2022, M_*2017, c') from i3 and i7
cpl = E.buttazzo_couplings(E.INPUTS["Mt"], E.INPUTS["Mh"], E.INPUTS["alphas"], E.INPUTS["MW"])
up = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (math.log(E.INPUTS["Mt"]), math.log(1e17)),
               [cpl["g1"], cpl["g2"], cpl["g3"], cpl["yt"], cpl["lam"]], method="DOP853", rtol=1e-11, atol=1e-13,
               dense_output=True)
tR = brentq(lambda t: 1 / up.sol(t)[0] ** 2 - 0.6 / up.sol(t)[1] ** 2 - 0.4 / up.sol(t)[2] ** 2, math.log(1e11),
            math.log(1e16), xtol=1e-12)
g1R, g2R, g3R, ytR, _ = up.sol(tR)
mR = math.exp(tR)
for name, (MU, m22, m17, cp_) in I3.items():
    b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, A.contents()[name]))
    s = solve_ivp(A.ps_rhs_indep, (tR, math.log(2.435e18)), [g3R, g2R, g2R, ytR], args=(b, B, 2, True),
                  method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
    g4, gL = s.sol(math.log(m22))[:2]
    g0 = math.sqrt(2 / (1 / g4 ** 2 + 1 / gL ** 2))
    M5 = m22 / (2 * g0 * cp_)
    print(f"  {name:6s}: f_X/fbar = {(m22 / MU) ** 2:5.1f} (2022), {(m17 / MU) ** 2:5.1f} (2017);  c' = {cp_:.4f} "
          f"<-> M = {M5:.2e} GeV = Mbar_Pl/{2.435e18 / M5:.1f}")

# ---------------------------------------------------------------------------------------------- P4
print("=" * 110)
print("P4  54-scale thresholds with L3's sum rule m^2(20') + m^2(1,3,3) = 4 c4 M_X^2/g^2 (+ one-loop floors)")
VEC = 2.0 / (12 * PI)


def cross(content, delta):
    b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, A.BASE[content]))

    def ev(t, y, *aa):
        return (4 * PI / y[0] ** 2 - 4 * PI / y[1] ** 2) - delta
    ev.terminal = True
    s = solve_ivp(A.ps_rhs_indep, (tR, math.log(2.435e18)), [g3R, g2R, g2R, ytR], args=(b, B, 2, True),
                  method="DOP853", rtol=1e-10, atol=1e-12, events=[ev])
    return math.exp(s.t_events[0][0]), s.y_events[0][0][0]


def delta_54(r20, r133):
    return VEC - (4 / 3 * math.log(r20) - 1.0 * math.log(r133)) / (2 * PI)


for content in ("K1", "K2"):
    base, gU = cross(content, VEC)
    g2 = gU * gU
    floor20, floor133 = 12 * g2 / (16 * PI ** 2), 18 * g2 / (16 * PI ** 2)
    # corner in (c4, x)
    s_tot = (1 / 25 + 25)
    print(f"  {content}: g_U = {gU:.4f}; corner (20' at M_X/5, (1,3,3) at 5 M_X) needs c4 = {s_tot * g2 / 4:.2f} "
          f"(lambda = 4 c4 = {s_tot * g2:.1f}; ceiling 4 pi), x = {(1 / 25) / s_tot:.5f} (1 in {s_tot * 25:.0f})")
    out = []
    for _ in range(4000):
        x = rng.uniform(0, 1)
        c4 = math.exp(rng.uniform(math.log(0.05), math.log(PI)))
        r20 = math.sqrt(4 * c4 * x / g2 + floor20)
        r133 = math.sqrt(4 * c4 * (1 - x) / g2 + floor133)
        out.append(cross(content, delta_54(r20, r133))[0] / base)
    q = np.quantile(out, [0.05, 0.5, 0.95])
    print(f"    generic potentials (x ~ U(0,1), c4 log-uniform [0.05, pi], floors added): M_X factor 5-50-95 % = "
          f"{q[0]:.3f} {q[1]:.3f} {q[2]:.3f}; P(>= 1.5) = {np.mean(np.array(out) >= 1.5):.4f}; max {max(out):.3f}")

# ---------------------------------------------------------------------------------------------- P5
print("=" * 110)
print("P5  L3 by the running: m^2_20'(mu) = F (1 + 3 ln(M_X^2/mu^2)), F = 12 g^2 M_X^2/16 pi^2")
print(f"  across mu in [M_X/2, 2 M_X]: {1 + 3 * math.log(4):+.2f} F to {1 - 3 * math.log(4):+.2f} F; zero at mu = "
      f"{math.exp(1 / 6):.4f} M_X; dm^2/dln mu = -6 F per e-fold")
for lab, ratio in (("record's rate (Check L L3b)", 90.0), ("audit's rate (i5 L1', 2022 W0)", 402.0)):
    print(f"  {lab}: fixed-mu measure 1 in {ratio:.0f}; per-e-fold running measure 1 in {6 * ratio:.0f}")
L = math.log(2.435e18 ** 2 / 5.06e15 ** 2)
print(f"  tree quartics flat at mu = Mbar_Pl: m^2_20'(M_X) = {1 - 3 * L:+.1f} F (tachyonic: the PS vacuum is "
      f"destabilised along the 20' unless the tree quartics at Mbar_Pl are positive enough)")

# ---------------------------------------------------------------------------------------------- P6
print("=" * 110)
print("P6  colour-triplet scalar (3,1)_-1/3 exchange at M_T = m_R against the gauge amplitude at K2 + X6")
MX, aU, VUD = 6.195e15, 1 / 34.64, 0.97367
Cg = 4 * PI * aU / MX ** 2 * (1 + VUD ** 2)
for clebsch in (1.0, 2.0):
    y2 = Cg * mR ** 2 / clebsch
    print(f"  Clebsch {clebsch:.0f}: equal amplitudes when y_qq y_ql = {y2:.1e} (y_eff = {math.sqrt(y2):.1e}); "
          f"first-family SM Yukawas give ~ {1e-5 * 3e-5:.0e}")

# ---------------------------------------------------------------------------------------------- P7
print("=" * 110)
print("P7  K2's needed factor with A_PS at the raised M_X (self-consistent), 2022 W0 (rate as in i3)")
HBAR, YR, MP, MPI0, MZ = 6.582119569e-25, 3.15576e7, 0.938272, 0.134977, 91.1876
dn = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (math.log(E.INPUTS["Mt"]), math.log(MZ)),
               [cpl["g1"], cpl["g2"], cpl["g3"], cpl["yt"], cpl["lam"]], method="DOP853", rtol=1e-11, atol=1e-13,
               dense_output=True)
smg = (lambda t: up.sol(t) if t >= math.log(E.INPUTS["Mt"]) else dn.sol(t))
Ii = [quad(lambda t: smg(t)[i] ** 2 / (4 * PI), math.log(MZ), tR, limit=200)[0] for i in range(3)]
ASD = (math.exp((2.3 * Ii[0] + 4.5 * Ii[1] + 4 * Ii[2]) / (4 * PI)), math.exp((1.1 * Ii[0] + 4.5 * Ii[1] + 4 * Ii[2]) / (4 * PI)))
b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, A.BASE["K2"]))
s = solve_ivp(A.ps_rhs_indep, (tR, math.log(2.435e18)), [g3R, g2R, g2R, ytR], args=(b, B, 2, True), method="DOP853",
              rtol=1e-10, atol=1e-12, dense_output=True)


def mstar_at(M):
    t = math.log(M)
    i4 = quad(lambda u: s.sol(u)[0] ** 2 / (4 * PI), tR, t, limit=200)[0]
    iL = quad(lambda u: s.sol(u)[1] ** 2 / (4 * PI), tR, t, limit=200)[0]
    aps = math.exp((7.5 * i4 + 9.0 * iL) / (4 * PI))
    g4, gL = s.sol(t)[:2]
    a0 = 2 / (4 * PI / g4 ** 2 + 4 * PI / gL ** 2)
    G = (MP / (32 * PI) * (1 - (MPI0 / MP) ** 2) ** 2 * 1.2418 ** 2 * (0.159 / math.sqrt(2)) ** 2
         * (4 * PI * a0 / 1e32) ** 2 * aps ** 2 * ((ASD[0] * (1 + VUD ** 2)) ** 2 + (ASD[1] * (1 + VUD ** 2)) ** 2))
    return 1e16 * (2.4e34 / (HBAR / G / YR)) ** 0.25, aps


Msc = brentq(lambda lnM: math.log(mstar_at(math.exp(lnM))[0]) - lnM, math.log(1e15), math.log(1e17))
ms, aps = mstar_at(math.exp(Msc))
print(f"  self-consistent M_* (A_PS integrated up to M_*) = {ms:.3e} (A_PS = {aps:.3f}); needed factor over K2's "
      f"M_U = 1.353e15: x {ms / 1.353e15:.2f} (i3 at K2's own A_PS: x {5.645e15 / 1.353e15:.2f})")
