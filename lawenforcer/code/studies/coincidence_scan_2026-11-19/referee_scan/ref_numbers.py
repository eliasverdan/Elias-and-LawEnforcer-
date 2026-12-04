"""Referee re-computation (independent of scan_checks.py, f2_checks.py, e1_*.py). py -3.11.
Parts: L (look-elsewhere), F2 (scalon / scalaron), E1 (instanton weight, own one- and two-loop gauge running)."""
import math, itertools
import numpy as np
from fractions import Fraction
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

PI = math.pi
print("=" * 110)
print("PART L: look-elsewhere rate of SCAN 0.3")
INTS = [2, 3, 4, 5, 6, 9, 10, 15, 16, 21, 24, 32, 45, 64, 128]


def ratios(ints, lo=0.1, hi=10.0, include_one=True):
    s = set()
    for a in ints:
        for b in ints:
            if a == b and not include_one:
                continue
            f = Fraction(a, b)
            if lo <= f <= hi:
                s.add(f)
    return sorted(s)


def cover(rs, tol, lo=0.1, hi=10.0, measure='log', rel='target_over_ratio'):
    """measure of the union of intervals [r(1-tol), r(1+tol)] clipped to [lo,hi], divided by total measure."""
    iv = []
    for r in rs:
        r = float(r)
        if rel == 'target_over_ratio':
            a, b = r * (1 - tol), r * (1 + tol)
        else:   # |r/t - 1| <= tol
            a, b = r / (1 + tol), r / (1 - tol)
        a, b = max(a, lo), min(b, hi)
        if b > a:
            iv.append((a, b))
    iv.sort()
    tot = 0.0; cur = None
    f = math.log if measure == 'log' else (lambda x: x)
    for a, b in iv:
        if cur is None:
            cur = [a, b]
        elif a <= cur[1]:
            cur[1] = max(cur[1], b)
        else:
            tot += f(cur[1]) - f(cur[0]); cur = [a, b]
    if cur:
        tot += f(cur[1]) - f(cur[0])
    return tot / (f(hi) - f(lo))


R1 = ratios(INTS, include_one=True); R0 = ratios(INTS, include_one=False)
print(f"  distinct ratios in [0.1,10]: {len(R1)} (with a=b), {len(R0)} (a!=b only)")
for tol in (0.005, 0.01, 0.03):
    print(f"  tol {tol*100:.1f}%: log-uniform {cover(R1, tol):.3f} (excl. ratio 1: {cover(R0, tol):.3f});"
          f" uniform {cover(R1, tol, measure='lin'):.3f}; other def of 'within' {cover(R1, tol, rel='x'):.3f}")
# Monte-Carlo cross-check
rng = np.random.default_rng(1)
t = np.exp(rng.uniform(math.log(0.1), math.log(10), 400000))
ra = np.array([float(r) for r in R1])
idx = np.searchsorted(ra, t); idx = np.clip(idx, 1, len(ra) - 1)
near = np.minimum(np.abs(t / ra[idx] - 1), np.abs(t / ra[idx - 1] - 1))
print(f"  Monte Carlo (4e5 log-uniform draws), 1%: {np.mean(near <= 0.01):.3f}")
# sensitivity to the choice of the integer list
for name, L in [("drop 5,9,24 (keep dims only)", [2, 3, 4, 6, 10, 15, 16, 21, 32, 45, 64, 128]),
                ("core {3,4,6,10,16,21,45}", [3, 4, 6, 10, 16, 21, 45]),
                ("add 1,8,12,20,36,120,126,248", INTS + [1, 8, 12, 20, 36, 120, 126, 248])]:
    rr = ratios(L)
    print(f"  list '{name}': {len(rr)} ratios, 1% log-uniform rate {cover(rr, 0.01):.3f}")
# restricted target ranges (D1 lives near 5.3; density of ratios is not uniform in log)
for lo, hi in [(0.1, 1), (1, 10), (3, 10), (4, 7)]:
    rr = [r for r in R1]
    print(f"  target log-uniform in [{lo},{hi}]: 1% rate {cover(rr, 0.01, lo, hi):.3f}")

print("=" * 110)
print("PART F2")
MBAR = 2.435e18
for tag, B, v, MWR in [("C1", 8.1306e-3, 1.36337e14, 5.215e13), ("X5", 8.0498e-3, 1.34565e14, 5.147e13)]:
    ms = math.sqrt(8 * B) * v
    print(f"  {tag}: m_s = sqrt(8B) v = {ms:.4e} GeV = {ms/MWR:.3f} M_WR = {ms/4.518e13:.3f} m_R")
print("  spreads: 0.667*k*m_R, k=1.11..1.70:", [f"{0.667*k*4.518e13:.2e}" for k in (1.11, 1.70)],
      "; GL-C 0.688*2.7e13 .. 0.734*7.7e13:", f"{0.688*2.7e13:.2e} .. {0.734*7.7e13:.2e}")


def staro(N, As=2.10e-9):
    """Starobinsky, Einstein frame, units Mbar=1; V = (3/4) M^2 (1-e^{-a x})^2, a = sqrt(2/3)."""
    a = math.sqrt(2.0 / 3.0)
    eps = lambda x: 0.5 * (2 * a * math.exp(-a * x) / (1 - math.exp(-a * x))) ** 2
    eta = lambda x: 2 * a * a * (2 * math.exp(-2 * a * x) - math.exp(-a * x)) / (1 - math.exp(-a * x)) ** 2
    xe = brentq(lambda x: eps(x) - 1, 0.1, 5)
    Nof = lambda x: quad(lambda y: (1 - math.exp(-a * y)) / (2 * a * math.exp(-a * y)), xe, x)[0]
    xs = brentq(lambda x: Nof(x) - N, xe, 20)
    e, h = eps(xs), eta(xs)
    # A_s = V/(24 pi^2 eps)  ->  M^2 = 24 pi^2 eps A_s / ((3/4)(1-e^{-a x})^2)
    M2 = 24 * PI ** 2 * e * As / (0.75 * (1 - math.exp(-a * xs)) ** 2)
    return math.sqrt(M2) * MBAR, 1 - 6 * e + 2 * h, 16 * e


for N in (46.7, 47.6, 50, 51, 52, 55, 60):
    Ml = math.sqrt(24 * PI ** 2 * 2.10e-9) * MBAR / N
    Mn, ns, r = staro(N)
    print(f"  N={N:5.1f}: M leading {Ml:.3e}, M numeric {Mn:.3e}, n_s {ns:.4f}, r {r:.4f};"
          f" m_s(C1)/M = {3.477e13/Mn:.3f}, m_s(X5)/M = {3.415e13/Mn:.3f}; m_s(C1)/M_lead = {3.477e13/Ml:.3f}")
for As in (2.0e-9, 2.2e-9):
    print(f"  A_s={As:.1e}: M numeric N=55 {staro(55, As)[0]:.3e}")
# look-elsewhere of F2: one scale log-uniform on [1e13, 9e13], within 20% of one target / of the N=50-60 band
w = math.log(9.0)
p1 = math.log(1.2 / 0.8) / w
lo, hi = staro(60)[0], staro(50)[0]
pb = (math.log(hi * 1.2) - math.log(lo * 0.8)) / w
print(f"  p(one scale within 20% of fixed target) = {p1:.3f}; of the N=50-60 band = {pb:.3f}")
for k in (2, 3, 5, 8):
    print(f"    k={k} independent scales: {1-(1-p1)**k:.2f} ({1-(1-pb)**k:.2f} with band)")
# how sharp is the coincidence as actually observed: scalon range over admitted family vs target band
print(f"  scalon admitted range 2.0-5.3e13 spans ln {math.log(5.3/2.0):.2f}; target band N=50-60 spans ln"
      f" {math.log(hi/lo):.2f}")

print("=" * 110)
print("PART E1")
MR = 4.518e13
g0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
x0 = {k: 8 * PI ** 2 / g ** 2 for k, g in g0.items()}
print("  2pi/alpha at m_R:", {k: round(v, 3) for k, v in x0.items()}, " 1/alpha_L =", round(x0['L'] / (2 * PI), 3))
# content: Weyl fermions and complex scalars as (dim4, T4, C4, dimL, TL, CL, dimR, TR, CR, multiplicity)
F4, FL = (4, 0.5, 15 / 8), (2, 0.5, 0.75)
S1 = (1, 0.0, 0.0)
A4 = (15, 4.0, 4.0); T10 = (10, 3.0, 4.5); TR3 = (3, 2.0, 2.0)
ferm = [(F4, FL, S1, 3), (F4, S1, FL, 3)]
scal_sigma = [(S1, FL, FL, 1), (A4, FL, FL, 1), (T10, TR3, S1, 1), (T10, S1, TR3, 1)]
scal_nosig = [(S1, FL, FL, 1), (T10, TR3, S1, 1), (T10, S1, TR3, 1)]
C2G = [4.0, 2.0, 2.0]


def coeffs(scal):
    b = np.array([-11 / 3 * c for c in C2G]); B = np.zeros((3, 3))
    for i in range(3):
        B[i, i] += -34 / 3 * C2G[i] ** 2
    for (reps, kind) in [(ferm, 'f'), (scal, 's')]:
        for *r, mult in reps:
            dims = [x[0] for x in r]; T = [x[1] for x in r]; C = [x[2] for x in r]
            for i in range(3):
                Ti = T[i] * np.prod([dims[j] for j in range(3) if j != i]) * mult
                if kind == 'f':
                    b[i] += 2 / 3 * Ti
                    B[i, i] += (10 / 3 * C2G[i]) * Ti
                    for j in range(3):
                        B[i, j] += 2 * C[j] * Ti
                else:
                    b[i] += 1 / 3 * Ti
                    B[i, i] += (2 / 3 * C2G[i]) * Ti
                    for j in range(3):
                        B[i, j] += 4 * C[j] * Ti
    return b, B


# control of the formula on the Standard Model SU(3): b = -7, b_33 = -26
def sm_check():
    b3 = -11 + 2 / 3 * 12 * 0.5
    b33 = -34 / 3 * 9 + 12 * 0.5 * (10 / 3 * 3 + 2 * 4 / 3)
    return b3, b33
print("  control (SM SU(3)): b3, b33 =", sm_check(), "(expect -7, -26)")
real_scalars = lambda scal: sum(2 * r[0][0] * r[1][0] * r[2][0] * r[3] for r in scal)
for tag, scal in [("with Sigma", scal_sigma), ("without Sigma", scal_nosig)]:
    b, B = coeffs(scal)
    print(f"  {tag}: real scalars {real_scalars(scal)}; one-loop b (4,L,R) = {np.round(b,3)}  [report: d(2pi/alpha)/dlnmu ="
          f" -b]")
    print("     two-loop b_ij (gauge only):\n", np.round(B, 2))


def run(scal, mu, loops=2):
    b, B = coeffs(scal)
    K = 16 * PI ** 2

    def rhs(t, g):
        d = b * g ** 3 / K
        if loops == 2:
            d = d + g ** 3 * (B @ (g * g)) / K ** 2
        return d
    sol = solve_ivp(rhs, (math.log(MR), math.log(mu)), [g0['4'], g0['L'], g0['R']], rtol=1e-10, atol=1e-13)
    g = sol.y[:, -1]
    return 8 * PI ** 2 / g ** 2


def meet(scal, loops):
    f = lambda lm: (lambda x: x[0] - x[1])(run(scal, math.exp(lm), loops))
    return math.exp(brentq(f, math.log(2e14), math.log(5e15)))


RHO = 0.685 * 8.0992e-47 * 0.674 ** 2
print(f"  rho_Lambda = {RHO:.3e} GeV^4 = 10^{math.log10(RHO):.2f}; rho^(1/4) = {RHO**0.25*1e12:.3f} meV")
for tag, scal in [("with Sigma", scal_sigma), ("without Sigma", scal_nosig)]:
    m1, m2 = meet(scal, 1), meet(scal, 2)
    print(f"  {tag}: meeting scale one loop {m1:.4e}, two loop (gauge only, no Yukawa terms) {m2:.4e}")
    for mu in (4.518e13, 1e14, 4e14, 8.3e14, 1.0033e15, 1.0756e15, 1.28e15, 1.52e15, 2.52e15, 1e16):
        a1, a2 = run(scal, mu, 1), run(scal, mu, 2)
        w1 = 4 * math.log10(mu) - a1[1] / math.log(10); w2 = 4 * math.log10(mu) - a2[1] / math.log(10)
        w4 = 4 * math.log10(mu) - a2[0] / math.log(10)
        print(f"    mu={mu:.4e}: 1L (4,L) {a1[0]:.2f} {a1[1]:.2f} | 2L {a2[0]:.2f} {a2[1]:.2f}  1/aL(2L) {a2[1]/(2*PI):.2f}"
              f" | log10 mu^4 e^-x_L: 1L {w1:.2f}, 2L {w2:.2f}; SU(4) 2L {w4:.2f}")
    # where does the bare SU(2)_L weight equal rho_Lambda
    for loops in (1, 2):
        f = lambda lm: 4 * lm / math.log(10) - run(scal, math.exp(lm), loops)[1] / math.log(10) - math.log10(RHO)
        mm = math.exp(brentq(f, math.log(5e13), math.log(3e16)))
        print(f"    bare SU(2)_L weight = rho_Lambda at mu = {mm:.3e} ({loops} loop) = {mm/(m1 if loops==1 else m2):.2f}"
              f" x meeting scale")
    # with measure factor C_2 x^4 at the point (no size integral)
    for loops in (1, 2):
        f = lambda lm: (4 * lm / math.log(10) - run(scal, math.exp(lm), loops)[1] / math.log(10)
                        + math.log10(1.62e-2 * run(scal, math.exp(lm), loops)[1] ** 4) - math.log10(RHO))
        mm = math.exp(brentq(f, math.log(4.6e13), math.log(3e16)))
        print(f"    with C_2 x^4 (point value): = rho_Lambda at mu = {mm:.3e} ({loops} loop)")
print("  zero modes per SU(2)_L instanton: 3 families x 4 doublets (colour 4 of (4,2,1)) =", 3 * 4,
      "; SU(2)_R:", 3 * 4, "; SU(4): 3 x (2 + 2) =", 3 * 4)
print("  anomalies per family of X=(1,-1): SU(4)^2:", 2 * 1 + 2 * (-1), " SU(2)_L^2:", 4 * 1, " SU(2)_R^2:", 4 * (-1))
print("  SU(2)_L^2 x (B-L) per family (doublets: 3 quarks 1/3, 1 lepton -1):", 3 * (1 / 3) - 1)
print("  C_N = 0.466 exp(-1.679 N)/((N-1)!(N-2)!): C_2 =", 0.466 * math.exp(-1.679 * 2),
      " C_4 =", 0.466 * math.exp(-1.679 * 4) / (6 * 2))
