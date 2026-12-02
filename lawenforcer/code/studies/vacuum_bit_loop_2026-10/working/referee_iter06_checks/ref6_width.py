"""Referee check for ITER_06 card I6-06 (the widest-window principle), by direct global minimisation.

ITER_06 sec. 3 (from ITER_05 sec. 4): for su(8)-aligned couplings the D5 window in an overall coupling scale lam
(c1, c3, c13, d) -> lam (c1, c3, c13, d) has
    width + 1 = (1 + gamma/b) min(2(c3 + 3 c13), 4(c1 + c13)) / (3 c1 + c3 + 3 c13 + 8 d),
at most 8/7, "reached only at c1 = c3 = c13, d = 0, the U(8) point, and for every gamma".

What this script does (b = 1):
 W1  The window edges, NOT from the theorem: at lam = lam_low (1 -+ eps) and lam_high (1 -+ eps) (formula values),
     global minimisation of Q(rho) = b q + gamma - lam W(rho) over density matrices rho = M M^+/tr (M complex 8x8,
     analytic gradient, 40 starts) decides whether D5 is the strict global minimum and V bounded. Random couplings with
     eta_eff > 0 and d >= 0, gamma in {0, 0.15}.
 W2  The cap: exact identity (5A + 9B)/14 = (8/7) D - (6/7) eta_eff, A = 2(c3 + 3c13), B = 4(c1 + c13),
     D = 3c1 + c3 + 3c13; LP maximum of min(A, B)/(D + 8d) with and without condition (i) eta_eff >= 0; random search.
 W3  The same principle applied to the E vacuum (C2'' asks for D5 AND its competitors): E windows in the overall
     scale, checked by global minimisation; their widths; which side attains the supremum 1/7.
 W4  A different robustness measure (max-min margin over D5's three gaps at the boundedness edge), as a scope check.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402
from scipy.optimize import minimize, linprog  # noqa: E402

T0 = time.time()
rng = np.random.default_rng(6181018)
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def purities(rho):
    r4 = rho.reshape(4, 2, 4, 2)
    rA = np.einsum('iaja->ij', r4)
    rB = np.einsum('iaib->ab', r4)
    return np.trace(rho @ rho).real, np.trace(rA @ rA).real, np.trace(rB @ rB).real, rA, rB


def lin_coeffs(c1, c3, c13, d, gamma, b=1.0):
    """Q = al q + be pA + de pB + k."""
    al = b - c13
    be = -c1 / 2 + c13 / 2
    de = -c3 / 4 + c13 / 4
    k = gamma - d + c1 / 8 + c3 / 8 - c13 / 8
    return al, be, de, k


def Qval(trip, co):
    al, be, de, k = co
    q, pA, pB = trip
    return al * q + be * pA + de * pB + k


def fobj(x, co):
    al, be, de, k = co
    M = (x[:64] + 1j * x[64:]).reshape(8, 8)
    n = np.trace(M @ M.conj().T).real
    rho = M @ M.conj().T / n
    q, pA, pB, rA, rB = purities(rho)
    f = al * q + be * pA + de * pB + k
    Gam = 2 * al * rho + 2 * be * np.kron(rA, np.eye(2)) + 2 * de * np.kron(np.eye(4), rB)
    Gp = Gam - np.trace(Gam @ rho).real * np.eye(8)
    g = (2 / n) * (Gp @ M)
    return f, np.concatenate([g.real.ravel(), g.imag.ravel()])


def global_min(co, nstart=40):
    best = (np.inf, None)
    for s in range(nstart):
        M = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
        if s % 4 == 1:
            M[:, 1:] = 0
        elif s % 4 == 2:
            M[:, rng.integers(2, 5):] = 0
        x0 = np.concatenate([M.real.ravel(), M.imag.ravel()])
        r = minimize(fobj, x0, args=(co,), jac=True, method='L-BFGS-B', options={'maxiter': 3000, 'gtol': 1e-12,
                                                                                  'ftol': 1e-15})
        if r.fun < best[0]:
            Mx = (r.x[:64] + 1j * r.x[64:]).reshape(8, 8)
            rho = Mx @ Mx.conj().T
            rho /= np.trace(rho).real
            best = (r.fun, purities(rho)[:3])
    return best


def d5_strict_global(co, tol=1e-9):
    fmin, trip = global_min(co)
    qd5 = Qval((1, 1, 1), co)
    at_d5 = np.allclose(trip, (1, 1, 1), atol=1e-4)
    return fmin, qd5, trip, (fmin >= qd5 - tol) and at_d5


def formula(c1, c3, c13, d, gamma, b=1.0):
    A = 2 * (c3 + 3 * c13)
    B = 4 * (c1 + c13)
    D = 3 * c1 + c3 + 3 * c13 + 8 * d
    lam_low = b * max(4 / (c3 + 3 * c13), 2 / (c1 + c13))
    lam_high = 8 * (b + gamma) / D
    return lam_low, lam_high, (1 + gamma / b) * min(A, B) / D


# ---------------------------------------------------------------- W1: window edges by global minimisation
print("W1  D5 window edges by direct global minimisation (40 starts per point, eps = 0.003)")
eps = 0.003
n_ok = 0
n_tot = 0
samples = 0
while samples < 14:
    c1, c3, c13 = rng.uniform(0.2, 2.0, size=3)
    d = rng.choice([0.0, rng.uniform(0, 0.1)])
    gamma = rng.choice([0.0, 0.15])
    eta = c1 + c3 / 2 - 1.5 * c13
    if eta <= 0.02:
        continue
    lo, hi, wp1 = formula(c1, c3, c13, d, gamma)
    if hi <= lo * 1.01:
        continue
    samples += 1
    res = []
    # just below lam_low: some state beats D5 ; just above: D5 strict global min
    co = lin_coeffs(lo * (1 - eps) * c1, lo * (1 - eps) * c3, lo * (1 - eps) * c13, lo * (1 - eps) * d, gamma)
    f1, q1, t1, s1 = d5_strict_global(co)
    co = lin_coeffs(lo * (1 + eps) * c1, lo * (1 + eps) * c3, lo * (1 + eps) * c13, lo * (1 + eps) * d, gamma)
    f2, q2, t2, s2 = d5_strict_global(co)
    co = lin_coeffs(hi * (1 - eps) * c1, hi * (1 - eps) * c3, hi * (1 - eps) * c13, hi * (1 - eps) * d, gamma)
    f3, q3, t3, s3 = d5_strict_global(co)
    co = lin_coeffs(hi * (1 + eps) * c1, hi * (1 + eps) * c3, hi * (1 + eps) * c13, hi * (1 + eps) * d, gamma)
    f4, q4, t4, s4 = d5_strict_global(co)
    good = (not s1) and (f1 < q1 - 1e-7) and s2 and q2 > 0 and s3 and q3 > 0 and q4 < 0
    n_tot += 1
    n_ok += good
    print(f"    (c1,c3,c13,d,g) = ({c1:.3f},{c3:.3f},{c13:.3f},{d:.3f},{gamma:.2f}) eta {eta:.3f}: lam_low {lo:.4f} "
          f"lam_high {hi:.4f} width {wp1 - 1:.4f} | below lo: min {f1:.5f} < Q(D5) {q1:.5f} at "
          f"({t1[0]:.3f},{t1[1]:.3f},{t1[2]:.3f}); above lo: D5 {s2}; below hi: D5 {s3}, Q(D5) {q3:.4f}; "
          f"above hi: Q(D5) {q4:.4f}  {'ok' if good else 'MISMATCH'}")
check("W1 window edges: below lam_low a competitor wins, above it D5 is the strict global minimum, bounded up to "
      "lam_high and unbounded above, at every sampled coupling", n_ok == n_tot, f"{n_ok}/{n_tot}")

# ---------------------------------------------------------------- W2: the cap
print("\nW2  The cap")
worst = 0.0
for _ in range(1000):
    c1, c3, c13 = rng.uniform(0, 3, size=3)
    A = 2 * (c3 + 3 * c13)
    B = 4 * (c1 + c13)
    D = 3 * c1 + c3 + 3 * c13
    eta = c1 + c3 / 2 - 1.5 * c13
    worst = max(worst, abs((5 * A + 9 * B) / 14 - (8 / 7 * D - 6 / 7 * eta)))
check("W2 identity (5A + 9B)/14 = (8/7)(3c1 + c3 + 3c13) - (6/7) eta_eff (1000 random couplings)", worst < 1e-12,
      f"max dev {worst:.1e}")
print("     => min(A, B) <= (5A + 9B)/14 = (8/7) D - (6/7) eta_eff <= (8/7) D <= (8/7)(D + 8d) when eta_eff >= 0, d >= 0;")
print("        equality iff eta_eff = 0, d = 0 and A = B, i.e. iff c1 = c3 = c13, d = 0.")
# LP: maximise s s.t. A >= s, B >= s, D + 8d = 1, (i) 2c1 + c3 - 3c13 >= 0, c, d >= 0.  vars (c1, c3, c13, d, s)
cobj = np.array([0, 0, 0, 0, -1.0])
A_ub = [[0, -2, -6, 0, 1], [-4, 0, -4, 0, 1], [-2, -1, 3, 0, 0]]
b_ub = [0, 0, 0]
A_eq = [[3, 1, 3, 8, 0]]
r = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1], bounds=[(0, None)] * 4 + [(None, None)], method='highs')
x = r.x
check("W2 LP with condition (i): max min(A,B)/(D+8d) = 8/7 at c1 = c3 = c13, d = 0",
      abs(-r.fun - 8 / 7) < 1e-9 and np.allclose(x[:3], x[0]) and abs(x[3]) < 1e-12,
      f"max {-r.fun:.6f} at (c1,c3,c13,d) ~ {np.round(x[:4] / x[0], 6)}")
r2 = linprog(cobj, A_ub=A_ub[:2], b_ub=b_ub[:2], A_eq=A_eq, b_eq=[1], bounds=[(0, None)] * 4 + [(None, None)],
             method='highs')
x2 = r2.x
eta2 = x2[0] + x2[1] / 2 - 1.5 * x2[2]
check("W2 WITHOUT condition (i) the factor reaches 4/3 > 8/7 (at eta_eff < 0): the cap needs (i) stated",
      abs(-r2.fun - 4 / 3) < 1e-9 and eta2 < 0, f"max {-r2.fun:.6f} at (c1,c3,c13,d) = {np.round(x2[:4], 4)}, "
                                                  f"eta_eff {eta2:.3f}")
best = 0.0
bestc = None
for _ in range(200000):
    c1, c3, c13 = rng.uniform(0, 2, size=3)
    if c1 + c3 / 2 - 1.5 * c13 <= 0:
        continue
    f = min(2 * (c3 + 3 * c13), 4 * (c1 + c13)) / (3 * c1 + c3 + 3 * c13)
    if f > best:
        best, bestc = f, (c1, c3, c13)
check("W2 random search (2e5) with eta_eff > 0: sup of the factor < 8/7, approached near c1 = c3 = c13", best < 8 / 7,
      f"best width {best - 1:.5f} (1/7 = {1 / 7:.5f}) at {np.round(np.array(bestc) / bestc[0], 3)}")

# ---------------------------------------------------------------- W3: the same principle on the E side
print("\nW3  E windows in the overall scale (the C2'' comparison)")


def e_formula(c1, c3, c13, d, gamma, b=1.0):
    # E is the global minimum iff Q rises along E's rays (ITER_05 referee S1 cone): (0,1,1) [to D5], (-1,-1/2,0)
    # [E2], (-1,1,0) [S-decuplet], (-1,-1/2,1/2); bounded iff Q(E) > 0.
    r_e2 = (3 * c13 + c1) / 4
    r_s = (3 * c13 - c1) / 2
    r_4 = 7 * c13 / 8 + c1 / 4 - c3 / 8
    m = min(r_e2, r_s, r_4)
    if m <= 0:
        return None
    lam_low = b / m
    lam_high = 8 * (b + gamma) / (c1 + 6 * c13 + 8 * d)
    return lam_low, lam_high


def e_strict_global(co, tol=1e-9):
    fmin, trip = global_min(co)
    qe = Qval((1, 0.5, 0.5), co)
    at_e = np.allclose(trip, (1, 0.5, 0.5), atol=1e-4)
    return fmin, qe, trip, (fmin >= qe - tol) and at_e


nE_ok = 0
cases = [(1.0, 0.0, 1.0), (1.0, 0.5, 1.0), (1.0, 0.9, 1.0), (1.2, 0.3, 1.1), (0.8, 0.2, 1.0)]
for (c1, c3, c13) in cases:
    eta = c1 + c3 / 2 - 1.5 * c13
    lo, hi = e_formula(c1, c3, c13, 0.0, 0.0)
    co = lin_coeffs(lo * (1 - eps) * c1, lo * (1 - eps) * c3, lo * (1 - eps) * c13, 0, 0)
    f1, q1, t1, s1 = e_strict_global(co)
    co = lin_coeffs(lo * (1 + eps) * c1, lo * (1 + eps) * c3, lo * (1 + eps) * c13, 0, 0)
    f2, q2, t2, s2 = e_strict_global(co)
    co = lin_coeffs(hi * (1 - eps) * c1, hi * (1 - eps) * c3, hi * (1 - eps) * c13, 0, 0)
    f3, q3, t3, s3 = e_strict_global(co)
    good = (not s1) and s2 and q2 > 0 and s3 and q3 > 0 and hi > lo
    nE_ok += good
    print(f"    (c1,c3,c13) = ({c1},{c3},{c13}) eta_eff {eta:+.3f}: E window ({lo:.4f}, {hi:.4f}), width "
          f"{hi / lo - 1:.5f} | below lo: min at ({t1[0]:.3f},{t1[1]:.3f},{t1[2]:.3f}) {f1:.5f} < Q(E) {q1:.5f}; "
          f"above lo: E strict {s2}; below hi: E strict {s3}, Q(E) {q3:.4f}  {'ok' if good else 'MISMATCH'}")
check("W3 E windows confirmed by global minimisation at every case", nE_ok == len(cases), f"{nE_ok}/{len(cases)}")
lo, hi = e_formula(1.0, 0.0, 1.0, 0.0, 0.0)
check("W3 at (c1, c3, c13) = (1, 0, 1) (eta_eff = -1/2, a strict E point) the E window is (1, 8/7): width 1/7 ATTAINED",
      abs(lo - 1) < 1e-12 and abs(hi - 8 / 7) < 1e-12)
bestE = 0.0
bestEc = None
for _ in range(200000):
    c1, c3, c13 = rng.uniform(0, 2, size=3)
    if c1 + c3 / 2 - 1.5 * c13 >= 0:
        continue
    out = e_formula(c1, c3, c13, 0, 0)
    if out is None:
        continue
    w_ = out[1] / out[0] - 1
    if w_ > bestE:
        bestE, bestEc = w_, (c1, c3, c13)
check("W3 random search (2e5) with eta_eff < 0: the E-window width never exceeds 1/7", bestE <= 1 / 7 + 1e-12,
      f"best {bestE:.6f} at {np.round(np.array(bestEc) / bestEc[0], 3)}")
print("     => applied to both vacua, the widest window (1/7 at gamma = 0) is attained only by E windows (c1 = c13,")
print("        d = 0, 0 <= c3 < c1); on the D5 side 1/7 is a supremum at the degenerate U(8) point, never attained.")

# ---------------------------------------------------------------- W4: another robustness measure
print("\nW4  Max-min margin of D5's three gaps (S-decuplet, T, E) at the boundedness edge, gamma = d = 0")
# gaps Q(comp) - Q(D5): E: eta/4 ; S: ((c3 + 3c13)/4 - 1)/2 ; T: ((c1 + c13)/2 - 1)/2 ; constraint 3c1 + c3 + 3c13 <= 8
cobj = np.array([0, 0, 0, -1.0])
A_ub = [[-2 / 8, -1 / 8, 3 / 8, 1], [0, -1 / 8, -3 / 8, 1], [-1 / 4, 0, -1 / 4, 1], [3, 1, 3, 0]]
b_ub = [0, -0.5, -0.5, 8]
r = linprog(cobj, A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * 3 + [(None, None)], method='highs')
x = r.x
eta = x[0] + x[1] / 2 - 1.5 * x[2]
check("W4 the max-min-margin point is a STRICT D5 point (20, 22, 18)/17 with eta_eff = 4/17 > 0, margin 1/17",
      np.allclose(x[:3], np.array([20, 22, 18]) / 17, atol=1e-9) and abs(x[3] - 1 / 17) < 1e-9,
      f"x = {np.round(x[:3], 6)}, margin {x[3]:.6f}, eta_eff {eta:.6f}")
# W4b: the same with the boundedness margin Q(D5) = 1 - (3c1 + c3 + 3c13)/8 >= m as a fourth margin
A_ub2 = [[-2 / 8, -1 / 8, 3 / 8, 1], [0, -1 / 8, -3 / 8, 1], [-1 / 4, 0, -1 / 4, 1], [3 / 8, 1 / 8, 3 / 8, 1]]
b_ub2 = [0, -0.5, -0.5, 1]
r2 = linprog(cobj, A_ub=A_ub2, b_ub=b_ub2, bounds=[(0, None)] * 3 + [(None, None)], method='highs')
x2 = r2.x
eta2 = x2[0] + x2[1] / 2 - 1.5 * x2[2]
check("W4b with the boundedness margin Q(D5) included, the max-min point is again a strict D5 point (eta_eff > 0)",
      eta2 > 1e-6 and x2[3] > 0, f"x = {np.round(x2[:3], 6)}, margin {x2[3]:.6f}, eta_eff {eta2:.6f}")
print("     => whether 'robustness' lands on the degenerate point depends on the measure; a measure confined to D5's")
print("        region is circular (it presupposes D5), so the closure rests on C2'' applied to both vacua (W3).")

# ---------------------------------------------------------------- W5: the E window at gamma > 0
print("\nW5  E window at gamma = 0.15 (the factor (1 + gamma/b) multiplies both sides)")
c1, c3, c13, g5 = 1.0, 0.0, 1.0, 0.15
lo, hi = e_formula(c1, c3, c13, 0.0, g5)
co = lin_coeffs(lo * (1 + eps) * c1, lo * (1 + eps) * c3, lo * (1 + eps) * c13, 0, g5)
fa, qa, ta, sa = e_strict_global(co)
co = lin_coeffs(hi * (1 - eps) * c1, hi * (1 - eps) * c3, hi * (1 - eps) * c13, 0, g5)
fb, qb, tb, sb = e_strict_global(co)
co = lin_coeffs(lo * (1 - eps) * c1, lo * (1 - eps) * c3, lo * (1 - eps) * c13, 0, g5)
fc, qc, tc, sc = e_strict_global(co)
check("W5 at (1, 0, 1), gamma = 0.15: E strict global minimum and bounded across (lam_low, lam_high), width = "
      "(1 + gamma) 8/7 - 1 attained", sa and sb and qb > 0 and (not sc) and abs(hi / lo - 1.15 * 8 / 7) < 1e-12,
      f"window ({lo:.4f}, {hi:.4f}), width {hi / lo - 1:.5f}; D5 side sup {1.15 * 8 / 7 - 1:.5f} not attained")

# ---------------------------------------------------------------- W6: neutral max-min margin (same state list)
print("\nW6  Max-min margin with the SAME competitor list for both vacua (b = 1, gamma = d = 0)")
st = {"D5": (1, 1, 1), "E": (1, .5, .5), "S": (.5, 1, .5), "T": (.5, .5, 1), "E2": (.5, .25, .5), "col4": (.25, .25, 1),
      "spread": (.125, .25, .5)}


def qrow(trp):
    """Q(trp) = row . (c1, c3, c13) + const  (b = 1, gamma = d = 0)."""
    q, pA, pB = trp
    return np.array([-(pA - 0.25) / 2, -(pB - 0.5) / 4, -(q - pA / 2 - pB / 4 + 1 / 8)]), q


def maxmin(ref, extra_ub=()):
    rr, kr = qrow(st[ref])
    A_ub, b_ub = [], []
    for nm, trp in st.items():
        if nm == ref:
            continue
        rz, kz = qrow(trp)
        A_ub.append(list(-(rz - rr)) + [1.0]); b_ub.append(kz - kr)
    A_ub.append(list(-rr) + [1.0]); b_ub.append(kr)
    for row, val in extra_ub:
        A_ub.append(row); b_ub.append(val)
    r = linprog([0, 0, 0, -1.0], A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * 3 + [(None, None)], method='highs')
    return r.x


xd = maxmin("D5")
xe = maxmin("E", extra_ub=[([-0.25, 0.125, -0.875, 0.0], -1.0)])
etad = xd[0] + xd[1] / 2 - 1.5 * xd[2]
etae = xe[0] + xe[1] / 2 - 1.5 * xe[2]
print(f"    D5: best margin {xd[3]:.5f} at (c1, c3, c13) = {np.round(xd[:3], 4)}, eta_eff {etad:+.4f}")
print(f"    E : best margin {xe[3]:.5f} at (c1, c3, c13) = {np.round(xe[:3], 4)}, eta_eff {etae:+.4f}")
co = lin_coeffs(xe[0], xe[1], xe[2], 0, 0)
fe, qe, te, se = e_strict_global(co)
co = lin_coeffs(xd[0], xd[1], xd[2], 0, 0)
fd, qd, td, sd = d5_strict_global(co)
check("W6 both optima are verified strict global minima of their vacua (global minimisation)", se and sd,
      f"E: {se}, D5: {sd}")
print("     => " + ("the neutral max-min-margin principle also prefers E" if xe[3] > xd[3] + 1e-9 else
                    ("it prefers D5" if xd[3] > xe[3] + 1e-9 else "it ties")) +
      f" (margins E {xe[3]:.5f}, D5 {xd[3]:.5f}).")

print(f"\n{sum(checks)}/{len(checks)} checks passed ({time.time() - T0:.1f} s)")
