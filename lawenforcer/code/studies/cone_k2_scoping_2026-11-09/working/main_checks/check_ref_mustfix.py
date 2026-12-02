"""Main-session checks of the referees' MUST-FIX items (9 Nov 2026). Own code; numpy only.

Part A (referee A, item 1). On C2 the gauge-sector tilt between D5 and E depends on the cone's kinetic metric.
  - Build the linear-arena vector mass matrix directly from S = x x^T, T.S = T S + S T^T, Frobenius metric on Sym^2(C^8).
  - Build the cone-metric family G = a|dx_perp|^2 + b|dx_par|^2 at |x| = 1 (a = b = 1: the kinetic term |Dx|^2).
  - Check that the linear arena equals (a, b) = (2, 4); compare tr M^4 and tr M^2 at D5 and E.
  - Check the flat-root boxes against B's 99/32, 9/8, 9/8 and 63/32, 9/4, 9/8 (with the (3/2) tr M_V^4 functional).
  - ESTIMATE: the one-loop finite part (MS-bar, vectors) at the matching scale for the flat-root metric.

Part B (referee B, item 1). One-loop running of the X quartics from a shape-blind start at Lambda_b, with the record's
  coefficients [PQ l.300-307]: 16pi^2 beta_a = 0.84375 g4^4 + 3.375 g4^2 gR^2 + 1.125 gR^4 + 48a^2 + 48ab + 12b^2 - g a,
  16pi^2 beta_b = 2.25 g4^2 (g4^2 - gR^2) + 24ab + 24b^2 - g b, g = 22.5 g4^2 + 9 gR^2 [PQ l.272].
  Gauge: one loop, product-form content b = (10, 7/3, 7/3), W1's matching at m_R = 4.518e13 GeV [W1 PROTOCOL l.22-23].
  Find where g4 = gR, beta_X(m_R) for W1's grid of Lambda_b, and the crossover Lambda_b*.

Run: py -3.11 -B check_ref_mustfix.py
"""
import math
import os

os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np  # noqa: E402


def gellmann(n):
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        m[:k, :k] = np.eye(k); m[k, k] = -k
        gens.append(m / math.sqrt(2 * k * (k + 1)))
    return gens


T4 = [np.kron(t, np.eye(2)) for t in gellmann(4)]
T2 = [np.kron(np.eye(4), t) for t in gellmann(2)]
for gs, n in ((gellmann(4), 4), (gellmann(2), 2)):
    G = np.array([[np.trace(a @ b).real for b in gs] for a in gs])
    assert np.allclose(G, 0.5 * np.eye(n * n - 1))


def vec(i, a):
    v = np.zeros(8, complex); v[2 * i + a] = 1.0
    return v


xD5 = vec(3, 0)                                  # colour-4 (lepton) direction, one SU(2)_R direction: a product
xE = (vec(0, 0) + vec(1, 1)) / math.sqrt(2)      # maximally entangled 4 x 2 matrix: delta = 1/4


def delta_of(x):
    X = x.reshape(4, 2)
    G = X.conj().T @ X
    return float(np.linalg.det(G).real / np.trace(G).real ** 2)


def gens(g4, gR):
    return [g4 * t for t in T4] + [gR * t for t in T2]


def m2_linear(x, g4, gR):
    S = np.outer(x, x)
    TS = [t @ S + S @ t.T for t in gens(g4, gR)]
    return np.array([[2 * np.real(np.vdot(A, B)) for B in TS] for A in TS])


def m2_cone(x, g4, gR, a, b):
    us = [t @ x for t in gens(g4, gR)]
    par = [x * np.vdot(x, u) for u in us]
    n = len(us)
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            M[i, j] = 2 * np.real(a * np.vdot(us[i] - par[i], us[j] - par[j]) + b * np.vdot(par[i], par[j]))
    return M


def tr4(M):
    return float(np.trace(M @ M))


print("PART A: the gauge-sector tilt on C2 and the cone metric")
print(f"  delta(D5) = {delta_of(xD5):.3f}, delta(E) = {delta_of(xE):.3f}")
rng = np.random.default_rng(20261109)
dev = 0.0
for _ in range(5):
    g4, gR = 0.3 + rng.random(), 0.3 + rng.random()
    for x in (xD5, xE):
        dev = max(dev, np.abs(m2_linear(x, g4, gR) - m2_cone(x, g4, gR, 2, 4)).max())
print(f"  linear arena = cone metric (a, b) = (2, 4): max deviation {dev:.1e}")

for name, a, b in (("induced (2,4)", 2, 4), ("flat root (1,1)", 1, 1)):
    M5, ME = m2_cone(xD5, 1, 1, a, b), m2_cone(xE, 1, 1, a, b)
    print(f"  g4 = gR = 1, {name:16s}: trM4 D5 {tr4(M5):.6f}, E {tr4(ME):.6f}, ratio {tr4(M5) / tr4(ME):.6f};"
          f" trM2 D5 - E {np.trace(M5) - np.trace(ME):+.6f}")
print(f"  33/15 = {33 / 15:.6f}")

rows = []
for _ in range(10):
    g4, gR = 0.3 + rng.random(), 0.3 + rng.random()
    p = 1.5 * tr4(m2_cone(xD5, g4, gR, 1, 1))
    e = 1.5 * tr4(m2_cone(xE, g4, gR, 1, 1))
    pB = 99 / 32 * g4 ** 4 + 9 / 8 * g4 ** 2 * gR ** 2 + 9 / 8 * gR ** 4
    eB = 63 / 32 * g4 ** 4 + 9 / 4 * g4 ** 2 * gR ** 2 + 9 / 8 * gR ** 4
    rows.append((abs(p - pB), abs(e - eB), (p - e) / (g4 ** 2 * (g4 ** 2 - gR ** 2)),
                 np.trace(m2_cone(xD5, g4, gR, 1, 1)) - np.trace(m2_cone(xE, g4, gR, 1, 1))))
print(f"  flat root, (3/2) trM4 vs B's boxes: max |product - B| {max(r[0] for r in rows):.1e},"
      f" max |entangled - B| {max(r[1] for r in rows):.1e}")
print(f"  flat root, box difference / [g4^2 (g4^2 - gR^2)] in [{min(r[2] for r in rows):.10f},"
      f" {max(r[2] for r in rows):.10f}] (B: 1.125); trM2 difference max {max(abs(r[3]) for r in rows):.1e}")

A_, y_ = [], []
for _ in range(12):
    g4, gR = 0.3 + rng.random(), 0.3 + rng.random()
    d = 1.5 * (tr4(m2_cone(xD5, g4, gR, 2, 4)) - tr4(m2_cone(xE, g4, gR, 2, 4)))
    A_.append([g4 ** 4, g4 ** 2 * gR ** 2, gR ** 4]); y_.append(d)
coef, res, *_ = np.linalg.lstsq(np.array(A_), np.array(y_), rcond=None)
print(f"  induced (2,4): (3/2)[trM4(D5) - trM4(E)] = {coef[0]:.6f} g4^4 + {coef[1]:.6f} g4^2 gR^2"
      f" + {coef[2]:.6f} gR^4 (residual {res[0] if len(res) else 0:.1e})")

print("  family at g4 = gR = 1, a = 1: sign of trM4(D5) - trM4(E) against b")
for b in (0.5, 0.9, 1.0, 1.1, 2.0, 3.0):
    d = tr4(m2_cone(xD5, 1, 1, 1, b)) - tr4(m2_cone(xE, 1, 1, 1, b))
    print(f"    b = {b:.1f}: {d:+.6f}")


def finite_part(x, g4, gR):
    ev = np.linalg.eigvalsh(m2_cone(x, g4, gR, 1, 1))
    ev = ev[ev > 1e-12]
    return float(np.sum(ev ** 2 * np.log(ev))), float(np.sum(ev ** 2))


print("  ESTIMATE, flat root, one-loop MS-bar vector part at mu = vev scale (unit norm):")
for g4, gR, tag in ((0.55, 0.55, "g4 = gR = 0.55"), (0.568090, 0.540755, "W1's m_R couplings")):
    f5, s5 = finite_part(xD5, g4, gR)
    fE, sE = finite_part(xE, g4, gR)
    dV = 3 / (64 * math.pi ** 2) * ((f5 - fE) - 5 / 6 * (s5 - sE))
    print(f"    {tag}: V(D5) - V(E) = {dV:+.3e} t^2 -> equivalent beta_X shift {2 * dV:+.3e}"
          f" (V(D5) - V(E) = beta_X t^2 / 2)")

print()
print("PART B: one-loop beta_X from a shape-blind start (product-form chain, W1's matching)")
MR = 4.518e13
G4M, GRM = 0.568090, 0.540755
B4, BR = 10.0, 7.0 / 3.0
K = 16 * math.pi ** 2


def g2(t):
    """One-loop g^2 at t = ln(mu / m_R)."""
    return (1.0 / (1.0 / G4M ** 2 + B4 / (8 * math.pi ** 2) * t),
            1.0 / (1.0 / GRM ** 2 + BR / (8 * math.pi ** 2) * t))


t_eq = (1 / GRM ** 2 - 1 / G4M ** 2) / ((B4 - BR) / (8 * math.pi ** 2))
print(f"  g4 = gR at mu = {MR * math.exp(t_eq):.3e} GeV, {t_eq:.3f} e-folds above m_R")


def rhs(t, y):
    a, b = y
    s4, sR = g2(t)
    gam = 22.5 * s4 + 9 * sR
    da = 0.84375 * s4 ** 2 + 3.375 * s4 * sR + 1.125 * sR ** 2 + 48 * a * a + 48 * a * b + 12 * b * b - gam * a
    db = 2.25 * s4 * (s4 - sR) + 24 * a * b + 24 * b * b - gam * b
    return np.array([da, db]) / K


def run_down(Lb, lamN=0.0, n=4000):
    t1 = math.log(Lb / MR)
    h = -t1 / n
    y = np.array([lamN, 0.0])
    t = t1
    for _ in range(n):
        k1 = rhs(t, y); k2 = rhs(t + h / 2, y + h / 2 * k1)
        k3 = rhs(t + h / 2, y + h / 2 * k2); k4 = rhs(t + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h
    return y


print(f"  start at the g4 = gR point: beta_X(m_R) = {run_down(MR * math.exp(t_eq))[1]:+.3e}")
print(f"  start at the reduced Planck mass 2.435e18: beta_X(m_R) = {run_down(2.435e18)[1]:+.3e}")
grid = (1.0e16, 3.0e16, 1.0e17, 3.0e17, 1.0e18, 2.435e18)
for lamN in (0.0, 0.01, 0.1, 1.0):
    vals = [run_down(L, lamN)[1] for L in grid]
    lo, hi = 1.0e15, 1.0e18
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if run_down(mid, lamN, 2000)[1] < 0:
            lo = mid
        else:
            hi = mid
    cells = " ".join(f"{v:+.2e}" for v in vals)
    print(f"  lambda_N = {lamN:<5}: grid {cells}; crossover Lambda_b* = {math.sqrt(lo * hi):.2e} GeV")
print(f"  Lambda^2 / m_R = {(MR * math.exp(t_eq)) ** 2 / MR:.2e} GeV")
