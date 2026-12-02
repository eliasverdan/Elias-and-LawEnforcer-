"""Referee A, follow-up to ref_cone_checks.py (9 Nov 2026): the gauge-sector tilt on C2 depends on the cone metric.

On C2 - 0 = (C^8 - 0)/Z2 the U(8)-invariant metrics restricted to gauge-orbit directions are
    G = alpha |dx_perp|^2 + beta |dx_par|^2   (|x| = 1; dx_par the component along x),
The metric induced from the flat linear field Sym^2(C^8) is alpha = 2, beta = 4 (|d(xx^T)|^2 = 2|dx|^2 + 2|x^dag dx|^2).
The flat metric of an elementary square root x is beta = alpha.
Checks, per (g4, gR):
  (1) tr M_V^4(D5) - tr M_V^4(E)  [log-level vector box; RO l.48: 33/64 > 15/64 at g4 = gR, induced metric]
  (2) tr M_V^2(D5) - tr M_V^2(E)  [the Lambda^2 gauge term of the cutoff reading; induced metric: Casimir weight]
  (3) with beta = alpha, fit (1) to k g4^2 (g4^2 - gR^2), the X gauge-box form B_REPORT quotes.
Run: py -3.11 -B ref_metric_tilt.py   (numpy only)
"""
import numpy as np


def su_n_basis(n):
    B = []
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 0.5; B.append(M)
            M = np.zeros((n, n), complex); M[i, j] = -0.5j; M[j, i] = 0.5j; B.append(M)
    for k in range(1, n):
        M = np.zeros((n, n), complex)
        for i in range(k):
            M[i, i] = 1.0
        M[k, k] = -k
        B.append(M / np.sqrt(2 * k * (k + 1)))
    return B


T4, T2 = su_n_basis(4), su_n_basis(2)
G4 = [np.kron(T, np.eye(2)) for T in T4]
G2 = [np.kron(np.eye(4), T) for T in T2]
e = np.zeros(8, complex); e[2 * 3 + 0] = 1.0                                  # D5
xE = np.zeros(8, complex); xE[0] = xE[2 * 1 + 1] = 1 / np.sqrt(2)            # E


def mass2(x, alpha, beta, g4, gR):
    gens = [g4 * T for T in G4] + [gR * T for T in G2]
    vs = [1j * T @ x for T in gens]
    n = len(vs)
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            par = np.conj(np.vdot(x, vs[i])) * np.vdot(x, vs[j])
            M[i, j] = np.real(alpha * (np.vdot(vs[i], vs[j]) - par) + beta * par)
    return M


def tilt(alpha, beta, g4, gR):
    M5, ME = mass2(e, alpha, beta, g4, gR), mass2(xE, alpha, beta, g4, gR)
    return (np.trace(M5 @ M5) - np.trace(ME @ ME), np.trace(M5) - np.trace(ME))


print("(1),(2) at g4 = gR = 1:")
for name, a, b in [("induced (2,4)", 2, 4), ("flat root (2,2)", 2, 2), ("beta < alpha (2,1)", 2, 1)]:
    d4, d2 = tilt(a, b, 1.0, 1.0)
    print(f"  {name:20s} trM4(D5)-trM4(E) = {d4:+.6f}   trM2(D5)-trM2(E) = {d2:+.6f}")
print("  induced metric: trM2 difference should be the Casimir weight difference 2*(13/2-(13/2-1)) = 2 x 1 per unit"
      " (|T S|^2 summed = 2 <S,Cas S>?)")

print("\n(3) flat-root metric (alpha = beta = 2): fit trM4(D5)-trM4(E) to k g4^2 (g4^2 - gR^2)")
rows = []
rng = np.random.default_rng(3)
for _ in range(12):
    g4, gR = 0.3 + rng.random(), 0.3 + rng.random()
    d4, d2 = tilt(2, 2, g4, gR)
    rows.append((g4, gR, d4, d2))
    print(f"  g4 {g4:.3f} gR {gR:.3f}: dM4 {d4:+.6f}  ratio to g4^2(g4^2-gR^2) {d4 / (g4**2 * (g4**2 - gR**2)):+.6f}"
          f"   dM2 {d2:+.2e}")
ks = [r[2] / (r[0] ** 2 * (r[0] ** 2 - r[1] ** 2)) for r in rows]
print(f"  k spread: {min(ks):.10f} .. {max(ks):.10f}")

print("\n(1) induced metric, general couplings: fit to a g4^4 + b g4^2 gR^2 + c gR^4")
A, y = [], []
for _ in range(12):
    g4, gR = 0.3 + rng.random(), 0.3 + rng.random()
    d4, _ = tilt(2, 4, g4, gR)
    A.append([g4 ** 4, g4 ** 2 * gR ** 2, gR ** 4]); y.append(d4)
coef, res, *_ = np.linalg.lstsq(np.array(A), np.array(y), rcond=None)
print(f"  (a, b, c) = {coef}, residual {res}")

print("\nbeta/alpha at which the g4 = gR vector-box tilt changes sign:")
bs = np.linspace(0.0, 8.0, 801)
vals = np.array([tilt(2, b, 1.0, 1.0)[0] for b in bs])
idx = np.where(np.diff(np.sign(vals)) != 0)[0]
print("  sign changes near beta =", [round(float(bs[i]), 3) for i in idx], "(alpha = 2)")
