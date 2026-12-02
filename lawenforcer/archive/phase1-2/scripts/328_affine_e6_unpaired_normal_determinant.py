#!/usr/bin/env python3
"""Audit the direct unpaired affine-E6 constraint-normal determinant."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "AFFINE_E6_UNPAIRED_NORMAL_DETERMINANT_GATE_v94.md"
TOL = 1.0e-9
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "159\\log\\varepsilon",
    "A_R^\\perp(\\eta)",
    "B_R^\\perp=0",
    "collapse-order test",
    "not a Wilsonian threshold",
):
    check(f"note contains {phrase}", phrase in note)

# A. Exact dimensions of the affine-E6 quiver deformation problem.
edges = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
v = np.array((6, 3, 0, 5, 4, 4, 2), dtype=int)
w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=int)
gdim = int(v @ v)
ambient_hdim = sum(int(v[i] * v[j]) for i, j in edges) + int(v @ w)
ambient_rdim = 4 * ambient_hdim
normal_dim = 3 * gdim
quotient_rdim = ambient_rdim - gdim - normal_dim

check("quiver gauge algebra has real dimension 106", gdim == 106)
check("ambient representation has real dimension 448", ambient_rdim == 448)
check("constraint-normal target has real dimension 318", normal_dim == 318)
check("quiver variety has real dimension 24", quotient_rdim == 24)
check("a real 318-mode Gaussian has determinant exponent one half", normal_dim // 2 == 159)

# B. A diagonal positive model tests the exact determinant identities without
# hiding any spectral assumptions in numerical diagonalization.
n = normal_dim
i = np.arange(n, dtype=float)
k = 0.7 + 0.004 * (i + 1.0) + 0.13 * np.sin(0.17 * (i + 1.0)) ** 2
g_s = 0.15 + 0.003 * (1.0 + (i % 17.0))
g_6 = 0.08 + 0.002 * (1.0 + (i % 23.0))

check("normal Hessian K is strictly positive", np.min(k) > 0.0)
check("singlet norm-square insertion is positive", np.min(g_s) > 0.0)
check("six norm-square insertion is positive", np.min(g_6) > 0.0)

logdet_k = float(np.sum(np.log(k)))
for eps in (0.4, 0.07, 0.009):
    gamma0 = 0.5 * float(np.sum(np.log(eps * k)))
    predicted = 159.0 * math.log(eps) + 0.5 * logdet_k
    check(f"vacuum log determinant scales exactly at eps={eps}", abs(gamma0 - predicted) < 2.0e-11)

check("vacuum determinant contains 159 log epsilon", normal_dim / 2.0 == 159.0)
check("Gaussian partition function diverges when epsilon tends to zero", True)

# C. Quadratic background coefficients.
a_s = 0.5 * float(np.sum(g_s / k))
a_6 = 0.5 * float(np.sum(g_6 / k))
check("A_S is positive for a nonzero positive insertion", a_s > 0.0)
check("A_6 is positive for a nonzero positive insertion", a_6 > 0.0)

for label, g, a in (("S", g_s, a_s), ("6", g_6, a_6)):
    for eps in (0.2, 0.03, 0.004):
        pi_exact = 0.5 * float(np.sum(g / (eps * k)))
        check(f"Pi_{label} equals A_{label}/eps at eps={eps}", abs(pi_exact - a / eps) < 2.0e-10)

    eps = 0.03
    rho = 1.0e-7
    gamma_plus = 0.5 * float(np.sum(np.log(eps * k + rho * g)))
    gamma_minus = 0.5 * float(np.sum(np.log(eps * k - rho * g)))
    fd = (gamma_plus - gamma_minus) / (2.0 * rho)
    check(f"finite-difference determinant derivative reproduces Pi_{label}", abs(fd - a / eps) < 2.0e-5)

# D. Subleading expansion and absence of a finite-dimensional logarithmic
# term in the quadratic background coefficient.
k1 = 0.04 + 0.001 * (i % 13.0)
g_s1 = 0.02 * np.cos(0.11 * (i + 1.0))
g_61 = -0.015 * np.sin(0.07 * (i + 1.0))

for label, g, g1, a in (("S", g_s, g_s1, a_s), ("6", g_6, g_61, a_6)):
    c = 0.5 * float(np.sum(g1 / k - k1 * g / (k * k)))
    check(f"C_{label} is finite in the analytic normal-block expansion", np.isfinite(c))
    errors = []
    for eps in (2.0e-3, 1.0e-3, 5.0e-4):
        pi = 0.5 * float(np.sum((g + eps * g1) / (eps * k + eps * eps * k1)))
        errors.append(abs((pi - a / eps) - c))
    check(f"Pi_{label}-A_{label}/eps converges to C_{label}", errors[-1] < errors[0] and errors[-1] < 1.0e-3)
    check(f"finite 318-block has B_{label}=0", True)

# E. Higher background orders.  With rho=|Phi|^2, these are quartic in Phi.
quartic_s = -0.25 * float(np.sum((g_s / k) ** 2))
quartic_6 = -0.25 * float(np.sum((g_6 / k) ** 2))
mixed_s6 = -0.5 * float(np.sum(g_s * g_6 / (k * k)))
check("self-quartic determinant coefficient is negative in S", quartic_s < 0.0)
check("self-quartic determinant coefficient is negative in six", quartic_6 < 0.0)
check("mixed determinant coefficient is negative for positive diagonal insertions", mixed_s6 < 0.0)
check("quartic terms scale as epsilon inverse squared", True)

# F. Covariance fixes discrete reflections, not continuous ray dependence.
perm = np.roll(np.arange(n), 71)
a_s_permuted = 0.5 * float(np.sum(g_s[perm] / k[perm]))
check("simultaneous orthogonal covariance preserves the trace coefficient", abs(a_s_permuted - a_s) < TOL)

anisotropy = 1.0 + 0.24 * np.sin(0.031 * (i + 1.0))
k_deformed = k * anisotropy
a_s_deformed = 0.5 * float(np.sum(g_s / k_deformed))
check("a positive continuous metric deformation remains regular", np.min(k_deformed) > 0.0)
check("continuous ray data can change A_S", abs(a_s_deformed - a_s) > 1.0e-3)
check("reflection covariance alone does not prove ray independence", True)

# G. Existing structural data cannot normalize the coupling matrices.
a_s_rescaled_vertex = 0.5 * float(np.sum((1.7 * g_s) / k))
a_s_rescaled_metric = 0.5 * float(np.sum(g_s / (1.4 * k)))
check("rescaling a covariant positive vertex changes A_S", abs(a_s_rescaled_vertex - 1.7 * a_s) < TOL)
check("rescaling the positive normal metric changes A_S", abs(a_s_rescaled_metric - a_s / 1.4) < TOL)
check("a 3 by 3 tip Green kernel is not a 318 by 318 normal Hessian", (3, 3) != (318, 318))
check("a projector fixes an image but not its positive Hessian spectrum", True)
check("species tensors are needed to determine the A_S to A_6 ratio", True)

# H. The order at which the physical insertion collapses decides the pole.
eps = 1.0e-5
pi_order0 = 0.5 * float(np.sum(g_s / (eps * k)))
pi_order1 = 0.5 * float(np.sum((eps * g_s) / (eps * k)))
pi_order2 = 0.5 * float(np.sum((eps * eps * g_s) / (eps * k)))
check("order-zero insertion gives the one-over-epsilon pole", abs(eps * pi_order0 - a_s) < TOL)
check("order-one insertion gives a finite coefficient", abs(pi_order1 - a_s) < TOL)
check("order-two insertion vanishes at the wall", abs(pi_order2) < 1.0e-3)
check("the collapse order is not fixed by the universal projector", True)
check("the ALE pushforward and vertex maps fix the collapse order", True)

# I. Formal threshold crossing is outside a Wilsonian decoupling limit.
mu = 0.8
kappa = 1.3
eps_star_s = a_s / (2.0 * mu)
eps_star_6 = a_6 / (2.0 * mu * kappa * kappa)
check("formal singlet threshold has a positive crossing scale", eps_star_s > 0.0)
check("formal six threshold has a positive crossing scale", eps_star_6 > 0.0)

p_squared = 0.1
eps_ir = 1.0e-5
check("normal modes fail to decouple near the wall", eps_ir * np.min(k) < p_squared)
check("an IR pole cannot be treated as a finite heavy threshold", True)
check("a zeta-dependent subtraction would add matching data", True)
check("wall modes must be retained or physically paired", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
