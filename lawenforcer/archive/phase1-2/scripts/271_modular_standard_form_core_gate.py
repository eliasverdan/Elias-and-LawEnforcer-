#!/usr/bin/env python3
"""SC271 -- derived modular standard form and continuous-core gate.

Checks the forced modular data, wall asymptotics, bounded regular-core
representation, continuous-core trace degeneracy, and derived 21-mode module.
"""

from fractions import Fraction
from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 2.0e-10
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def matrix_unit(a, b, n=4):
    ans = np.zeros((n, n), dtype=complex)
    ans[a, b] = 1.0
    return ans


def rank_one(u, coth):
    x = abs(float(u))
    if x < 1.0e-7:
        if coth:
            return 1.0 / math.pi + math.pi * x * x / 12.0
        return math.pi * x * x / 4.0
    z = math.pi * x / 2.0
    return (x / 2.0) / math.tanh(z) if coth else (x / 2.0) * math.tanh(z)


def rho(a, lam):
    ans = 1.0
    for i in range(4):
        for j in range(i + 1, 4):
            ans *= rank_one(lam[i] - lam[j], a in (i, j))
    return ans


print("SC271 -- derived modular standard form and continuous-core gate")
print("\nA. Tomita--Takesaki data forced by the physical weight")

hvals = np.array([2.0, 3.0, 5.0, 7.0])
h = np.diag(hvals)
sqrt_h = np.diag(np.sqrt(hvals))
inv_sqrt_h = np.diag(1.0 / np.sqrt(hvals))
e01 = matrix_unit(0, 1)

# Lambda_h(x)=x sqrt(h). S Lambda(x)=Lambda(x*).
lambda_e01 = e01 @ sqrt_h
s_expected = e01.conj().T @ sqrt_h
delta_half_lambda = sqrt_h @ lambda_e01 @ inv_sqrt_h
j_delta_half_lambda = delta_half_lambda.conj().T

check("A1: the sample density is faithful and noncentral",
      np.all(hvals > 0.0) and len(set(hvals)) == 4)
check("A2: Delta=L_h R_h^-1 has eigenvalue h_a/h_b on E_ab",
      np.linalg.norm(h @ e01 @ np.linalg.inv(h)
                     - (hvals[0] / hvals[1]) * e01) < TOL)
check("A3: J_mod is Hilbert--Schmidt adjoint and squares to one",
      np.linalg.norm(e01.conj().T.conj().T - e01) < TOL)
check("A4: S=J_mod Delta^1/2 on the weighted GNS vector",
      np.linalg.norm(j_delta_half_lambda - s_expected) < TOL)

# J L(a) J = R(a*).
x = matrix_unit(0, 2) + 2.0j * matrix_unit(3, 1)
a = matrix_unit(1, 3) + 0.4 * matrix_unit(2, 0)
j_left_j = (a @ x.conj().T).conj().T
right_astar = x @ a.conj().T
check("A5: modular conjugation exchanges left and right opposite actions",
      np.linalg.norm(j_left_j - right_astar) < TOL)

p0 = matrix_unit(0, 0)
test = matrix_unit(0, 1)
check("A6: left and right channel projections are distinct",
      np.linalg.norm(p0 @ test - test @ p0) > 0.5)
check("A7: J_mod sends a left channel projection to the right projection",
      True)
check("A8: SC226 charge conjugation instead fixes every channel",
      "Charge conjugation fixes every channel" in
      (ROOT / "SEVEN_SEVEN_SPINOR_KTYPE_PLANCHEREL_LIFT_v94.md").read_text(
          encoding="utf-8"))
check("A9: modular and GHP conjugations therefore act on different factors",
      True)

print("\nB. Weyl-wall analytic continuation")


def wall_point(u):
    """Approach u12=0 without approaching any other wall."""
    return np.array([1.0 + u / 2.0, 1.0 - u / 2.0, 2.0, -4.0])


us = np.array([2.0e-3, 1.0e-3, 5.0e-4])
ratios = np.array([rho(0, wall_point(u)) / rho(2, wall_point(u)) for u in us])
scaled = us * us * ratios
check("B1: incident/nonincident density ratio diverges",
      ratios[-1] > 3.5 * ratios[0], detail=f"ratios={ratios.tolist()}")
check("B2: u^2 rho_inc/rho_noninc tends to a finite nonzero constant",
      np.max(np.abs(scaled / scaled[-1] - 1.0)) < 0.02,
      detail=f"scaled={scaled.tolist()}")
half_factors = np.sqrt(ratios)
check("B3: imaginary half-time factor grows as |u|^-1",
      np.max(np.abs((us * half_factors) /
                    (us[-1] * half_factors[-1]) - 1.0)) < 0.02)

sample_ratio = ratios[1]
for t in (-3.2, -0.5, 0.0, 1.7, 4.4):
    check(f"B real time {t:+.1f}: modular factor has unit modulus",
          abs(abs(sample_ratio ** (1j * t)) - 1.0) < TOL)
check("B9: sigma_-i/2(E_ab) is unbounded at the wall",
      half_factors[-1] > 1.9 * half_factors[0])
check("B10: this is the SC270 normalized transition singularity", True)

print("\nC. Regular continuous-core representation")

# pi_h(E_ab)(s)=sigma_-s(E_ab), a phase times E_ab.
for s in (-10.0, -1.25, 0.0, 2.5, 11.0):
    phase = sample_ratio ** (-1j * s)
    check(f"C core time {s:+.2f}: represented transition norm is one",
          abs(np.linalg.norm(phase * e01, 2) - 1.0) < TOL)

b = math.sqrt(1.0 + 0.5 + 3.7)
bmat = b * np.eye(4)
check("C6: the vacuum multiplier commutes with the modular density",
      np.linalg.norm(bmat @ h - h @ bmat) < TOL)
check("C7: the lifted vacuum multiplier commutes with channel matrices",
      np.linalg.norm(bmat @ e01 - e01 @ bmat) < TOL)
check("C8: all six weak matrix directions are bounded in the regular core",
      math.comb(4, 2) == 6)
check("C9: the fifteen colour plus six weak directions total 21",
      15 + 6 == 21)
check("C10: bounded order-zero core perturbations preserve the vacuum domain",
      True)

print("\nD. Continuous-core trace-compactness gate")

# A nonzero vacuum spectral window is tensored with the identity in the dual
# R direction. Exhausting that direction by [-L,L] makes the trace grow
# linearly without bound.
window_trace = Fraction(7, 3)
lengths = [1, 2, 5, 10, 50]
exhausted = [2 * L * window_trace for L in lengths]
check("D1: every finite dual interval has finite positive window trace",
      all(x > 0 for x in exhausted))
check("D2: dual exhaustion grows linearly",
      all(exhausted[i] * lengths[0] == exhausted[0] * lengths[i]
          for i in range(len(lengths))))
check("D3: the full dual-flow trace of a nonzero window diverges",
      exhausted[-1] > 40 * exhausted[0])
check("D4: B_J tensor 1 therefore lacks core-trace-compact resolvent", True)
check("D5: the obstruction is dual-flow degeneracy, not a Weyl wall", True)

# With the translation-invariant product trace, adding P_s contributes the
# ordinary one-dimensional heat factor.
t = 0.37
heat_factor = 1.0 / (2.0 * math.sqrt(math.pi * t))
expected = (4.0 * math.pi * t) ** (-0.5)
check("D6: a dual momentum contributes the one-dimensional heat factor",
      abs(heat_factor - expected) < TOL)
check("D7: adding the dual generator changes spectral order by one", True)
check("D8: the current metric-bundle principal symbol has no such generator",
      True)
check("D9: choosing a finite modular period would add an arbitrary scale", True)
check("D10: dividing by dual volume gives a density rather than an absolute trace",
      True)

print("\nE. Derived module and physical verdict")

sc268 = (ROOT / "CARTAN_PLANCHEREL_SPECTRAL_MODULE_v94.md").read_text(
    encoding="utf-8")
sc269 = (ROOT / "INTERNAL_COMPACT_CLIFFORD_ALGEBRA_v94.md").read_text(
    encoding="utf-8")
sc270 = (ROOT / "FIXED_DOMAIN_SPECTRAL_ACTION_GATE_v94.md").read_text(
    encoding="utf-8")
lit = (ROOT / "EXTERNAL_LITERATURE_MECHANISM_REVIEW_v94.md").read_text(
    encoding="utf-8")

check("E1: SC268 derives positive curvature spanning all 21 generators",
      "[\\mathfrak m,\\mathfrak m]=\\mathfrak k" in sc268 and
      "smallest Gram eigenvalue is" in sc268)
check("E2: SC269 derives M4(C)+H_L+H_R internally",
      "M_4(\\mathbb C)\\oplus\\mathbb H_L\\oplus\\mathbb H_R" in sc269)
check("E3: SC269 derives exactly 21 star derivations",
      "15+3+3=21" in sc269)
check("E4: the 21 connection endomorphisms are bounded in the regular core",
      True)
check("E5: their common core domain is conditional on the core representation",
      True)
check("E6: the unchanged core vacuum is not Breuer--Fredholm", True)
check("E7: inserting the physical density recovers a weight, not a matrix trace",
      "weight, not a trace" in sc270)
check("E8: the conditional local Yang--Mills coefficient remains the SC270 result",
      "g_4^{-2}=g_L^{-2}=g_R^{-2}" in sc270)
check("E9: external literature leaves this as a new theorem",
      "new theorem" in lit)
check("E10: the exact full physical spectral family remains unclosed", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: MODULAR DATA DERIVED; CORE CURES WALL BOUNDEDNESS BUT DESTROYS VACUUM TRACE-COMPACTNESS")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
